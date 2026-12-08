"""Camera calibration and TESS cutout functions used by sweep/run.py."""

from pathlib import Path

from io import BytesIO

from zipfile import ZipFile

import hashlib

import os

import re

import time

import numpy as np

import pandas as pd

import matplotlib.pyplot as plt

import requests

from astropy.io import fits

from astropy.time import Time

from astropy.wcs import WCS

from scipy.ndimage import map_coordinates

from scipy.optimize import least_squares, nnls

from IPython.display import display


def cached(name, url, params=None):
    path = CACHE / name
    if not path.exists():
        for attempt in range(3):
            try:
                response = requests.get(url, params=params, timeout=(15, 240))
                response.raise_for_status()
                tmp = path.with_suffix(path.suffix + ".part")
                tmp.write_bytes(response.content)
                tmp.replace(path)
                break
            except requests.RequestException:
                if attempt == 2:
                    raise
                time.sleep(2**attempt)
    return path


def mad(values, axis=None):
    center = np.median(values, axis=axis, keepdims=True)
    return 1.4826 * np.median(np.abs(values - center), axis=axis)


def read_sector(sector):
    with ZipFile(archives[sector]) as archive:
        members = [n for n in archive.namelist() if n.endswith(".fits")]
        assert len(members) == 1
        with fits.open(BytesIO(archive.read(members[0])), memmap=False) as h:
            meta = h[0].header
            hdr = h[1].header
            assert meta["SECTOR"] == sector and not h[2].header["SIMDATA"]
            assert hdr["BJDREFI"] == 2457000 and hdr["TIMESYS"] == "TDB"
            dat = h[1].data
            raw_hash = hashlib.sha256()
            for col, dtype in [("TIME", ">f8"), ("FLUX", ">f4"), ("QUALITY", ">i4")]:
                raw_hash.update(dat[col].astype(dtype).tobytes())
            digest = raw_hash.hexdigest()
            t = dat["TIME"].astype(float)
            flux = dat["FLUX"].astype("float64")
            good = (
                (dat["QUALITY"] == 0)
                & np.isfinite(t)
                & np.isfinite(flux).all(axis=(1, 2))
            )
            cadence = np.median(np.diff(t[np.isfinite(t)]))
            camera, ccd = meta["CAMERA"], meta["CCD"]
            origin = np.array([hdr["1CRV5P"], hdr["2CRV5P"]], float)
            wcs = WCS(h[2].header)
    n_raw = len(t)
    n_flag = int(good.sum())
    t, flux = t[good], flux[good]
    assert np.all(np.diff(t) > 0)
    # Use a fixed set of the faintest pixels for sky changes; reject gross frame outliers.
    med = np.median(flux, axis=0)
    sky = med <= np.percentile(med, 25)
    bkg = np.median(flux[:, sky], axis=1)
    flux -= bkg[:, None, None]
    ref = np.median(flux, axis=0)
    frame_rms = np.sqrt(np.mean((flux - ref) ** 2, axis=(1, 2)))
    keep = frame_rms < np.median(frame_rms) + 8 * mad(frame_rms)
    t, flux = t[keep], flux[keep]
    year = Time(2457000 + np.median(t), format="jd", scale="tdb").jyear
    dt = year - field.ref_epoch
    ra = field.ra + dt * field.pmra.fillna(0) / (3.6e6 * np.cos(np.deg2rad(field.dec)))
    dec = field.dec + dt * field.pmdec.fillna(0) / 3.6e6
    xf, yf = wcs.all_world2pix(ra, dec, 0)
    cat = field.assign(x=xf, y=yf)
    return dict(
        sector=sector,
        t=t,
        cube=flux,
        ref=np.median(flux, axis=0),
        cat=cat,
        wcs=wcs,
        origin=origin,
        camera=camera,
        ccd=ccd,
        cadence=cadence,
        n_raw=n_raw,
        n_flag=n_flag,
        file=members[0],
        digest=digest,
    )


def detector_prf(d):
    directory = f"{PRF_ROOT}/cam{d['camera']}_ccd{d['ccd']}/"
    listing = cached(f"prf-index-{d['camera']}-{d['ccd']}.html", directory).read_text()
    names = re.findall(r'href="([^"]*-row[0-9]+-col[0-9]+\.fits)"', listing)
    grid = {}
    for name in names:
        row, col = map(int, re.search(r"row(\d+)-col(\d+)", name).groups())
        grid[col, row] = name
    target_xy = d["cat"].loc[TARGET, ["x", "y"]].to_numpy(float)
    col, row = d["origin"] + target_xy

    def bracket(vals, v):
        return max(p for p in vals if p <= v), min(p for p in vals if p > v)

    x0, x1 = bracket({p[0] for p in grid}, col)
    y0, y1 = bracket({p[1] for p in grid}, row)
    prf = np.zeros((117, 117))
    for cx in (x0, x1):
        for cy in (y0, y1):
            name = grid[cx, cy]
            stamp = fits.getdata(cached(name, directory + name), 0)
            weight = (1 - abs(cx - col) / (x1 - x0)) * (1 - abs(cy - row) / (y1 - y0))
            prf += weight * stamp
    return prf


def response(prf, pos, xx, yy):
    # The central element (58,58) is a source at the detector pixel center.
    return map_coordinates(
        prf,
        [58 + 9 * (yy - pos[1]), 58 + 9 * (xx - pos[0])],
        order=1,
        mode="constant",
        cval=0,
        prefilter=False,
    )


def register(d, exclude_pair=False):
    # Fit the static star field with nonnegative independent fluxes plus a sky level.
    # A common offset corrects pointing/WCS and PRF origin relative to the Gaia positions.
    cat = d["cat"]
    inside = (
        cat.x.between(-3, 17) & cat.y.between(-3, 17) & (cat.phot_g_mean_mag < 18.2)
    )
    stars = cat.loc[inside, ["x", "y"]].to_numpy()
    ref = d["ref"]
    central = (X >= 1) & (X <= 13) & (Y >= 1) & (Y <= 13)
    if exclude_pair:
        tx, ty = cat.loc[TARGET, ["x", "y"]]
        central &= (X - tx) ** 2 + (Y - ty) ** 2 > 3**2
    xx, yy = X[central], Y[central]
    # Remove the constant through centering; fluxes positive, intercept unrestricted.
    v = ref[central]

    def residual(offset):
        templates = np.column_stack(
            [response(d["prf"], p + offset, xx, yy) for p in stars]
        )
        design = templates - templates.mean(axis=0)
        coef, _ = nnls(design, v - v.mean(), maxiter=4000)
        return v - v.mean() - design @ coef

    reg = least_squares(residual, [0, 0], bounds=(-0.7, 0.7), diff_step=1e-3, ftol=1e-6)
    return reg.x


def on_sky(d, offset):
    center = d["cat"].loc[TARGET, ["x", "y"]].to_numpy(float)
    sky = d["wcs"].all_pix2world(np.array([center, center + offset]), 0)
    return (sky[1] - sky[0]) * 3600 * np.array([np.cos(np.deg2rad(DEC)), 1.0])


from matplotlib.colors import TwoSlopeNorm

from matplotlib.ticker import MultipleLocator
