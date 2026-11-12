"""Per-scene summary table for one site cube (one row per site x date).

usage: summarize.py SITE [SITE ...]
Valid pixels: SCL in {4,5,6,7,11} with non-zero B04/B08. Sensitivity variant ("_alt"): pixels flagged
shadow/cloud/cirrus (SCL 3,8,9,10) are reinstated when B02, B04 and B11 all lie within
max(3*1.4826*MAD, 0.02) of that pixel's own median over its clear observations (i.e. the pixel is
spectrally indistinguishable from its usual clear-sky self: a bright-sand false cloud).
"""
import os, sys, gzip
import numpy as np, pandas as pd, xarray as xr
from common import *

VALID_CLASSES = [4, 5, 6, 7, 11]
FLAG_CLASSES = [3, 8, 9, 10]


def ndvi_msavi(r, n):
    s = n + r
    with np.errstate(divide="ignore", invalid="ignore"):
        ndvi = np.where(s > 0, (n - r) / s, np.nan)
        disc = (2 * n + 1) ** 2 - 8 * (n - r)
        msavi = (2 * n + 1 - np.sqrt(np.maximum(disc, 0))) / 2
    return ndvi.astype(np.float32), msavi.astype(np.float32)


def pix_ref(x, valid):
    """per-pixel median and MAD over valid observations; x (T,N) float32."""
    m = np.where(valid, x, np.nan)
    med = np.nanmedian(m, axis=0)
    mad = np.nanmedian(np.abs(m - med), axis=0)
    return med, mad


def stat(a, q):
    return float(np.percentile(a, q)) if a.size else np.nan


def summarize_site(site):
    label = read_sites()[site]["label"]
    ds = xr.open_zarr(cube_path(site), consolidated=False)
    ds = ds.load()
    T, H, W = ds.sizes["time"], ds.sizes["y"], ds.sizes["x"]
    N = H * W
    f = lambda n: ds[n].values.astype(np.float32).reshape(T, N) / 1e4
    b02, b03, b04, b08, b8a, b11, b12 = (f(n) for n in ["b02", "b03", "b04", "b08", "b8a", "b11", "b12"])
    scl = ds["scl"].values.reshape(T, N)
    nz = (b04 > 0) & (b08 > 0)
    valid = np.isin(scl, VALID_CLASSES) & nz
    flagged = np.isin(scl, FLAG_CLASSES) & nz
    ndvi, msavi = ndvi_msavi(b04, b08)

    # sensitivity variant: reinstate spectrally-usual flagged pixels
    ref = [pix_ref(x, valid) for x in (b02, b04, b11)]
    ok = np.ones((T, N), bool)
    for x, (med, mad) in zip((b02, b04, b11), ref):
        tol = np.maximum(3 * 1.4826 * mad, 0.02)
        ok &= np.abs(x - med) <= tol
    ok &= np.isfinite(ref[0][0])[None, :]
    reinst = flagged & ok
    valid_alt = valid | reinst

    yy, xx = np.meshgrid(np.arange(H), np.arange(W), indexing="ij")
    dist = (np.hypot(yy - (H - 1) / 2, xx - (W - 1) / 2) * RES).reshape(N)
    r100, r500 = dist <= 100, dist <= 500

    rows = []
    t = pd.to_datetime(ds["time"].values)
    for i in range(T):
        v, va = valid[i], valid_alt[i]
        row = dict(site_idx=site, site=label, date=t[i].date().isoformat(), datetime_utc=t[i].strftime("%Y-%m-%dT%H:%M:%S"),
                   n_items=int(ds["n_items"].values[i]), scene_ids=str(ds["item_ids"].values[i]),
                   baselines=str(ds["baselines"].values[i]), boa_offsets_dn=str(ds["boa_offsets_dn"].values[i]),
                   boa_applied_by_source=str(ds["boa_offset_already_applied_by_source"].values[i]),
                   valid_frac=v.mean(), cloud_frac=np.isin(scl[i], [8, 9, 10]).mean(),
                   shadow_frac=(scl[i] == 3).mean(), nodata_frac=(~nz[i]).mean())
        for c in range(12):
            row[f"f_scl{c}"] = (scl[i] == c).mean()
        nv = v.sum()
        row["n_valid"] = int(nv)
        nd, ms = ndvi[i][v], msavi[i][v]
        row.update(ndvi_med=stat(nd, 50), ndvi_p90=stat(nd, 90), msavi2_med=stat(ms, 50), msavi2_p90=stat(ms, 90))
        for th in (0.10, 0.15, 0.20):
            row[f"f_ndvi_gt{int(th*100):03d}"] = float((nd > th).mean()) if nv else np.nan
        for nm, rr in (("r100", r100), ("r500", r500)):
            vv = v & rr
            row[f"n_valid_{nm}"] = int(vv.sum())
            ok_ = vv.sum() >= 10
            row[f"ndvi_med_{nm}"] = stat(ndvi[i][vv], 50) if ok_ else np.nan
            row[f"msavi2_med_{nm}"] = stat(msavi[i][vv], 50) if ok_ else np.nan
        for nm, arr in (("b04", b04), ("b08", b08), ("b11", b11), ("b12", b12)):
            row[f"{nm}_med"] = stat(arr[i][v], 50)
        row["valid_frac_alt"] = va.mean()
        row["reinstated_frac"] = reinst[i].mean()
        nda, msa = ndvi[i][va], msavi[i][va]
        row.update(ndvi_med_alt=stat(nda, 50), ndvi_p90_alt=stat(nda, 90), msavi2_med_alt=stat(msa, 50))
        rows.append(row)
    df = pd.DataFrame(rows)
    os.makedirs(SUMM, exist_ok=True)
    out = os.path.join(SUMM, f"site_{site:02d}.scenes.tsv.gz")
    df.to_csv(out, sep="\t", index=False, float_format="%.5g", compression="gzip")
    return out


if __name__ == "__main__":
    for s in sys.argv[1:]:
        print(summarize_site(int(s)))
