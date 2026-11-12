"""Fetch a 2 km Sentinel-2 L2A window time series for one site and write a Zarr cube.

usage: fetch_site.py SITE [--force] [--end YYYY-MM-DD] [--max-items N]

Design (see README): Earth Search STAC v1, collection sentinel-2-l2a; 10 m UTM grid of the
site's own UTM zone; reflectance bilinear to 10 m, SCL nearest; BOA offset (-1000 DN) of
processing baseline >= 04.00 subtracted so that all values follow the pre-04.00 convention.
Duplicate (tile, date) versions: highest processing baseline kept. Tiles of one UTC date are
mosaicked (first valid pixel in baseline-descending order).
"""
import os, sys, json, time, shutil, argparse, datetime as dt, logging, random
import numpy as np
import xarray as xr
from common import *

log = logging.getLogger("fetch")
for _n in ("odc", "rasterio", "botocore", "boto3", "urllib3"):
    logging.getLogger(_n).setLevel(logging.WARNING)


def retry(fn, tries=6, base=5.0, what=""):
    for k in range(tries):
        try:
            return fn()
        except Exception as e:  # transient network / HTTP errors
            if k == tries - 1:
                raise
            wait = base * 2 ** k * (0.5 + random.random())
            log.warning("retry %s (%d/%d) after %s: %.0fs", what, k + 1, tries, repr(e)[:200], wait)
            time.sleep(wait)


def search(lon, lat, bbox_ll, end):
    from pystac_client import Client
    from pystac_client.stac_api_io import StacApiIO
    items = {}
    for year in range(int(START[:4]), int(end[:4]) + 1):
        a = f"{year}-01-01T00:00:00Z"
        b = f"{min(end, f'{year}-12-31')}T23:59:59Z"

        def go():
            cl = Client.open(STAC_URL, stac_io=StacApiIO(timeout=60, max_retries=5))
            s = cl.search(collections=[COLLECTION], bbox=bbox_ll, datetime=f"{a}/{b}", limit=100)
            return list(s.items())
        for it in retry(go, what=f"search {year}"):
            items[it.id] = it
    return list(items.values())


def dedup_items(items):
    """Keep, per (MGRS tile, UTC date), the item with the highest processing baseline."""
    best = {}
    for it in items:
        p = it.properties
        key = (p.get("grid:code", ""), it.datetime.date())
        bl = float(p.get("s2:processing_baseline", "0") or 0)
        seq = int(p.get("s2:sequence", 0) or 0)
        rank = (bl, seq)
        if key not in best or rank > best[key][0]:
            best[key] = (rank, it)
    return [v[1] for v in best.values()], len(items) - len(best)


def boa_offsets(it):
    """DN offset per band from raster:bands (e.g. -0.1/0.0001 = -1000). Falls back to baseline rule."""
    out = {}
    bl = float(it.properties.get("s2:processing_baseline", "0") or 0)
    for k in list(BANDS):
        rb = (it.assets[k].extra_fields.get("raster:bands") or [{}])[0]
        off, sc = rb.get("offset"), rb.get("scale", 1e-4)
        if off is None:
            out[k] = -1000 if bl >= 4.0 else 0
        else:
            out[k] = int(round(off / sc))
    return out


def load_one(it, geobox):
    import odc.stac
    keys = list(BANDS) + ["scl"]
    ds = odc.stac.load([it], bands=keys, geobox=geobox, groupby="id",
                       resampling={**{k: "bilinear" for k in BANDS}, "scl": "nearest"},
                       chunks=None, fail_on_error=True)
    assert ds.sizes["time"] == 1
    return {k: ds[k].isel(time=0).values for k in keys}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("site", type=int)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--end", default=dt.date.today().isoformat())
    ap.add_argument("--max-items", type=int, default=0)
    ap.add_argument("--batch", type=int, default=60)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")

    os.makedirs(CUBES, exist_ok=True)
    if os.path.exists(done_path(a.site)) and not a.force:
        log.info("site %d already complete, skipping", a.site)
        return
    sites = read_sites()
    s = sites[a.site]
    epsg, (x0, y0, x1, y1), (cx, cy) = site_window(s["lon"], s["lat"])
    from odc.geo.geobox import GeoBox
    from odc.geo.xr import xr_coords  # noqa
    from pyproj import Transformer
    import odc.stac
    odc.stac.configure_rio(cloud_defaults=True, aws={"aws_unsigned": True},
                           GDAL_HTTP_MAX_RETRY="6", GDAL_HTTP_RETRY_DELAY="3",
                           GDAL_HTTP_TIMEOUT="60", GDAL_HTTP_USERAGENT="s2-window-client")
    gb = GeoBox.from_bbox((x0, y0, x1, y1), f"epsg:{epsg}", resolution=RES)
    assert gb.shape == (NPIX, NPIX), gb.shape
    t = Transformer.from_crs(epsg, 4326, always_xy=True)
    lons, lats = zip(*[t.transform(x, y) for x in (x0, x1) for y in (y0, y1)])
    bbox_ll = [min(lons), min(lats), max(lons), max(lats)]
    log.info("site %d lon %.5f lat %.5f epsg %d window %s", a.site, s["lon"], s["lat"], epsg, (x0, y0, x1, y1))

    t0 = time.time()
    found = search(s["lon"], s["lat"], bbox_ll, a.end)
    items, n_dup = dedup_items(found)
    items.sort(key=lambda i: (i.datetime, i.id))
    if a.max_items:
        items = items[: a.max_items]
    log.info("found %d items, %d superseded duplicates removed, loading %d", len(found), n_dup, len(items))

    names = list(BANDS.values())
    recs, arrs = [], {n: [] for n in names + ["scl"]}
    n_clip = 0
    for i in range(0, len(items), a.batch):
        part = items[i:i + a.batch]
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(12) as ex:
            res = list(ex.map(lambda it: retry(lambda: load_one(it, gb), what=it.id), part))
        for it, ds in zip(part, res):
            off = boa_offsets(it)
            rec = dict(id=it.id, date=it.datetime.date(), dt=it.datetime.replace(tzinfo=None),
                       tile=it.properties.get("grid:code", ""), baseline=it.properties.get("s2:processing_baseline", ""),
                       offset=off["red"], collection=COLLECTION)
            d = {}
            for k, n in BANDS.items():
                dn = ds[k].astype(np.int32)
                v = dn != 0
                h = np.where(v, np.maximum(dn + off[k], 1), 0)
                n_clip += int((h > 32767).sum())
                d[n] = np.minimum(h, 32767).astype(np.int16)
            d["scl"] = ds["scl"].astype(np.uint8)
            recs.append(rec)
            for n in d:
                arrs[n].append(d[n])
        log.info("loaded %d/%d (%.0fs)", min(i + a.batch, len(items)), len(items), time.time() - t0)

    # mosaic per UTC date
    order = sorted(range(len(recs)), key=lambda k: (recs[k]["date"], -float(recs[k]["baseline"] or 0), recs[k]["id"]))
    groups = {}
    for k in order:
        groups.setdefault(recs[k]["date"], []).append(k)
    dates, out = [], {n: [] for n in names + ["scl"]}
    meta = {"ids": [], "tiles": [], "baselines": [], "offsets": [], "n_items": [], "dt": []}
    n_empty = 0
    for d, ks in groups.items():
        cur = {n: arrs[n][ks[0]].copy() for n in out}
        for k in ks[1:]:
            fill = (cur["scl"] == 0) & (cur["b04"] == 0)
            if fill.any():
                for n in out:
                    cur[n] = np.where(fill, arrs[n][k], cur[n])
        if not ((cur["scl"] != 0) | (cur["b04"] != 0)).any():
            n_empty += 1
            continue
        dates.append(np.datetime64(recs[ks[0]]["dt"].replace(microsecond=0), "s"))
        for n in out:
            out[n].append(cur[n])
        meta["ids"].append(",".join(recs[k]["id"] for k in ks))
        meta["tiles"].append(",".join(recs[k]["tile"] for k in ks))
        meta["baselines"].append(",".join(recs[k]["baseline"] for k in ks))
        meta["offsets"].append(",".join(str(recs[k]["offset"]) for k in ks))
        meta["n_items"].append(len(ks))
    log.info("%d dates with data, %d all-nodata dates dropped, %d values clipped at int16 max", len(dates), n_empty, n_clip)
    if not dates:
        raise SystemExit("no data")

    xs = x0 + RES * (np.arange(NPIX) + 0.5)
    ys = y1 - RES * (np.arange(NPIX) + 0.5)
    data = {n: (("time", "y", "x"), np.stack(out[n])) for n in out}
    ds = xr.Dataset(data, coords=dict(time=np.array(dates, dtype="datetime64[ns]"), y=ys, x=xs,
                                      item_ids=("time", np.array(meta["ids"])), tiles=("time", np.array(meta["tiles"])),
                                      baselines=("time", np.array(meta["baselines"])),
                                      boa_offsets_dn=("time", np.array(meta["offsets"])),
                                      n_items=("time", np.array(meta["n_items"], dtype=np.int16))))
    ds.attrs.update(site_index=a.site, site_label=s["label"], lon=s["lon"], lat=s["lat"], crs=f"EPSG:{epsg}",
                    transform=[RES, 0.0, float(x0), 0.0, -RES, float(y1)], bbox_xyxy=[x0, y0, x1, y1],
                    collection=COLLECTION, source=STAC_URL,
                    harmonisation="DN + raster:bands offset/scale (-1000 for baseline>=04.00), valid pixels clipped to >=1, nodata=0; int16 = reflectance*10000",
                    resampling="reflectance bilinear 20->10 m; SCL nearest", scl_classes="0 nodata,1 saturated,2 dark,3 shadow,4 veg,5 notveg,6 water,7 unclassified,8 cloud med,9 cloud high,10 cirrus,11 snow",
                    n_superseded_duplicates_removed=n_dup, n_allnodata_dates_dropped=n_empty, built_utc=dt.datetime.utcnow().isoformat())
    from zarr.codecs import BloscCodec
    comp = BloscCodec(cname="zstd", clevel=5, shuffle="bitshuffle")
    enc = {n: dict(compressors=(comp,), chunks=(16, NPIX, NPIX)) for n in out}
    tmp = cube_path(a.site) + ".tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    ds.to_zarr(tmp, mode="w", encoding=enc, consolidated=False)
    shutil.rmtree(cube_path(a.site), ignore_errors=True)
    os.rename(tmp, cube_path(a.site))
    with open(done_path(a.site), "w") as f:
        json.dump(dict(site=a.site, label=s["label"], n_dates=len(dates), n_found=len(found), n_dup=n_dup, n_empty=n_empty,
                       first=str(dates[0]), last=str(dates[-1]), seconds=round(time.time() - t0)), f)
    log.info("site %d done: %d dates in %.0fs", a.site, len(dates), time.time() - t0)

    from summarize import summarize_site
    summarize_site(a.site)


if __name__ == "__main__":
    main()
