"""Shared paths and helpers for the Sentinel-2 acquisition (IBEX project space)."""
import os, csv, math

ROOT = os.environ.get("S2_ROOT", "/ibex/scratch/projects/c2014/eq-biodt-v09/sentinel2")
CUBES = os.path.join(ROOT, "cubes")
SUMM = os.path.join(ROOT, "summaries")
LOGS = os.path.join(ROOT, "logs")
HERE = os.path.dirname(os.path.abspath(__file__))

STAC_URL = "https://earth-search.aws.element84.com/v1"
COLLECTION = "sentinel-2-l2a"      # sentinel-2-c1-l2a is incomplete (no 2017, ~14 scenes in 2022); see README
START = "2017-01-01"
WIN_M = 2000                       # window edge, metres
RES = 10                           # target grid, metres
NPIX = WIN_M // RES                # 200

# asset key -> short band name
BANDS = {"blue": "b02", "green": "b03", "red": "b04", "nir": "b08",
         "nir08": "b8a", "swir16": "b11", "swir22": "b12"}
SCL = "scl"


def read_sites(path=None):
    path = path or os.path.join(HERE, "sites.tsv")
    """Dict keyed by 1-based row index (= Slurm array task id); 'label' is the Site string of the TSV
    (labels are not all integers: e.g. '12.5+A', 'Camel1', 'camground')."""
    out = {}
    with open(path) as f:
        for i, r in enumerate(csv.DictReader(f, delimiter="\t"), start=1):
            out[i] = dict(label=r["Site"], lat=float(r["Latitude"]), lon=float(r["Longitude"]),
                          alt=float(r["Altitude"]))
    return out


def utm_epsg(lon, lat):
    return (32600 if lat >= 0 else 32700) + int(math.floor((lon + 180) / 6)) + 1


def site_window(lon, lat):
    """Return epsg, (x0,y0,x1,y1) of the 2 km window on a 10 m aligned grid centred on the site."""
    from pyproj import Transformer
    epsg = utm_epsg(lon, lat)
    t = Transformer.from_crs(4326, epsg, always_xy=True)
    cx, cy = t.transform(lon, lat)
    x0 = round(cx / RES) * RES - WIN_M // 2
    y0 = round(cy / RES) * RES - WIN_M // 2
    return epsg, (x0, y0, x0 + WIN_M, y0 + WIN_M), (cx, cy)


def cube_path(site):
    return os.path.join(CUBES, f"site_{site:02d}.zarr")


def done_path(site):
    return os.path.join(CUBES, f"site_{site:02d}.done")
