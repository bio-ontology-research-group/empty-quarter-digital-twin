"""Shared inputs and resampling for the biological-state module (v0.10).

Inputs (all committed):
  data/v03/sample_evidence.tsv          panel (site, compartment, campaign, coordinates) and the catalogue-independent
                                        read markers (genome equivalents from the 60 % identity read screen)
  data/v03/mag_evidence.tsv             class memberships of the 5,438 species representatives
  data/sources/coverm_rep_abundance_long.tsv.gz
                                        primary mapping product (all reads, full catalogue), percent of reads per genome
  reviews/revision-20261124/holdout_remap/library_endpoints_C{3,4,5}.tsv
                                        hold-out mapping (first 10 million read pairs, catalogue of campaigns 1..k,
                                        10 % covered-fraction rule): per-library carrier shares and mapped share

Carrier shares are in percent of mapped reads throughout. Visits are site x compartment x campaign means of libraries.
Spatial blocks: the 61 sites ordered by longitude along the transect (west to east) and cut into six contiguous groups
of ten or eleven neighbouring sites (as the six latitude-defined blocks of the companion virome study).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
OUT = ROOT / "reviews/v10/state"
HOLDOUT = ROOT / "reviews/revision-20261124/holdout_remap"
COMPARTMENTS = ("Surface", "Deep", "PlantRoot")
COMP_LABEL = {"Surface": "surface", "Deep": "shallow subsurface", "PlantRoot": "root-adjacent"}
CLASSES = {"h2": "h2_carrier_union", "cbb": "cbb_all_steps_detected", "h2cbb": "h2_cbb_all_steps", "co": "co_form1"}
ENDPOINTS = ("h2", "cbb", "h2cbb", "co", "mapped")
ENDPOINT_LABEL = {"h2": "Hydrogenase carriers", "cbb": "CBB carriers", "h2cbb": "Hydrogenase and CBB carriers",
                  "co": "CO carriers", "mapped": "Mapped reads"}
N_BLOCKS = 6
B_SITE = 5000            # bootstrap replicates
B_BLOCK = 5000
SEEDS = {"holdout": 20261202, "reads": 20261203, "contrast": 20261204, "composition": 20261205}


def panel() -> pd.DataFrame:
    S = pd.read_csv(ROOT / "data/v03/sample_evidence.tsv", sep="\t")
    S["site"] = S.site.astype(str)
    S["trip"] = S.trip_num.astype(int)
    return S.set_index("sample")


def mag() -> pd.DataFrame:
    return pd.read_csv(ROOT / "data/v03/mag_evidence.tsv", sep="\t").set_index("rep")


def primary_shares() -> tuple[pd.DataFrame, list[str]]:
    """Carrier shares (percent of mapped reads) under the primary mapping product; libraries whose mapping has no
    usable weights (NaN rows, i.e. no mapped read) are returned separately and never enter any statistic."""
    S, M = panel(), mag()
    L = pd.read_csv(ROOT / "data/sources/coverm_rep_abundance_long.tsv.gz", sep="\t", names=["sample", "rep", "pct"])
    bad = sorted(L.loc[L.pct.isna(), "sample"].unique())
    L = L[~L["sample"].isin(bad) & L.rep.ne("unmapped") & L["sample"].isin(S.index)]
    tot = L.groupby("sample").pct.sum()
    out = pd.DataFrame({"mapped": tot})
    for n, col in CLASSES.items():
        members = set(M.index[M[col].astype(bool)])
        out[n] = 100 * L.pct.where(L.rep.isin(members), 0.).groupby(L["sample"]).sum().reindex(tot.index) / tot
    out = out[tot > 0]
    excluded = sorted(set(S.index) - set(out.index))
    return out.join(S[["site", "compartment", "trip", "lat", "lon"]]), excluded


def holdout_endpoints(k: int) -> pd.DataFrame:
    E = pd.read_csv(HOLDOUT / f"library_endpoints_C{k}.tsv", sep="\t", index_col=0)
    E["site"] = E.site.astype(str)
    E["trip"] = E.trip.astype(int)
    return E


def visits(E: pd.DataFrame, cols=ENDPOINTS) -> pd.DataFrame:
    return E.groupby(["site", "compartment", "trip"], as_index=False)[list(cols)].mean()


def blocks() -> dict[str, int]:
    """site -> spatial block (0..5, west to east)."""
    S = panel()
    lon = S.groupby("site").lon.mean().sort_values(kind="mergesort")
    out = {}
    for b, chunk in enumerate(np.array_split(lon.index.to_numpy(), N_BLOCKS)):
        for s in chunk:
            out[str(s)] = b
    return out


def resampler(groups: np.ndarray, rng: np.random.Generator):
    """Index arrays of a cluster bootstrap that resamples the distinct values of `groups` with replacement."""
    groups = np.asarray(groups)
    u = np.unique(groups)
    idx = {g: np.where(groups == g)[0] for g in u}

    def draw():
        return np.concatenate([idx[g] for g in rng.choice(u, len(u))])
    return draw


def interval(x) -> list[float]:
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def sig(x):
    if isinstance(x, (float, np.floating)):
        return float(f"{float(x):.6g}")
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, dict):
        return {str(k): sig(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [sig(v) for v in x]
    return x


def write_json(name: str, obj: dict) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / name
    p.write_text(json.dumps(sig(obj), indent=1, sort_keys=False) + "\n")
    return p
