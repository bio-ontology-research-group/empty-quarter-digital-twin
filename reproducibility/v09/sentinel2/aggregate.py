"""Merge per-site scene tables, compute QC numbers, and the descriptive rain-vs-NDVI first look.

usage: aggregate.py [OUTDIR]   (default ROOT/products)
Weather: daily_weather_canonical.tsv (Rain_mm; same numbers as Precip_mm), 66 of the 81 sites by label.
"""
import os, sys, glob, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "products")
os.makedirs(OUT, exist_ok=True)
rep = {}

sites = read_sites()
frames = [pd.read_csv(p, sep="\t", dtype={"site": str, "baselines": str, "boa_offsets_dn": str, "boa_applied_by_source": str}) for p in sorted(glob.glob(os.path.join(SUMM, "site_*.scenes.tsv.gz")))]
df = pd.concat(frames, ignore_index=True)
df["date"] = pd.to_datetime(df["date"])
df["year"] = df.date.dt.year
df.sort_values(["site_idx", "date"]).to_csv(os.path.join(OUT, "sentinel2_scene_summary.tsv.gz"), sep="\t", index=False,
                                            float_format="%.5g", compression="gzip")
rep["n_site_dates"] = int(len(df)); rep["n_sites_with_cube"] = int(df.site_idx.nunique())
rep["date_min"] = str(df.date.min().date()); rep["date_max"] = str(df.date.max().date())
rep["n_source_items"] = int(df.n_items.sum())

# ---- QC 1: scenes per site per year
py = df.pivot_table(index=["site_idx", "site"], columns="year", values="date", aggfunc="count", fill_value=0)
py.to_csv(os.path.join(OUT, "qc_scenes_per_site_year.tsv"), sep="\t")
rep["scenes_per_site_year_median_by_year"] = {int(k): float(v) for k, v in py.median().items()}
rep["scenes_per_site_total"] = dict(min=int(py.sum(1).min()), median=float(py.sum(1).median()), max=int(py.sum(1).max()))
miss = [(i, s["label"]) for i, s in sites.items() if i not in set(df.site_idx)]
rep["sites_without_cube"] = miss
clear_any = df.groupby("site_idx").valid_frac.apply(lambda x: (x >= 0.5).sum())
rep["sites_with_zero_clear_scenes_(valid>=0.5)"] = [int(i) for i in sites if clear_any.get(i, 0) == 0]

# ---- QC 2: valid fraction
rep["valid_frac_median_all_scenes"] = float(df.valid_frac.median())
rep["valid_frac_alt_median_all_scenes"] = float(df.valid_frac_alt.median())
vs = df.groupby(["site_idx", "site"]).agg(n_scenes=("date", "count"), valid_frac_median=("valid_frac", "median"),
                                          valid_frac_alt_median=("valid_frac_alt", "median"),
                                          clear50=("valid_frac", lambda x: int((x >= 0.5).sum())),
                                          ndvi_med_median=("ndvi_med", "median"), ndvi_p90_median=("ndvi_p90", "median"),
                                          msavi2_med_median=("msavi2_med", "median")).reset_index()
vs.to_csv(os.path.join(OUT, "qc_per_site.tsv"), sep="\t", index=False, float_format="%.5g")
rep["valid_frac_site_median_range"] = [float(vs.valid_frac_median.min()), float(vs.valid_frac_median.max())]
rep["share_scenes_valid_ge_0.9"] = float((df.valid_frac >= 0.9).mean())
rep["share_scenes_valid_ge_0.5"] = float((df.valid_frac >= 0.5).mean())

# ---- QC 3: SCL class frequencies (mean pixel share across all scenes; equal-size windows so pixel-weighted)
names = "nodata sat dark shadow veg notveg water unclass cloud_med cloud_high cirrus snow".split()
fr = pd.DataFrame({"class": range(12), "name": names,
                   "mean_share_all_scenes": [df[f"f_scl{c}"].mean() for c in range(12)],
                   "mean_share_scenes_valid_ge_0.5": [df.loc[df.valid_frac >= .5, f"f_scl{c}"].mean() for c in range(12)]})
fr.to_csv(os.path.join(OUT, "qc_scl_class_freq.tsv"), sep="\t", index=False, float_format="%.5g")
rep["scl_freq"] = {r["name"]: round(r["mean_share_all_scenes"], 5) for _, r in fr.iterrows()}
# bright-sand false-cloud sensitivity
flag = df[["f_scl3", "f_scl8", "f_scl9", "f_scl10"]].sum(axis=1)
rep["reinstated_pixels_share_of_flagged_(3,8,9,10)"] = float(df.reinstated_frac.sum() / flag.sum())
rep["scenes_with_flagged_frac>0"] = float((flag > 0).mean())
rep["scenes_where_reinstated_gt_5pct_of_window"] = float((df.reinstated_frac > .05).mean())
ok = df.ndvi_med.notna() & df.ndvi_med_alt.notna()
d = (df.ndvi_med_alt - df.ndvi_med)[ok]
rep["ndvi_med_alt_minus_base"] = dict(median=float(d.median()), p5=float(d.quantile(.05)), p95=float(d.quantile(.95)), mean_abs=float(d.abs().mean()))
rep["valid_frac_alt_minus_base_median"] = float((df.valid_frac_alt - df.valid_frac).median())
cl = df[(df.cloud_frac > 0.1)]
rep["scenes_cloud_frac_gt_10pct"] = int(len(cl)); rep["of_which_alt_valid_gt_0.5"] = int((cl.valid_frac_alt > .5).sum())

# ---- QC 4: continuity across 25 Jan 2022
pers = df.groupby("site_idx").ndvi_p90.median().sort_values()
least = pers.index[:20]
def per_site_med(a, b, col):
    sel = df[(df.site_idx.isin(least)) & (df.date >= a) & (df.date < b) & (df.valid_frac >= 0.9)]
    return sel.groupby("site_idx")[col].median(), sel
cont = {}
for name, (a0, a1, b0, b1) in {"Dec2021_vs_Feb2022": ("2021-12-01", "2022-01-01", "2022-02-01", "2022-03-01"),
                               "ctl_Dec2022_vs_Feb2023": ("2022-12-01", "2023-01-01", "2023-02-01", "2023-03-01"),
                               "ctl_Dec2023_vs_Feb2024": ("2023-12-01", "2024-01-01", "2024-02-01", "2024-03-01"),
                               "ctl_Dec2020_vs_Feb2021": ("2020-12-01", "2021-01-01", "2021-02-01", "2021-03-01"),
                               "ctl_Dec2019_vs_Feb2020": ("2019-12-01", "2020-01-01", "2020-02-01", "2020-03-01")}.items():
    r = {}
    for col in ("b04_med", "b08_med"):
        x, sa = per_site_med(a0, a1, col); y, sb = per_site_med(b0, b1, col)
        j = pd.concat([x, y], axis=1, keys=["a", "b"]).dropna()
        r[col] = dict(median_before=float(x.median()), median_after=float(y.median()), median_paired_diff=float((j.b - j.a).median()), n_sites=int(len(j)))
    r["n_scenes"] = [int(len(sa)), int(len(sb))]
    r["frac_baseline_ge_04"] = [float(sa.baselines.str.split(",").str[0].astype(float).ge(4).mean()), float(sb.baselines.str.split(",").str[0].astype(float).ge(4).mean())]
    r["frac_offset_subtracted_by_us"] = [float(sa.boa_offsets_dn.str.split(",").str[0].astype(int).ne(0).mean()), float(sb.boa_offsets_dn.str.split(",").str[0].astype(int).ne(0).mean())]
    cont[name] = r
rep["continuity_25Jan2022"] = cont
# harmonisation audit: median B04 of the 20 least-vegetated sites by processing baseline and subtraction applied, clear scenes
lv = df[df.site_idx.isin(least) & (df.valid_frac >= 0.9)].copy()
lv["bl"] = lv.baselines.str.split(",").str[0]
lv["off"] = lv.boa_offsets_dn.str.split(",").str[0]
lv["src_applied"] = lv.boa_applied_by_source.str.split(",").str[0]
aud = lv.groupby(["bl", "src_applied", "off"]).agg(n=("date", "count"), b04_med=("b04_med", "median"), b08_med=("b08_med", "median")).reset_index()
aud.to_csv(os.path.join(OUT, "qc_harmonisation_audit.tsv"), sep="\t", index=False, float_format="%.4f")
rep["harmonisation_audit_rows"] = aud.to_dict("records")
rep["n_scenes_offset_subtracted_by_us"] = int((df.boa_offsets_dn.str.split(",").str[0] != "0").sum())
rep["least_vegetated_sites"] = [sites[i]["label"] for i in least]

# ---- Diagnostic: rain events vs NDVI
w = pd.read_csv(os.path.join(ROOT, "weather", "daily_weather_canonical.tsv"), sep="\t", comment="#", dtype={"Site": str})
w["Date"] = pd.to_datetime(w.Date)
lab2idx = {s["label"]: i for i, s in sites.items()}
w["site_idx"] = w.Site.map(lab2idx)
rep["weather_sites_unmatched"] = sorted(set(w.Site[w.site_idx.isna()]))
rep["sites_without_weather"] = [s["label"] for i, s in sites.items() if i not in set(w.site_idx.dropna().astype(int))]
w = w.dropna(subset=["site_idx"]); w["site_idx"] = w.site_idx.astype(int)
TH, EVENT_END = 5.0, pd.Timestamp("2025-11-02")   # weather ends 2026-02-01: keep full 90 d after windows
clear = df[(df.valid_frac >= 0.5) & df.ndvi_med.notna()].copy()   # clear scene: >=50% valid pixels
ev_rows, dry_vals, placebo = [], [], []
rng = np.random.default_rng(1)
for si, g in w.groupby("site_idx"):
    g = g.sort_values("Date").set_index("Date")
    p = g.Rain_mm
    days = p[p >= TH]
    # merge runs of rain days separated by <=1 dry day into one event (date = first day, depth = sum of run)
    events = []
    for d0 in days.index:
        if events and (d0 - events[-1]["last"]).days <= 2:
            events[-1]["depth"] += float(p[d0]); events[-1]["last"] = d0
        else:
            events.append(dict(date=d0, last=d0, depth=float(p[d0])))
    cs = clear[clear.site_idx == si].sort_values("date")
    if cs.empty: continue
    t = cs.date.values; v = cs.ndvi_med.values; vp = cs.ndvi_p90.values
    evdates = np.array([e["date"] for e in events], dtype="datetime64[ns]")
    # dry scenes: <2 mm in the prior 60 days
    cum60 = p.rolling("60D", closed="left").sum()
    for dd, val in zip(cs.date, v):
        if dd in cum60.index and cum60[dd] < 2 and not np.isnan(cum60[dd]): dry_vals.append((si, dd, val))
    def window(d0):
        before = v[(t >= np.datetime64(d0 - pd.Timedelta(days=30))) & (t < np.datetime64(d0))]
        aft = v[(t >= np.datetime64(d0 + pd.Timedelta(days=10))) & (t <= np.datetime64(d0 + pd.Timedelta(days=90)))]
        return before, aft
    for e in events:
        if e["date"] > EVENT_END: continue
        b, a = window(e["date"])
        others = [x for x in evdates if np.datetime64(e["date"] - pd.Timedelta(days=30)) <= x <= np.datetime64(e["date"] + pd.Timedelta(days=90)) and x != np.datetime64(e["date"]) and not (np.datetime64(e["date"]) <= x <= np.datetime64(e["last"]))]
        ev_rows.append(dict(site_idx=si, site=sites[si]["label"], event_date=e["date"].date(), rain_mm=round(e["depth"], 1),
                            ndvi_before_median=np.median(b) if len(b) else np.nan, n_before=len(b),
                            ndvi_after_max=a.max() if len(a) else np.nan, ndvi_after_median=np.median(a) if len(a) else np.nan, n_after=len(a),
                            other_event_in_window=len(others) > 0))
    # placebo dates: days with no >=5 mm in prior 30 d and following 90 d... (no event within [-30,+90])
    clean_days = [d0 for d0 in p.index if d0 <= EVENT_END and not any(np.datetime64(d0 - pd.Timedelta(days=30)) <= x <= np.datetime64(d0 + pd.Timedelta(days=90)) for x in evdates)]
    for d0 in rng.choice(np.array(clean_days, dtype="datetime64[ns]"), size=min(30, len(clean_days)), replace=False) if clean_days else []:
        d0 = pd.Timestamp(d0); b, a = window(d0)
        if len(b) and len(a): placebo.append(dict(site_idx=si, d_median=np.median(a) - np.median(b), d_max=a.max() - np.median(b)))
ev = pd.DataFrame(ev_rows)
ev.to_csv(os.path.join(OUT, "diag_rain_events.tsv"), sep="\t", index=False, float_format="%.4g")
ok = ev[(ev.n_before >= 1) & (ev.n_after >= 2)].copy()
ok["d_median"] = ok.ndvi_after_median - ok.ndvi_before_median; ok["d_max"] = ok.ndvi_after_max - ok.ndvi_before_median
pl = pd.DataFrame(placebo)
dry = pd.DataFrame(dry_vals, columns=["site_idx", "date", "ndvi"])
sd_site = dry.groupby("site_idx").ndvi.agg(["std", "count"]); sd_site = sd_site[sd_site["count"] >= 5]
# scene-to-scene noise: robust, from successive differences of clear dry-period scenes (<=10 d apart)
dd = []
for si, g in dry.sort_values("date").groupby("site_idx"):
    gg = g.reset_index(drop=True); gap = gg.date.diff().dt.days
    dd += list((gg.ndvi.diff()[gap <= 10]).dropna())
dd = np.array(dd)
from scipy.stats import spearmanr
rep["diagnostic"] = dict(
    rain_threshold_mm=TH, n_sites_with_weather_and_clear_scenes=int(ev.site_idx.nunique()), n_events=int(len(ev)), n_events_usable=int(len(ok)),
    clear_scene_definition="valid_frac>=0.5 and finite NDVI (whole-window median)",
    dry_scene_definition="clear scene with <2 mm rain in the preceding 60 days", n_dry_scenes=int(len(dry)),
    ndvi_sd_dry_pooled=float(dry.ndvi.std()), ndvi_sd_dry_per_site_median=float(sd_site["std"].median()),
    ndvi_sd_dry_per_site_p90=float(sd_site["std"].quantile(.9)),
    ndvi_successive_diff_robust_sd=float(1.4826 * np.median(np.abs(dd - np.median(dd))) / np.sqrt(2)) if len(dd) else None,
    ndvi_overall_median_dry=float(dry.ndvi.median()),
    events_d_median=dict(median=float(ok.d_median.median()), mean=float(ok.d_median.mean()), p25=float(ok.d_median.quantile(.25)), p75=float(ok.d_median.quantile(.75)), frac_gt0=float((ok.d_median > 0).mean())),
    events_d_max=dict(median=float(ok.d_max.median()), p25=float(ok.d_max.quantile(.25)), p75=float(ok.d_max.quantile(.75)), frac_gt0=float((ok.d_max > 0).mean())),
    placebo_n=int(len(pl)),
    placebo_d_median=dict(median=float(pl.d_median.median()), p25=float(pl.d_median.quantile(.25)), p75=float(pl.d_median.quantile(.75)), frac_gt0=float((pl.d_median > 0).mean())) if len(pl) else None,
    placebo_d_max=dict(median=float(pl.d_max.median()), p25=float(pl.d_max.quantile(.25)), p75=float(pl.d_max.quantile(.75)), frac_gt0=float((pl.d_max > 0).mean())) if len(pl) else None,
    spearman_depth_vs_d_max=[float(x) for x in spearmanr(ok.rain_mm, ok.d_max, nan_policy="omit")],
    spearman_depth_vs_d_median=[float(x) for x in spearmanr(ok.rain_mm, ok.d_median, nan_policy="omit")],
)
for lo, hi in ((5, 10), (10, 20), (20, 1e9)):
    s = ok[(ok.rain_mm >= lo) & (ok.rain_mm < hi)]
    rep["diagnostic"][f"depth_{lo}_{int(hi) if hi < 1e8 else 'inf'}"] = dict(n=int(len(s)), d_median_median=float(s.d_median.median()) if len(s) else None,
                                                                              d_max_median=float(s.d_max.median()) if len(s) else None)
big = ok.sort_values("rain_mm", ascending=False).head(25)
big.to_csv(os.path.join(OUT, "diag_rain_events_top25_by_depth.tsv"), sep="\t", index=False, float_format="%.4g")

# ---- Figure: 3 highest p90 sites and 3 typical sites (with weather)
have_w = set(w.site_idx)
cand = vs[vs.site_idx.isin(have_w)].copy()
top = cand.sort_values("ndvi_p90_median", ascending=False).head(3)
med = cand.ndvi_p90_median.median()
numeric = cand[cand.site.astype(str).str.fullmatch(r"\d+") & ~cand.site_idx.isin(top.site_idx)]
typ = numeric.iloc[(numeric.ndvi_p90_median - med).abs().argsort()[:3]]
sel = list(top.site_idx) + list(typ.site_idx)
rep["figure_sites"] = {"highest_p90": [sites[i]["label"] for i in top.site_idx], "typical": [sites[i]["label"] for i in typ.site_idx], "median_site_p90": float(med)}
fig, axs = plt.subplots(3, 2, figsize=(13, 9), sharex=True)
for ax, si in zip(axs.T.ravel() if False else axs.ravel(), sel):
    c = clear[clear.site_idx == si]
    ax.plot(c.date, c.ndvi_p90, color="#9ecae1", lw=0.8, marker=".", ms=3, label="p90 of valid pixels")
    ax.plot(c.date, c.ndvi_med, color="#08519c", lw=1.0, marker="o", ms=2.5, label="median of valid pixels")
    g = w[w.site_idx == si]; ev_s = g[g.Rain_mm >= TH]
    ax2 = ax.twinx(); ax2.vlines(ev_s.Date, 0, ev_s.Rain_mm, color="#cb181d", lw=1.6, alpha=.8, label="rain >= 5 mm")
    ax2.set_ylim(0, max(60, ev_s.Rain_mm.max() * 1.1 if len(ev_s) else 60)); ax2.invert_yaxis(); ax2.set_ylabel("rain (mm/day)", color="#cb181d", fontsize=8)
    ax2.tick_params(labelsize=8)
    tag = "highest p90" if si in set(top.site_idx) else "typical"
    ax.set_title(f"site {sites[si]['label']} ({tag}); site NDVI p90 median {cand.set_index('site_idx').ndvi_p90_median[si]:.3f}", fontsize=9)
    lo, hi = np.nanpercentile(np.r_[c.ndvi_med, c.ndvi_p90], [0.5, 99.5]); ax.set_ylim(lo - 0.01, hi + 0.01)
    ax.set_ylabel("NDVI", fontsize=8); ax.tick_params(labelsize=8); ax.set_xlim(pd.Timestamp("2022-01-01"), pd.Timestamp("2026-11-15")); ax.grid(alpha=.25)
axs[0, 0].legend(fontsize=7, loc="lower left")
fig.suptitle("Sentinel-2 L2A NDVI (clear scenes, valid fraction >= 0.5) and daily rain >= 5 mm (red, inverted axis); y-range clipped to 0.5-99.5 percentile", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "diag_ndvi_timeseries.png"), dpi=140)
json.dump(rep, open(os.path.join(OUT, "qc_report.json"), "w"), indent=1, default=str)
print(json.dumps(rep, indent=1, default=str))
