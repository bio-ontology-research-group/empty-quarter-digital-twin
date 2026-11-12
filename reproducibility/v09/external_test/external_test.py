"""External test of the capacity-to-rate link (EQ-BioDT v0.9).

The process model (src/eq_biodt/v03/process.py) uses the first-order uptake coefficient
    k_g = k_g_s * gamma_g * A(psi) * q10**((T - reference_temp_c)/10).
gamma_g (src/eq_biodt/v03/community.py:gamma) is 1 (reference), 1[q>0] (gate) or q/median(q) (proportional), where
q is the mapped-read share of the reasoner-entailed carrier class (H2CarrierMAG = group 1l | 1h | 2a carriers;
COCarrierMAG = form-I coxL carriers) and the median is over the 550-sample EQ panel. Read-level genome equivalents
(total_h2_marker_ge = hydB_1l + hydB_1h + hydB_2a; coxL_formI; 60 % identity floor, evidence.py) enter only through
the closure premise and the share bridge q = GE * ratio (community.cohort_relation). External soils have no mapping to
the EQ MAG catalogue, so their gamma is computed through that bridge with the central (median) ratio:
    gamma_ext = GE * ratio_median / median(q)        (proportional coupling)
The gate coupling gives gamma = 1 for every soil with any marker read and cannot rank soils.

Inputs (read only): data/external/trace_gas_external/{derived/*_gene_capacity.tsv, *_tidy.tsv, per-study supplements}.
Outputs: data/external/trace_gas_external/derived/external_test/.
Usage: uv run python -I reproducibility/v09/external_test/external_test.py
"""
from __future__ import annotations

import itertools
import json
import sys
from math import factorial
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from eq_biodt.v03 import community  # noqa: E402

EXT = ROOT / "data/external/trace_gas_external"
OUT = EXT / "derived/external_test"
ID_FLOOR = 60
SEED = 20261112
N_MC = 1_000_000
R_GAS, P_ATM = 8.314, 101325.0
CELL_16S_COPIES = 4.2            # 16S copies per genome (Vetrovsky & Baldrian 2013), the value Ortiz et al. used
RHO_S = 2.65e6                   # particle density g m-3 (assumption; the model has porosity but no bulk density)

# ----------------------------------------------------------------------------------------------- model constants
PAR = {p["id"]: p for p in json.loads((ROOT / "data/external/twin_parameter_ranges.json").read_text())["parameters"]}
SCEN = {p["id"]: p for p in json.loads((ROOT / "data/external/twin_scenario_ranges.json").read_text())["inputs"]}
from eq_biodt.v03.process import Parameters  # noqa: E402

DEF = Parameters(k_h2_s=PAR["k_h2_s"]["value"], k_co_s=PAR["k_co_s"]["value"])
MED = community.medians()
REL = {g: community.cohort_relation(c) for g, c in community.GAS_CLASS.items()}
GAMMA_PER_GE = {g: REL[g]["ratio_median"] / MED[community.GAS_CLASS[g]] for g in ("h2", "co")}
RHO_B = (1 - DEF.porosity) * RHO_S
T_LO, T_HI = SCEN["temp_c"]["quantiles"]["p05"], SCEN["temp_c"]["quantiles"]["p95"]

ROWS: list[dict] = []


def stat(**kw):
    ROWS.append(kw)


# ---------------------------------------------------------------------------------------------- permutation tests
def _rho(x, y):
    return float(stats.spearmanr(x, y).statistic)


def _exact_dp(n):
    """Counts of permutations pi of 0..n-1 by S = sum (i - pi(i))^2 (dynamic programme over used-value subsets)."""
    smax = n * (n * n - 1) // 3
    layer = {0: np.zeros(smax + 1)}
    layer[0][0] = 1.0
    for i in range(n):
        nxt: dict[int, np.ndarray] = {}
        for mask, cnt in layer.items():
            for v in range(n):
                if mask >> v & 1:
                    continue
                d = (i - v) ** 2
                m2 = mask | (1 << v)
                arr = nxt.get(m2)
                if arr is None:
                    arr = nxt[m2] = np.zeros(smax + 1)
                arr[d:] += cnt[:smax + 1 - d]
        layer = nxt
    (counts,) = layer.values()
    assert round(counts.sum()) == factorial(n)
    return counts


_DP_CACHE: dict[int, np.ndarray] = {}


def spearman_perm(x, y):
    """Spearman rho, two-sided and one-sided (rho > 0) permutation p, and the method used."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    rho = _rho(x, y)
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    ties = len(set(rx)) < n or len(set(ry)) < n
    eps = 1e-12
    if n <= 9:
        perms = np.array(list(itertools.permutations(range(n))))
        ryp = ry[perms]
        rxc, ryc = rx - rx.mean(), ryp - ryp.mean(axis=1, keepdims=True)
        r = (ryc @ rxc) / np.sqrt((ryc ** 2).sum(axis=1) * (rxc ** 2).sum())
        return rho, float(np.mean(np.abs(r) >= abs(rho) - eps)), float(np.mean(r >= rho - eps)), \
            f"exact enumeration ({len(perms)} permutations)"
    if not ties:
        counts = _DP_CACHE.setdefault(n, _exact_dp(n))
        s = np.arange(len(counts))
        r = 1 - 6 * s / (n * (n * n - 1))
        tot = counts.sum()
        return rho, float(counts[np.abs(r) >= abs(rho) - eps].sum() / tot), float(counts[r >= rho - eps].sum() / tot), \
            f"exact null distribution over all {n}! permutations (dynamic programme)"
    rng = np.random.default_rng(SEED)
    r = np.empty(N_MC)
    rxc = rx - rx.mean()
    for k in range(0, N_MC, 100_000):
        ryp = rng.permuted(np.tile(ry, (100_000, 1)), axis=1)
        ryc = ryp - ryp.mean(axis=1, keepdims=True)
        r[k:k + 100_000] = (ryc @ rxc) / np.sqrt((ryc ** 2).sum(axis=1) * (rxc ** 2).sum())
    return rho, float((np.sum(np.abs(r) >= abs(rho) - eps) + 1) / (N_MC + 1)), \
        float((np.sum(r >= rho - eps) + 1) / (N_MC + 1)), f"Monte Carlo permutation ({N_MC}, ties present, seed {SEED})"


def pooled_perm(df, xcol, ycol):
    """Correlation of within-study scaled ranks (rank-0.5)/n, stratified permutation (rates permuted within study)."""
    parts = []
    for _, g in df.groupby("study"):
        parts.append(((stats.rankdata(g[xcol]) - .5) / len(g), (stats.rankdata(g[ycol]) - .5) / len(g)))
    x = np.concatenate([p[0] for p in parts])
    xc = x - x.mean()

    def r_of(ys):
        yc = ys - ys.mean(axis=-1, keepdims=True)
        return (yc @ xc) / np.sqrt((yc ** 2).sum(axis=-1) * (xc ** 2).sum())

    obs = float(r_of(np.concatenate([p[1] for p in parts])))
    rng = np.random.default_rng(SEED)
    r = np.empty(N_MC)
    for k in range(0, N_MC, 100_000):
        r[k:k + 100_000] = r_of(np.concatenate([rng.permuted(np.tile(p[1], (100_000, 1)), axis=1) for p in parts],
                                               axis=1))
    eps = 1e-12
    return obs, float((np.sum(np.abs(r) >= abs(obs) - eps) + 1) / (N_MC + 1)), \
        float((np.sum(r >= obs - eps) + 1) / (N_MC + 1)), len(x)


# ---------------------------------------------------------------------------------------------- data assembly
def capacity(study):
    c = pd.read_csv(EXT / f"derived/{study}_gene_capacity.tsv", sep="\t")
    c = c.loc[c.id_floor.eq(ID_FLOOR)].set_index("paper_sample")
    out = pd.DataFrame({"ge_1l": c.hydB_1l, "ge_1h": c.hydB_1h, "ge_2a": c.hydB_2a, "ge_coxL_formI": c.coxL_formI})
    out["ge_h2_total"] = out.ge_1l + out.ge_1h + out.ge_2a
    return out


def tidy(study):
    return pd.read_csv(EXT / f"{study}_tidy.tsv", sep="\t")


def hutchinson():
    t = tidy("hutchinson2026")
    cap = capacity("hutchinson2026")
    s16 = t.loc[t.measured_variable.eq("16S rRNA gene copies (qPCR)")].set_index("sample_id").value
    rates = {}
    for gas, var in (("h2", "H2 oxidation rate (bulk)"), ("co", "CO oxidation rate (bulk)")):
        r = t.loc[t.measured_variable.eq(var)].copy()
        r["T"] = r.temperature.str.replace(" C", "", regex=False).astype(float)
        rates[gas] = r.pivot(index="T", columns="sample_id", values="value").astype(float)
    return cap, s16, rates


def ortiz():
    import openpyxl
    t = tidy("ortiz2021")
    cap = capacity("ortiz2021")
    s16 = t.loc[t.measured_variable.eq("16S rRNA gene copies (qPCR)") & t.unit.eq("copies per g wet soil")] \
        .set_index("sample_id").value
    wb = openpyxl.load_workbook(EXT / "ortiz2021/biorxiv_preprint/media-9.xlsx", read_only=True, data_only=True)
    rows = list(wb["Rate"].iter_rows(values_only=True))
    hdr = rows[1]
    df = pd.DataFrame(rows[2:], columns=hdr).dropna(subset=["Sample"])
    df = df.rename(columns={"k (heat-killed corrected)": "k_corr", "Same magnitude as measurement error in controls?":
                            "below_error", "Bulk oxidation rate at atmo conc (nmol hr-1 gwet wt-1)": "rate_pub"})
    cf = {r[0]: r[1] for r in wb["Correction factor"].iter_rows(values_only=True) if r[0]}
    # our conversion: k [h-1] * C_atm [nM] * V_vial [L] / m_soil [g]; constants from the sheet and the SI methods (2 g)
    conc = {"H2": 22.8, "CO": 3.88}
    v_l, m_g = 0.12, 2.0
    assert str(cf["Volumn of gas vial"]).startswith("0.12") and str(cf["Temperature"]).startswith("283")
    df = df.loc[df.Gas.isin(["H2", "CO"])].copy()                 # CH4 is outside this test
    df["rate_ours"] = np.where(df.below_error.eq("No"), df.k_corr.astype(float) * df.Gas.map(conc) * v_l / m_g, np.nan)
    pub = pd.to_numeric(df.rate_pub, errors="coerce")
    ok = pub.notna()
    dev = float(np.max(np.abs(df.rate_ours[ok] / pub[ok] - 1)))
    nd_mismatch = int((pub.isna() != df.rate_ours.isna()).sum())
    stat(section="data", gas="h2+co", study="Ortiz2021", subset="H2 and CO replicates", temperature_c=10, predictor="",
         n=int(ok.sum()), statistic="max relative deviation, our k*C*V/m vs published bulk rate", estimate=dev,
         note=f"non-detect pattern mismatches: {nd_mismatch} of {len(df)} rows")
    rates = {}
    for gas in ("H2", "CO"):
        g = df.loc[df.Gas.eq(gas)]
        m = g.groupby("Sample").rate_ours.mean()
        nd = g.groupby("Sample").below_error.apply(lambda s: bool((s == "Yes").all()))
        part = g.groupby("Sample").below_error.apply(lambda s: bool((s == "Yes").any() and not (s == "Yes").all()))
        if part.any():
            raise ValueError("Ortiz replicate with partial non-detect; rule undefined")
        rates[gas.lower()] = pd.DataFrame({"rate": m, "nd": nd})
    return cap, s16, rates


def ray():
    t = tidy("ray2022")
    cap = capacity("ray2022")
    s16 = t.loc[t.measured_variable.eq("16S rRNA gene copies (qPCR)")].set_index("sample_id").value
    r = t.loc[t.measured_variable.eq("H2 oxidation rate (site mean of 3 soils)")].set_index("site").value
    site_of = {"TR": "The Ridge", "NH": "New Harbour", "MP": "Mitchell Peninsula", "TP": "Tibetan Plateau",
               "SS": "Spitsbergen Svalbard", "AFH": "Alexandra Fjord Highlands"}
    return cap, s16, r, site_of


def add_predictors(df, gas):
    df = df.copy()
    ge = df.ge_h2_total if gas == "h2" else df.ge_coxL_formI
    df["gamma"] = ge * GAMMA_PER_GE[gas]
    df["cells_per_g"] = df.s16 / CELL_16S_COPIES
    df["gamma_x_cells"] = df.gamma * df.cells_per_g
    return df


PRED = {"h2": [("gamma", "(a) gamma_H2 (model)"), ("gamma_x_cells", "(b) gamma_H2 x cells per g"),
               ("s16", "(c) 16S copies per g (null)"), ("ge_1l", "(d) group 1l GE"), ("ge_1h", "(d) group 1h GE")],
        "co": [("gamma", "(a) gamma_CO (model)"), ("gamma_x_cells", "(b) gamma_CO x cells per g"),
               ("s16", "(c) 16S copies per g (null)")]}


def rank_tests(df, gas, study, subset, temp, note=""):
    for col, label in PRED[gas]:
        rho, p2, p1, how = spearman_perm(df[col], df.rate)
        stat(section="rank", gas=gas, study=study, subset=subset, temperature_c=temp, predictor=label, n=len(df),
             statistic="Spearman rho", estimate=rho, p_two_sided=p2, p_one_sided_positive=p1, p_method=how, note=note)


def predicted_rate(gamma, gas, temp_c, ppmv):
    """Model rate per g dry soil (nmol h-1 g-1): k_ref*gamma*A*Q10^((T-Tref)/10)*C_gas/rho_b, A = 1."""
    k = DEF.k_h2_s if gas == "h2" else DEF.k_co_s
    conc = ppmv * 1e-6 * P_ATM / (R_GAS * (temp_c + 273.15))          # mol m-3 gas phase
    thermal = DEF.q10 ** ((temp_c - DEF.reference_temp_c) / 10)
    return k * gamma * 1.0 * thermal * conc / RHO_B * 1e9 * 3600


# ---------------------------------------------------------------------------------------------- analysis
def region(s):
    return "".join(ch for ch in s if ch.isalpha())


def region_optimum(rates, soils):
    """Grid temperature maximising the mean of per-soil normalised rates (rate / soil maximum) within a region."""
    out = {}
    for reg in sorted({region(s) for s in soils}):
        cols = [s for s in soils if region(s) == reg]
        norm = rates[cols] / rates[cols].max()
        out[reg] = float(norm.mean(axis=1).idxmax())
    return out


def temperature_fits(rates, gas):
    fits = {}
    for soil in rates.columns:
        r = rates[soil].dropna()
        topt = float(r.idxmax())
        rmax = float(r.max())
        res = {"topt": topt, "rmax": rmax}
        for win, lo in (("0C_to_Topt", 0.0), ("all_sub_Topt", -99.0)):
            w = r.loc[(r.index >= lo) & (r.index <= topt) & (r > 0)]
            if len(w) >= 3:
                lr = stats.linregress(w.index / 10.0, np.log(w.values))
                tq = stats.t.ppf(.975, len(w) - 2)
                q = np.exp([lr.slope, lr.slope - tq * lr.stderr, lr.slope + tq * lr.stderr])
                res[win] = {"q10": float(q[0]), "lo": float(q[1]), "hi": float(q[2]), "n": len(w),
                            "intercept": float(lr.intercept), "temps": [float(v) for v in w.index]}
                stat(section="temperature", gas=gas, study="Hutchinson2026", subset=soil, temperature_c="",
                     predictor="", n=len(w), statistic=f"Q10 fit below optimum ({win})", estimate=q[0], ci_low=q[1],
                     ci_high=q[2], note=f"temperatures {res[win]['temps']}; model default Q10 = {DEF.q10}")
        above = r.loc[r.index > topt]
        t10 = above.loc[above < .1 * rmax]
        res["t_below_10pct"] = float(t10.index.min()) if len(t10) else np.nan
        res["frac42"] = float(r.get(42.0, np.nan) / rmax)
        res["frac50"] = float(r.get(50.0, np.nan) / rmax)
        lin = np.interp([T_LO, T_HI], r.index.values, r.values)
        res["ratio_rak"] = float(lin[1] / lin[0]) if lin[0] > 0 else np.nan
        for k, v, note in (("topt", topt, "grid temperature of maximum measured rate"),
                           ("t_below_10pct", res["t_below_10pct"], "first grid temperature above Topt with rate < 10% of max"),
                           ("frac42", res["frac42"], "rate at 42 C / maximum"), ("frac50", res["frac50"], "rate at 50 C / maximum"),
                           ("ratio_rak", res["ratio_rak"],
                            f"measured rate({T_HI:.1f} C)/rate({T_LO:.1f} C), linear interpolation; model Q10=2 gives "
                            f"{DEF.q10 ** ((T_HI - T_LO) / 10):.3f}")):
            stat(section="temperature", gas=gas, study="Hutchinson2026", subset=soil, temperature_c="", predictor="",
                 n="", statistic=k, estimate=v, note=note)
        fits[soil] = res
    # pooled common slope with soil intercepts, both windows
    for win, lo in (("0C_to_Topt", 0.0), ("all_sub_Topt", -99.0)):
        xs, ys, ids = [], [], []
        for soil, res in fits.items():
            if win in res:
                r = rates[soil].dropna()
                w = r.loc[(r.index >= lo) & (r.index <= res["topt"]) & (r > 0)]
                xs += list(w.index / 10.0); ys += list(np.log(w.values)); ids += [soil] * len(w)
        d = pd.DataFrame({"x": xs, "y": ys, "id": ids})
        d["xc"] = d.x - d.groupby("id").x.transform("mean")
        d["yc"] = d.y - d.groupby("id").y.transform("mean")
        b = float((d.xc * d.yc).sum() / (d.xc ** 2).sum())
        resid = d.yc - b * d.xc
        dof = len(d) - d.id.nunique() - 1
        se = float(np.sqrt((resid ** 2).sum() / dof / (d.xc ** 2).sum()))
        tq = stats.t.ppf(.975, dof)
        stat(section="temperature", gas=gas, study="Hutchinson2026", subset=f"pooled ({d.id.nunique()} soils)",
             temperature_c="", predictor="", n=len(d), statistic=f"Q10 fit below optimum ({win}), common slope",
             estimate=np.exp(b), ci_low=np.exp(b - tq * se), ci_high=np.exp(b + tq * se),
             note="soil fixed intercepts; OLS on ln(rate)")
        fits.setdefault("_pooled", {})[win] = float(np.exp(b))
    return fits


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    stat(section="model", gas="h2", study="EQ panel", subset="", temperature_c="", predictor="", n=REL["h2"]["n"],
         statistic="gamma_H2 per GE = ratio_median/median(q_H2CarrierMAG)", estimate=GAMMA_PER_GE["h2"],
         note=f"ratio_median={REL['h2']['ratio_median']:.5f}, median q={MED['H2CarrierMAG']:.5f}")
    stat(section="model", gas="co", study="EQ panel", subset="", temperature_c="", predictor="", n=REL["co"]["n"],
         statistic="gamma_CO per GE = ratio_median/median(q_COCarrierMAG)", estimate=GAMMA_PER_GE["co"],
         note=f"ratio_median={REL['co']['ratio_median']:.5f}, median q={MED['COCarrierMAG']:.5f}")
    inputs = []

    # Hutchinson -------------------------------------------------------------------------------------------
    cap, s16, hrates = hutchinson()
    soils = list(cap.index)
    opt = {g: region_optimum(hrates[g], soils) for g in ("h2", "co")}
    for g in ("h2", "co"):
        for reg, t in opt[g].items():
            stat(section="data", gas=g, study="Hutchinson2026", subset=reg, temperature_c=t, predictor="", n="",
                 statistic="region optimum (grid, mean normalised rate, metagenome soils)", estimate=t)
    # 16S normalisation implied by the authors' own cell-specific H2 rates: (bulk / cell-specific) / 16S per g
    repo = EXT / "hutchinson2026/Antarctic-soils-thermal-sensitivity"
    hb = pd.read_csv(repo / "h2-bulk.tsv", sep="\t").set_index("TempK")
    hc = pd.read_csv(repo / "h2-cells.tsv", sep="\t").set_index("TempK")
    imp = ((hb / hc).where((hb > 0) & (hc > 0)).median() / s16.reindex(hb.columns)).dropna()
    stat(section="data", gas="h2", study="Hutchinson2026", subset=f"{len(imp)} soils", temperature_c="", predictor="",
         n=len(imp), statistic="authors' cells per g / 16S copies per g (from bulk / cell-specific rates), range",
         estimate=float(imp.median()), ci_low=float(imp.min()), ci_high=float(imp.max()),
         note="estimate = median over soils; ci columns = min and max; 1 means no copy-number correction")
    hdf = {}
    for g in ("h2", "co"):
        for label, tsel in (("10C", None), ("region optimum", "opt")):
            df = cap.copy()
            df["s16"] = s16.reindex(df.index)
            df["T"] = [10.0 if tsel is None else opt[g][region(s)] for s in df.index]
            df["rate"] = [hrates[g].at[t, s] for s, t in zip(df.index, df["T"])]
            df = add_predictors(df, g)
            hdf[(g, label)] = df
            temp = 10 if tsel is None else "region optimum: " + ", ".join(f"{k} {v:g}" for k, v in opt[g].items())
            rank_tests(df, g, "Hutchinson2026", "all 8 soils", temp)
            rank_tests(df.loc[[region(s) != "BH" for s in df.index]], g, "Hutchinson2026", "excluding BH (5 soils)",
                       temp, note="BH sample-to-run mapping medium-low confidence")
            if tsel is None:
                for s, row in df.iterrows():
                    inputs.append({"study": "Hutchinson2026", "gas": g, "unit_id": s, "temperature_c": 10, **row.to_dict(),
                                   "rate_unit": f"nmol {g.upper()} h-1 g-1 dry soil"})

    # Ortiz ------------------------------------------------------------------------------------------------
    cap, s16, orates = ortiz()
    odf = {}
    for g in ("h2", "co"):
        df = cap.copy()
        df["s16"] = s16.reindex(df.index)
        df["rate"] = orates[g].rate.reindex(df.index)
        df["nd"] = orates[g].nd.reindex(df.index)
        df = add_predictors(df, g)
        if df.nd.any():
            low = df.loc[~df.nd, "rate"].min() / 10           # below-detection soils tied below every detected rate
            prim = df.assign(rate=df.rate.where(~df.nd, low))
            rank_tests(prim, g, "Ortiz2021", f"16 soils ({int(df.nd.sum())} below detection tied lowest)", 10)
            rank_tests(df.loc[~df.nd], g, "Ortiz2021", f"{int((~df.nd).sum())} soils (below detection excluded)", 10)
            odf[g] = prim
        else:
            rank_tests(df, g, "Ortiz2021", "16 soils", 10)
            odf[g] = df
        for s, row in df.iterrows():
            inputs.append({"study": "Ortiz2021", "gas": g, "unit_id": s, "temperature_c": 10, **row.to_dict(),
                           "rate_unit": f"nmol {g.upper()} h-1 g-1 wet soil (atmospheric mixing ratio)"})

    # Ray --------------------------------------------------------------------------------------------------
    cap, s16, rsite, site_of = ray()
    df = cap.copy()
    df["s16"] = s16.reindex(df.index)
    df = add_predictors(df, "h2")
    df["site"] = [site_of[region(s)] for s in df.index]
    site = df.groupby("site")[["ge_1l", "ge_1h", "ge_2a", "ge_h2_total", "ge_coxL_formI", "s16", "gamma",
                               "cells_per_g", "gamma_x_cells"]].mean()
    site["rate_reported"] = rsite.reindex(site.index)
    n_gas = P_ATM * 114e-6 / (R_GAS * 283.15)                    # mol gas in a 114 mL headspace at 10 C
    site["rate"] = site.rate_reported * n_gas                       # nmol mol-1 h-1 g-1 read as ppbv h-1 g-1
    rank_tests(site, "h2", "Ray2022", "6 site means", 10)
    swap = site.copy()
    swap.loc[["The Ridge", "Spitsbergen Svalbard"], "rate"] = swap.loc[["Spitsbergen Svalbard", "The Ridge"], "rate"].values
    rank_tests(swap, "h2", "Ray2022", "6 site means, Ridge/Svalbard rates swapped", 10,
               note="Results text assigns 9.4 to The Ridge; caption and Supplementary 18 time courses assign it to Svalbard")
    for s, row in site.iterrows():
        inputs.append({"study": "Ray2022", "gas": "h2", "unit_id": s, "temperature_c": 10, **row.to_dict(),
                       "rate_unit": "nmol H2 h-1 g-1 (reported nmol/mol/h/g x 4.906e-3 mol headspace)"})
    stat(section="data", gas="h2", study="Ray2022", subset="", temperature_c=10, predictor="", n=6,
         statistic="headspace mol used to convert nmol/mol/h/g to nmol/h/g", estimate=n_gas,
         note="114 mL, 1 atm, 283.15 K, soil volume neglected; interpretation of the reported unit")

    # pooled -----------------------------------------------------------------------------------------------
    pools = {"h2": [("all", [hdf[("h2", "10C")].assign(study="H"), odf["h2"].assign(study="O"), site.assign(study="R")]),
                    ("excluding BH", [hdf[("h2", "10C")].loc[[region(s) != "BH" for s in hdf[("h2", "10C")].index]]
                                      .assign(study="H"), odf["h2"].assign(study="O"), site.assign(study="R")])],
             "co": [("all", [hdf[("co", "10C")].assign(study="H"), odf["co"].assign(study="O")]),
                    ("below detection excluded", [hdf[("co", "10C")].assign(study="H"),
                                                  odf["co"].loc[~odf["co"].nd.astype(bool)].assign(study="O")]),
                    ("excluding BH", [hdf[("co", "10C")].loc[[region(s) != "BH" for s in hdf[("co", "10C")].index]]
                                      .assign(study="H"), odf["co"].assign(study="O")])]}
    for g, variants in pools.items():
        for name, parts in variants:
            d = pd.concat(parts)
            studies = "+".join(sorted(set(d.study)))
            for col, label in PRED[g]:
                r, p2, p1, n = pooled_perm(d, col, "rate")
                stat(section="pooled", gas=g, study=f"pooled within-study ranks ({studies})", subset=name,
                     temperature_c=10, predictor=label, n=n, statistic="correlation of within-study scaled ranks",
                     estimate=r, p_two_sided=p2, p_one_sided_positive=p1,
                     p_method=f"stratified Monte Carlo permutation ({N_MC}, seed {SEED})")

    # magnitude --------------------------------------------------------------------------------------------
    inp = pd.DataFrame(inputs)
    ppmv = {("Hutchinson2026", "h2"): .53, ("Hutchinson2026", "co"): .10, ("Ortiz2021", "h2"): .53,
            ("Ortiz2021", "co"): .09, ("Ray2022", "h2"): .53}
    inp["ppmv_basis"] = [ppmv[(s, g)] for s, g in zip(inp.study, inp.gas)]
    inp["predicted_rate"] = [predicted_rate(gm, g, t, x) for gm, g, t, x in
                             zip(inp.gamma, inp.gas, inp.temperature_c, inp.ppmv_basis)]
    inp["ratio_pred_meas"] = inp.predicted_rate / inp.rate
    inp["implied_k_ref"] = np.where(inp.rate > 0, [PAR[f"k_{g}_s"]["value"] for g in inp.gas] / inp.ratio_pred_meas,
                                    np.nan)
    for (s, g), d in inp.groupby(["study", "gas"]):
        d = d.loc[d.rate.notna() & (d.rate > 0)]
        lr = np.log10(d.ratio_pred_meas)
        k = PAR[f"k_{g}_s"]
        inside = int(((d.implied_k_ref >= k["low"]) & (d.implied_k_ref <= k["high"])).sum())
        for statname, v in (("median ratio predicted/measured", 10 ** lr.median()),
                            ("min ratio predicted/measured", 10 ** lr.min()),
                            ("max ratio predicted/measured", 10 ** lr.max()),
                            ("median log10 ratio", lr.median()),
                            ("median implied k_ref (s-1) for ratio 1", d.implied_k_ref.median()),
                            (f"soils with implied k_ref inside prior [{k['low']:g}, {k['high']:g}]", inside)):
            stat(section="magnitude", gas=g, study=s, subset="10 C", temperature_c=10, predictor="(a) gamma",
                 n=len(d), statistic=statname, estimate=v,
                 note=f"k_ref={k['value']:g} s-1, A=1, Q10={DEF.q10:g} about {DEF.reference_temp_c:g} C, "
                      f"rho_b={RHO_B / 1e6:.2f} g cm-3, {ppmv[(s, g)]:g} ppmv")
    inp.to_csv(OUT / "external_test_inputs.tsv", sep="\t", index=False, float_format="%.6g")

    # temperature ------------------------------------------------------------------------------------------
    tf = {g: temperature_fits(hrates[g], g) for g in ("h2", "co")}
    stat(section="temperature", gas="", study="model", subset="", temperature_c="", predictor="", n="",
         statistic=f"model Q10 factor over Rub' al-Khali range {T_LO:.1f}-{T_HI:.1f} C",
         estimate=DEF.q10 ** ((T_HI - T_LO) / 10), note="q10 ** ((p95 - p05)/10), twin_scenario_ranges.json temp_c")
    # implied 16S normalisation in the authors' cell-specific H2 rates is checked in the memo inputs (not needed here)

    st = pd.DataFrame(ROWS)
    cols = ["section", "gas", "study", "subset", "temperature_c", "predictor", "n", "statistic", "estimate", "ci_low",
            "ci_high", "p_two_sided", "p_one_sided_positive", "p_method", "note"]
    st = st.reindex(columns=cols)
    st.to_csv(OUT / "external_test_statistics.tsv", sep="\t", index=False, float_format="%.6g")
    figure(hdf, odf, site, inp, hrates, tf, opt)
    print(f"wrote {len(st)} statistics to {OUT}")


def figure(hdf, odf, site, inp, hrates, tf, opt):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    st = pd.DataFrame(ROWS)
    fig = plt.figure(figsize=(16, 12.5))
    gs = fig.add_gridspec(3, 4, hspace=.45, wspace=.3)
    panels = [("h2", "Hutchinson2026", "all 8 soils", 10, hdf[("h2", "10C")], "H$_2$, Hutchinson, 10 °C"),
              ("h2", "Hutchinson2026", "all 8 soils", None, hdf[("h2", "region optimum")], "H$_2$, Hutchinson, region optimum"),
              ("h2", "Ortiz2021", "16 soils", 10, odf["h2"], "H$_2$, Ortiz, 10 °C"),
              ("h2", "Ray2022", "6 site means", 10, site, "H$_2$, Ray, 10 °C (site means)"),
              ("co", "Hutchinson2026", "all 8 soils", 10, hdf[("co", "10C")], "CO, Hutchinson, 10 °C"),
              ("co", "Ortiz2021", None, 10, odf["co"], "CO, Ortiz, 10 °C (ND tied lowest)")]
    for i, (g, s, sub, t, df, title) in enumerate(panels):
        ax = fig.add_subplot(gs[i // 4, i % 4])
        x, y = stats.rankdata(df.gamma), stats.rankdata(df.rate)
        ax.scatter(x, y, c="C0" if g == "h2" else "C3", s=30)
        for xi, yi, lab in zip(x, y, df.index):
            w = str(lab).split()
            short = (w[0][0] + "." + w[1][:3] + "".join(" " + v for v in w[2:])) if len(w) > 1 else w[0][:5]
            ax.annotate(short, (xi, yi), fontsize=6, xytext=(2, 2), textcoords="offset points")
        sel = st.loc[st.section.eq("rank") & st.gas.eq(g) & st.study.eq(s) & st.predictor.str.startswith("(a)")]
        sel = sel.loc[sel.subset.eq(sub)] if sub else sel.loc[sel.subset.str.startswith("16 soils")]
        sel = sel.loc[sel.temperature_c.astype(str).eq("10")] if t == 10 else sel.loc[sel.temperature_c.astype(str).str.startswith("region")]
        r = sel.iloc[0]
        ax.set_title(f"{title}\nrho={r.estimate:.2f}, p={r.p_two_sided:.3g}, n={r.n}", fontsize=9)
        ax.set_xlabel("rank of model gamma (predicted)", fontsize=8)
        ax.set_ylabel("rank of measured rate", fontsize=8)
        ax.plot([1, len(x)], [1, len(x)], ls=":", c="grey")
    ax = fig.add_subplot(gs[1, 2:])
    for (s, g), d in inp.loc[inp.rate > 0].groupby(["study", "gas"]):
        ax.scatter(d.rate, d.predicted_rate, label=f"{s} {g.upper()}", s=25,
                   marker="o" if g == "h2" else "s")
    lim = [1e-6, 10]
    ax.plot(lim, lim, c="k", lw=.8)
    ax.plot(lim, np.array(lim) / 10, c="k", lw=.5, ls=":")
    ax.plot(lim, np.array(lim) / 100, c="k", lw=.5, ls=":")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("measured rate, nmol h$^{-1}$ g$^{-1}$ (10 °C)", fontsize=8)
    ax.set_ylabel("model rate, k_ref·gamma·Q10 term·C/rho_b (A=1)", fontsize=8)
    ax.set_title("Magnitude: model (default k = 0.001 s$^{-1}$) vs measured; lines 1:1, 1:10, 1:100", fontsize=9)
    ax.legend(fontsize=7)
    colors = {"RR": "C0", "DML": "C2", "BH": "C1"}
    for j, g in enumerate(("h2", "co")):
        ax = fig.add_subplot(gs[2, 2 * j:2 * j + 2])
        ax.axvspan(T_LO, T_HI, color="khaki", alpha=.4, label=f"Rub' al-Khali soil T p05-p95 ({T_LO:.1f}-{T_HI:.1f} °C)")
        r = hrates[g]
        for soil in r.columns:
            v = r[soil].dropna()
            v = v.loc[v > 0]
            c = colors[region(soil)]
            ax.plot(v.index, v.values, "o-", c=c, ms=3, lw=.8, alpha=.8)
            f = tf[g][soil].get("0C_to_Topt")
            if f:
                tt = np.linspace(min(f["temps"]), max(f["temps"]), 20)
                ax.plot(tt, np.exp(f["intercept"] + np.log(f["q10"]) * tt / 10), c=c, lw=2, alpha=.6)
        ref = r.loc[10.0].median()
        tt = np.linspace(0, 50, 50)
        ax.plot(tt, ref * DEF.q10 ** ((tt - 10) / 10), "k--", lw=1.5, label="model Q10 = 2 (anchored at median 10 °C rate)")
        for reg, c in colors.items():
            ax.plot([], [], c=c, label=f"{reg} soils (thick: fitted Q10 below optimum)")
        ax.set_yscale("log"); ax.set_xlabel("incubation temperature (°C)"); ax.set_ylabel(f"bulk {g.upper()} rate, nmol h$^{{-1}}$ g$^{{-1}}$")
        pq = tf[g]["_pooled"]["0C_to_Topt"]
        ax.set_title(f"Hutchinson {g.upper()} temperature curves; pooled fitted Q10 = {pq:.2f} (0 °C to optimum)", fontsize=9)
        ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(.5, -.18), ncol=2)
    fig.savefig(OUT / "external_test_figure.png", dpi=150, bbox_inches="tight")


if __name__ == "__main__":
    main()
