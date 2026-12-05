"""LaTeX macros of the external test of the capacity-to-rate link (paper/tables/v09_external_test_numbers.tex).

Every value is looked up in data/external/trace_gas_external/derived/external_test/external_test_statistics.tsv
(written by external_test.py). Spearman rho and p use two significant digits; other values follow the rounding of the
external-test memo (memo.py): median predicted/measured ratios and rate ratios 3 significant digits, Q10 2 decimals,
optima as grid temperatures, model factor 2 decimals; the scenario-range rate ratios use 2 significant digits.
Usage: uv run python reproducibility/v09/external_test/paper_numbers.py
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
STATS = ROOT / "data/external/trace_gas_external/derived/external_test/external_test_statistics.tsv"
OUT = ROOT / "paper/tables/v09_external_test_numbers.tex"


def load() -> pd.DataFrame:
    return pd.read_csv(STATS, sep="\t", dtype={"temperature_c": str, "subset": str, "predictor": str})


def row(S: pd.DataFrame, **kw) -> pd.Series:
    d = S
    for k, v in kw.items():
        if k == "pred":
            d = d.loc[d.predictor.fillna("").str.startswith(v)]
        elif k == "stat_prefix":
            d = d.loc[d.statistic.fillna("").str.startswith(v)]
        else:
            d = d.loc[d[k].fillna("").astype(str) == str(v)]
    if len(d) != 1:
        raise KeyError(f"{kw}: {len(d)} rows")
    return d.iloc[0]


def sig2(x: float) -> str:
    s = f"{float(x):#.2g}".rstrip(".")
    if "e" in s:
        m, e = s.split("e")
        return f"\\ensuremath{{{m}\\times10^{{{int(e)}}}}}"
    return s


def g3(x: float) -> str:
    return f"{float(x):.3g}"


def macros(S: pd.DataFrame | None = None) -> list[tuple[str, str, str]]:
    S = load() if S is None else S
    m: list[tuple[str, str, str]] = []

    def rank(name, gas, study, subset, pred, section="rank", temp="10"):
        r = row(S, section=section, gas=gas, study=study, subset=subset, temperature_c=temp, pred=pred)
        m.append((f"{name}Rho", sig2(r.estimate), f"{study} {gas} {subset} {pred}: Spearman rho"))
        m.append((f"{name}P", sig2(r.p_two_sided), f"{study} {gas} {subset} {pred}: two-sided permutation p"))
        return int(r.n)

    n = rank("ExtHutchHtwo", "h2", "Hutchinson2026", "all 8 soils", "(a)")
    rank("ExtHutchSixteen", "h2", "Hutchinson2026", "all 8 soils", "(c)")
    rank("ExtHutchCO", "co", "Hutchinson2026", "all 8 soils", "(a)")
    m.append(("ExtHutchN", str(n), "Hutchinson soils with metagenomes (10 C)"))
    n = rank("ExtOrtizHtwo", "h2", "Ortiz2021", "16 soils", "(a)")
    rank("ExtOrtizCO", "co", "Ortiz2021", "16 soils (3 below detection tied lowest)", "(a)")
    m.append(("ExtOrtizN", str(n), "Ortiz soils"))
    n = rank("ExtRayHtwo", "h2", "Ray2022", "6 site means", "(a)")
    m.append(("ExtRayN", str(n), "Ray site means"))
    n = rank("ExtPooledHtwo", "h2", "pooled within-study ranks (H+O+R)", "all", "(a)", section="pooled")
    m.append(("ExtPooledHtwoN", str(n), "pooled H2 soils"))
    n = rank("ExtPooledCO", "co", "pooled within-study ranks (H+O)", "all", "(a)", section="pooled")
    m.append(("ExtPooledCON", str(n), "pooled CO soils"))

    for prefix, study, subset, section in (
        ("ExtHutch", "Hutchinson2026", "all 8 soils", "rank"),
        ("ExtOrtiz", "Ortiz2021", "16 soils", "rank"),
        ("ExtRay", "Ray2022", "6 site means", "rank"),
        ("ExtPooled", "pooled within-study ranks (H+O+R)", "all", "pooled"),
    ):
        if prefix != "ExtHutch":
            rank(prefix + "Sixteen", "h2", study, subset, "(c)", section=section)
        rank(prefix + "Density", "h2", study, subset, "(b)", section=section)

    for name, study, gas in (("ExtRatioHtwoHutch", "Hutchinson2026", "h2"), ("ExtRatioHtwoOrtiz", "Ortiz2021", "h2"),
                             ("ExtRatioHtwoRay", "Ray2022", "h2"), ("ExtRatioCOHutch", "Hutchinson2026", "co"),
                             ("ExtRatioCOOrtiz", "Ortiz2021", "co")):
        r = row(S, section="magnitude", study=study, gas=gas, stat_prefix="median ratio")
        m.append((name, g3(r.estimate), f"{study} {gas}: median predicted/measured rate at 10 C"))

    for name, gas in (("ExtQtenHtwo", "h2"), ("ExtQtenCO", "co")):
        r = row(S, section="temperature", gas=gas, subset="pooled (9 soils)", stat_prefix="Q10 fit below optimum (0C_to_Topt)")
        m += [(name, f"{r.estimate:.2f}", f"pooled Q10 {gas}, 4 C to optimum"),
              (name + "Low", f"{r.ci_low:.2f}", "95 % CI low"), (name + "High", f"{r.ci_high:.2f}", "95 % CI high")]
    per = S.loc[(S.section == "temperature") & (S.study == "Hutchinson2026") & ~S.subset.fillna("").str.startswith("pooled")]
    for name, gas in (("ExtOptHtwo", "h2"), ("ExtOptCO", "co")):
        t = per.loc[(per.gas == gas) & (per.statistic == "topt"), "estimate"].astype(float)
        m += [(name + "Low", f"{t.min():g}", f"lowest grid optimum, {gas} (C)"), (name + "High", f"{t.max():g}", f"highest grid optimum, {gas} (C)")]
    soils = per.loc[per.statistic == "topt", "subset"].nunique()
    m.append(("ExtTempSoils", str(int(soils)), "soils with temperature curves"))
    for name, gas in (("ExtRatioScenHtwo", "h2"), ("ExtRatioScenCO", "co")):
        rr = per.loc[(per.gas == gas) & (per.statistic == "ratio_rak"), "estimate"].astype(float)
        m.append((name, sig2(rr.median()), f"median measured rate(41.6 C)/rate(18.6 C), {gas} (2 significant digits)"))
    r = row(S, section="temperature", study="model", stat_prefix="model Q10 factor")
    m.append(("ExtModelRatioScen", f"{r.estimate:.2f}", "model Q10 = 2 factor over 18.6-41.6 C"))
    return [(n, r"\ensuremath{-}" + v[1:] if v.startswith("-") else v, comment) for n, v, comment in m]


def main() -> int:
    lines = ["% Generated by reproducibility/v09/external_test/paper_numbers.py from external_test_statistics.tsv; do not edit by hand."]
    lines += [f"\\newcommand{{\\{n}}}{{{v}}}" for n, v, _ in macros()]
    OUT.write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)} ({len(lines) - 1} macros)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
