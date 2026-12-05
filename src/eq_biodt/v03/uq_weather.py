"""Real-weather designs (v0.9): plain quasi-Monte-Carlo over parameters, constants, energy inputs and a window index.

Designs
  weather      event windows (weather.window('event', i)): every question level is a paired comparison in the same
               real 14-day window after a spin-up;
  weather_dry  dry windows, baseline only (the energy budget without rain);
  annual       site-years: annual budget of the baseline and its change under a fixed list of interventions.

A draw is one point of two scrambled Sobol' sequences (no Saltelli blocks):
  common stream (one per design, the same for every level): the window index, the air-dry water potential and the
      pressure (sampled as in the scenario design), the two energy inputs and every process parameter (v0.10: also the
      layer depth and the evaporation demand factor). All levels of a design therefore see the same windows and
      parameters in the same order (common random numbers). A parameter that a level sets to an absolute value (porosity
      0.30) is drawn but not used by that level; since v0.10 the porosity drawn is the baseline of the relative
      treatments (vehicle passes, biochar), which compute the treated porosity from it (release '0.9' ignores it).
  `release` ('0.9') rebuilds the v0.9 input space (no v0.10 inputs), so the v0.9 draws are reproduced; `rep` > 0 gives
  an independent replicate of the design (other scramble seeds of both streams) for the sign-stability check.
  constant stream (one per level): the literature constants of the level's chain.
Draw i is the i-th point of both sequences, so raising N keeps the first N draws.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import qmc

from . import energy as _en
from . import weather as _wx
from .external_models import MODELS
from .composition import load_constants
from .questions import QUESTIONS, LevelSpec, evaluate
from .scenario import scenario_inputs
from .uq import ENERGY_RAW_KEYS, ENERGY_SETTING, _icdf, energy_inputs, task_seed
from .uq_inputs import Input, inputs_for

WX_SCENARIO = ("psi_air_dry_mpa", "surface_pressure_hpa")
WINDOW_KIND = {"weather": "event", "weather_dry": "dry", "annual": "year"}
TIERS = ("culture", "basal")
ARM_KEYS = ("h2_umol_m2", "co_umol_m2", "power_w_m2", "power_h2_w_m2", "power_co_w_m2", "nstar_culture_cells_g",
            "nstar_basal_cells_g", "maintenance_culture_w_cell", "maintenance_basal_w_cell")

# annual design: name -> (question, series, level index, constant overrides by registry end or None)
ANNUAL_LEVELS = {
    "cloud_seeding_low": ("cloud-seeding", "seeding-intensity", 2, {"cloud_seeding_rain_increase_frac": "low"}),
    "cloud_seeding_central": ("cloud-seeding", "seeding-intensity", 2, {"cloud_seeding_rain_increase_frac": "value"}),
    "cloud_seeding_high": ("cloud-seeding", "seeding-intensity", 2, {"cloud_seeding_rain_increase_frac": "high"}),
    "irrigation_10d": ("drip-or-flood", "irrigation-interval", 2, None),
    "mulch_full": ("mulch-shade", "mulch-only", 2, None),
    "shade_full": ("mulch-shade", "shade-only", 2, None),
    "panel_full": ("solar-park", "panel-cover", 2, None),
    "air_plus_4": ("hotter", "warmer-climate", 3, None),
}


def common_inputs(release: str | None = None) -> list[Input]:
    """Inputs of the common stream, in a fixed order that does not depend on the level."""
    scen = [v for _, v in sorted(scenario_inputs(WX_SCENARIO).items())]
    return ([Input("window_u", "window", "uniform", 0.0, 0.5, 1.0, "weather_library")] + scen + energy_inputs()
            + inputs_for((), release=release))


def constant_inputs(spec: LevelSpec) -> list[Input]:
    cids = [c for mid in (*spec.upstream, *spec.downstream) for c in MODELS[mid].constants]
    return [i for i in inputs_for(cids) if i.kind == "constant"]


def annual_constant_inputs() -> list[Input]:
    """Union of the constants of the annual levels, without those a level overrides at a registry end."""
    cids, fixed = set(), set()
    for slug, sid, li, over in ANNUAL_LEVELS.values():
        spec = annual_spec(slug, sid, li)
        cids |= {c for mid in (*spec.upstream, *spec.downstream) for c in MODELS[mid].constants}
        fixed |= set(over or ())
    return [i for i in inputs_for(sorted(cids - fixed)) if i.kind == "constant"]


def annual_spec(slug: str, sid: str, li: int) -> LevelSpec:
    return next(s for s in QUESTIONS[slug].series if s.id == sid).levels[li]


def sobol_rows(d: int, seed: int, start: int, stop: int) -> np.ndarray:
    """Points start..stop-1 of the scrambled Sobol' sequence of dimension d (independent of how the range is chunked)."""
    if d == 0:
        return np.empty((stop - start, 0))
    s = qmc.Sobol(d=d, scramble=True, seed=seed)
    if start:
        s.fast_forward(start)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")          # chunk lengths need not be powers of two; the full design is
        return s.random(stop - start)


def common_seed(design: str, rep: int = 0) -> int:
    """Scramble seed of the common stream; rep 0 is the primary design, rep k > 0 an independent replicate."""
    return task_seed(f"v09|{design}|common" if not rep else f"v010|{design}|common|rep{int(rep)}")


def replicate_seed(seed: int, rep: int = 0) -> int:
    """Scramble seed of a constant stream in replicate `rep` (rep 0 returns `seed`)."""
    return seed if not rep else task_seed(f"v010|rep{int(rep)}|{int(seed)}")


def draws(design: str, start: int, stop: int, const_inputs: list[Input], const_seed: int, *,
          release: str | None = None, rep: int = 0) -> list[dict]:
    """Draws start..stop-1 of `design`: {'window_index', 'scenario', 'energy', 'params', 'constants'} per draw."""
    com = common_inputs(release)
    u = sobol_rows(len(com), common_seed(design, rep), start, stop)
    v = sobol_rows(len(const_inputs), replicate_seed(const_seed, rep), start, stop)
    x = {inp.name: _icdf(u[:, j], inp) for j, inp in enumerate(com)}
    c = {inp.name: _icdf(v[:, j], inp) for j, inp in enumerate(const_inputs)}
    n_win = _wx.count(WINDOW_KIND[design])
    out = []
    for i in range(stop - start):
        out.append({
            "draw": start + i,
            "window_index": min(int(float(x["window_u"][i]) * n_win), n_win - 1),
            "scenario": {inp.name: float(x[inp.name][i]) for inp in com if inp.kind == "scenario"},
            "energy": {ENERGY_SETTING[inp.name]: float(x[inp.name][i]) for inp in com if inp.kind == "energy"},
            "params": {inp.name: float(x[inp.name][i]) for inp in com if inp.kind == "parameter"},
            "constants": {k: float(a[i]) for k, a in c.items()}})
    return out


def arm_summary(sim: dict | None, ea_kj_mol: float) -> dict:
    """Uptake, power, supportable density and mean maintenance power per cell of one simulated arm."""
    if sim is None:
        return {k: None for k in ARM_KEYS}
    a = _en.arm_energy(sim, ea_kj_mol=ea_kj_mol)
    if a is None:
        return {k: None for k in ARM_KEYS}
    rows = sim["trajectory"]
    out = {"h2_umol_m2": 1e6 * sum(r["gas"]["h2_mol_m2_s"] * 86400 for r in rows),
           "co_umol_m2": 1e6 * sum(r["gas"]["co_mol_m2_s"] * 86400 for r in rows),
           "power_w_m2": a["power_w_m2"], "power_h2_w_m2": a["power_h2_w_m2"], "power_co_w_m2": a["power_co_w_m2"]}
    for t in TIERS:
        out[f"nstar_{t}_cells_g"] = a["nstar_cells_g"][t]
        out[f"maintenance_{t}_w_cell"] = a["mean_maintenance_w_cell"][t]
    return out


def evaluate_draw(spec: LevelSpec, draw: dict, win: dict, *, constants: dict | None = None,
                  keep_twin_result: bool = False, release: str | None = None) -> dict:
    """One paired evaluation of `spec` in the real window `win` at the inputs of `draw`.

    Returns the flat outputs of questions.evaluate plus 'refused' (reason or None), 'energy' (energy.energy_outputs of
    the intervened arm and its change against the baseline arm) and 'baseline' / 'intervened' (arm_summary)."""
    r = evaluate(spec, constants={**draw["constants"], **(constants or {})}, params=draw["params"],
                 scenario=draw["scenario"], closure="reads", keep_twin_result=True, energy=[draw["energy"]], window=win,
                 release=release)
    out = {k: v for k, v in r.items() if not k.startswith("__")}
    out["refused"] = r.get("__refused__")
    out["deduced"] = list(r.get("__deduced__", ()))
    en = (r.get("__energy__") or [{}])[0]
    out["energy"] = {k: en.get(k) for k in ENERGY_RAW_KEYS}
    res = (r.get("__twin__") or {}).get("result") if r.get("__twin__") else None
    ea = float(draw["energy"]["ea_kj_mol"])
    out["baseline"] = arm_summary(res["baseline"] if res is not None else None, ea)       # None when the arm abstains
    out["intervened"] = arm_summary(res["intervened"] if res is not None else None, ea)
    if keep_twin_result:
        out["__result__"] = res
    return out


def run_rows(design: str, spec: LevelSpec, level_seed: int, start: int, stop: int, *, release: str | None = None,
             rep: int = 0) -> list[dict]:
    """Draws start..stop-1 of a window design ('weather' or 'weather_dry') for one level."""
    cin = constant_inputs(spec)
    kind = WINDOW_KIND[design]
    out = []
    for d in draws(design, start, stop, cin, level_seed, release=release, rep=rep):
        win = _wx.window(kind, d["window_index"])
        o = evaluate_draw(spec, d, win, release=release)
        o["draw"], o["window_index"] = d["draw"], d["window_index"]
        out.append(o)
    return out


# ---------------------------------------------------------------- annual budget

def _pct(new, old):
    if new is None or old is None or old == 0:
        return None
    return 100.0 * (new - old) / old


def event_share(sim: dict, forcing: list[dict], gas: str = "h2", days: int = _wx.DAYS,
                threshold: float = _wx.EVENT_THRESHOLD_MM) -> float | None:
    """Share of the uptake of `gas` that falls on days 0..days-1 after a day with rain at or above the threshold."""
    key = f"{gas}_mol_m2_s"
    flux = [r["gas"][key] for r in sim["trajectory"]]
    total = sum(flux)
    if total <= 0:
        return None
    last = None
    inside = 0.0
    for d, f in enumerate(forcing):
        if f.get("water_mm", 0.0) >= threshold:
            last = d
        if last is not None and d - last < days:
            inside += flux[d]
    return inside / total


def annual_draw(draw: dict, win: dict, levels: dict | None = None, release: str | None = None) -> dict:
    """Annual budget of one draw in one site-year: baseline outputs and the change under each annual level."""
    reg = load_constants()
    out: dict = {"draw": draw["draw"], "window_index": draw["window_index"], "levels": {}}
    base_done = False
    ea = float(draw["energy"]["ea_kj_mol"])
    th = draw["params"].get("high_temp_h2_c")
    for name, (slug, sid, li, over) in (levels or ANNUAL_LEVELS).items():
        spec = annual_spec(slug, sid, li)
        consts = {k: float(reg[k][end]) for k, end in (over or {}).items()}
        need = {c for mid in (*spec.upstream, *spec.downstream) for c in MODELS[mid].constants}
        dr = {**draw, "constants": {k: v for k, v in draw["constants"].items() if k in need}}
        o = evaluate_draw(spec, dr, win, constants=consts, keep_twin_result=True, release=release)
        res = o.pop("__result__", None)
        b, a = o["baseline"], o["intervened"]
        if not base_done and (o["refused"] is None or name == list(levels or ANNUAL_LEVELS)[-1]):
            n_days = len(win["forcing"])
            out["baseline"] = dict(b)
            out["baseline"]["days"] = n_days
            if o["refused"] is None and res is not None:
                out["baseline"]["event_share_h2"] = event_share(res["baseline"], res["baseline"]["forcing"], "h2")
                out["baseline"]["event_share_co"] = event_share(res["baseline"], res["baseline"]["forcing"], "co")
            out["baseline"]["days_max_above_th_h2"] = (None if th is None else
                                                       sum(1 for f in win["forcing"] if max(f["temp_profile_c"]) > th))
            base_done = o["refused"] is None
        out["levels"][name] = {
            "refused": o["refused"], "h2_umol_m2": a["h2_umol_m2"], "co_umol_m2": a["co_umol_m2"],
            "power_w_m2": a["power_w_m2"], "nstar_culture_cells_g": a["nstar_culture_cells_g"],
            "nstar_basal_cells_g": a["nstar_basal_cells_g"],
            "h2_change_pct": _pct(a["h2_umol_m2"], b["h2_umol_m2"]), "co_change_pct": _pct(a["co_umol_m2"], b["co_umol_m2"]),
            "power_change_pct": _pct(a["power_w_m2"], b["power_w_m2"]),
            "nstar_change_pct": o["energy"].get("nstar_change_pct"),
            "nstar_density_change_pct": _pct(a["nstar_culture_cells_g"], b["nstar_culture_cells_g"]),
            "maintenance_change_pct": _pct(a["maintenance_culture_w_cell"], b["maintenance_culture_w_cell"])}
    out["baseline_refused"] = None if base_done else next(iter(out["levels"].values()))["refused"]
    return out


def run_annual_rows(start: int, stop: int, release: str | None = None) -> list[dict]:
    cin = annual_constant_inputs()
    seed = task_seed("v09|annual|constants")
    return [annual_draw(d, _wx.window("year", d["window_index"]), release=release)
            for d in draws("annual", start, stop, cin, seed, release=release)]
