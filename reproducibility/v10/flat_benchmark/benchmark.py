#!/usr/bin/env python3
"""Benchmark of the formal layer against a flat implementation of the same equations.

The flat implementation below computes the bucket of src/eq_biodt/v03/process.py from plain numbers: a dictionary of
parameters, a list of daily forcing dictionaries and a water inventory. It validates numeric ranges (finite values,
non-negative rain and concentrations, the temperature domain of the rate law) as a careful script would, and it carries
no typed observations, no typed ports, no list of admissible intervention targets and no deduced capacities: sums are
sums of numbers, a chain is a sequence of function calls on a shared dictionary, an intervention is an update of that
dictionary, and a capacity is a carrier share above zero.

Part 1 (equality): for the baseline arm of N draws of the site-weather design the flat implementation and
process.simulate are compared (largest relative difference of 14-day hydrogen uptake).
Part 2 (erroneous requests): each case is a request with one deliberate mistake, submitted to the formal layer and to
the flat implementation. Outcomes of the formal layer: `rejected` (an exception whose message names the violated
definition), `refused` (a result object that states the reason and carries no number), `qualified` (a result that
carries the deduced value or interval that the evidence licenses) or `computed`. Outcomes of the flat implementation:
`error` (an exception) or `computed` (a number, returned without a message).

Writes reviews/v10/flat_benchmark/benchmark.json. Usage: benchmark.py [--n 512]
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict, fields, replace
from math import exp, isfinite, sqrt, tanh
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

from eq_biodt.v03 import community as comm  # noqa: E402
from eq_biodt.v03 import external_models as xm  # noqa: E402
from eq_biodt.v03 import uq_weather as UW  # noqa: E402
from eq_biodt.v03 import weather as WX  # noqa: E402
from eq_biodt.v03.composition import (CompositionError, ExternalModel, Port, constant_values, load_constants,  # noqa: E402
                                      run_chain, twin_request)
from eq_biodt.v03.interventions import intervene  # noqa: E402
from eq_biodt.v03.process import Parameters, State, simulate  # noqa: E402
from eq_biodt.v03.semantics import Observation, additive_total  # noqa: E402

OUT = ROOT / "reviews/v10/flat_benchmark/benchmark.json"
M = xm.MODELS
CONST = constant_values(sorted(load_constants()))
P = Parameters(k_h2_s=.001, k_co_s=.001)
PAR = asdict(P)
DAYS = 14
FLAT_F = [{"water_mm": 0., "nacl_mol_l": 0., "evaporation_mm": 1., "temp_c": 25.} for _ in range(DAYS)]
WET = [{**f, "water_mm": 12. if d == 0 else 0.} for d, f in enumerate(FLAT_F)]
DRY3 = [{"water_mm": 3. if d == 0 else 0., "evaporation_mm": 1., "temp_c": 25.} for d in range(3)]   # a 3 mm event, then drying
DATA = twin_request([{"temp_c": 25., "evaporation_mm": 1.}])["data"]
R_GAS = 8.314462618


# ------------------------------------------------------------------ flat implementation

def flat_bucket(water_mm: float, forcing: list, par: dict, overrides: dict | None = None) -> dict:
    """One mixed layer, the equations of process.py, plain numbers. overrides: {day: water_mm} set at the start of a day."""
    phi, L, steps = par["porosity"], par["depth_m"], par["integration_steps_per_day"]
    cap = 1000. * L * phi
    fc = cap * par["field_capacity_fraction"]
    w_c, w_res = par["evaporable_water_stage2_mm"], par["air_dry_water_mm"]
    drain = 1 - (1 - par["drainage_fraction_day"]) ** (1 / steps)
    if not isfinite(water_mm) or water_mm < 0:
        raise ValueError("flat: invalid water")
    w, h2_total, co_total, overflow = float(water_mm), 0., 0., 0.
    for day, f in enumerate(forcing):
        if overrides and day in overrides:
            w = float(overrides[day])
        rain, evap = float(f.get("water_mm", 0.)), float(f["evaporation_mm"])
        temps = list(f.get("temp_profile_c") or [f["temp_c"]])
        c_h2, c_co = f.get("h2_mol_m3", par["h2_mol_m3"]), f.get("co_mol_m3", par["co_mol_m3"])
        if min(rain, evap, c_h2, c_co) < 0 or not all(isfinite(t) and 0. <= t <= 70. for t in temps) or steps % len(temps):
            raise ValueError("flat: invalid forcing")
        w += rain
        if w > cap:
            overflow += w - cap
            w = cap
        block = steps // len(temps)
        for i in range(steps):
            temp = temps[i // block]
            before = w
            if w > fc:
                w -= (w - fc) * drain
            demand, w_e = evap / steps, w - w_res
            if w_e > 0 and demand > 0:
                if w_c == 0:
                    loss = min(demand, w_e)
                elif w_e >= w_c:
                    s1 = w_e - w_c
                    loss = demand if demand <= s1 else s1 + w_c * (1 - exp(-(demand - s1) / w_c))
                else:
                    loss = w_e * (1 - exp(-demand / w_c))
                w = max(0., w - loss)
            theta = min(phi, (w + before) / 2 / (1000. * L))
            if theta <= 0:
                a = par["dry_activity_floor"]
            else:
                try:
                    psi = par["psi_entry_mpa"] * (theta / phi) ** (-par["retention_b"])
                except OverflowError:
                    psi = -1e300
                lo, hi = par["dry_threshold_mpa"], par["wet_activation_mpa"]
                ramp = 1. if psi >= hi else 0. if psi <= lo else ((np.log(-lo) - np.log(-psi)) / (np.log(-lo) - np.log(-hi))) ** par["activation_shape"]
                a0 = par["dry_activity_floor"]
                a = a0 + (1 - a0) * ramp
            thermal = par["q10"] ** ((temp - par["reference_temp_c"]) / 10)
            mq = (phi - theta) ** (10 / 3) / phi ** 2
            flux = {}
            for g, conc in (("h2", c_h2), ("co", c_co)):
                th = par[f"high_temp_{g}_c"]
                xx = 0. if th is None else 1000 * par[f"deactivation_{g}_kj_mol"] / R_GAS * (1 / (th + 273.15) - 1 / (temp + 273.15))
                inact = 1. if th is None else 0. if xx > 700 else 1 / (1 + exp(xx))
                k = par[f"k_{g}_s"] * par[f"gamma_{g}"] * a * thermal * inact
                d = par[f"d_{g}_m2_s"] * mq
                flux[g] = conc * sqrt(d * k) * tanh(L * sqrt(k / d)) if d > 0 and k > 0 else 0.
            oxygen = .5 * (flux["h2"] + flux["co"])
            frac = min(1., par["oxygen_supply_mol_m2_s"] / oxygen) if oxygen else 1.
            h2_total += flux["h2"] * frac / steps * 86400
            co_total += flux["co"] * frac / steps * 86400
    return {"h2_uptake_mol_m2": h2_total, "co_uptake_mol_m2": co_total, "water_mm": w, "overflow_mm": overflow}


def flat_theta_to_water(theta, par):
    return theta * 1000. * par["depth_m"]


def flat_psi_to_water(psi, par):
    return flat_theta_to_water(par["porosity"] * (psi / par["psi_entry_mpa"]) ** (-1 / par["retention_b"]), par)


def flat_update(forcing, day, changes):
    f = [dict(x) for x in forcing]
    f[day].update(changes)
    return f


# ------------------------------------------------------------------ outcomes

def formal(fn):
    try:
        r = fn()
    except CompositionError as e:
        return {"outcome": "rejected", "by": "composition contract", "message": str(e)[:240]}
    except ValueError as e:
        return {"outcome": "rejected", "by": "admissibility or semantics", "message": str(e)[:240]}
    if isinstance(r, dict) and r.get("refused"):
        ref = r["refused"]
        return {"outcome": "refused", "message": json.dumps({k: ref.get(k) for k in ("model", "port", "value", "interval", "reason") if k in ref})[:240]}
    if isinstance(r, dict) and r.get("qualified"):
        return {"outcome": "qualified", "message": str(r["qualified"])[:240], "value": r.get("value")}
    return {"outcome": "computed", "value": r if isinstance(r, (int, float)) or r is None else str(r)[:120]}


def flat(fn):
    try:
        r = fn()
    except Exception as e:  # noqa: BLE001  (the benchmark records every failure mode of the flat implementation)
        return {"outcome": "error", "message": f"{type(e).__name__}: {e}"[:240]}
    return {"outcome": "computed", "value": float(r)}


# ------------------------------------------------------------------ cases

def cases():
    ge_1l = Observation(1.2, "GE", "SCG", "reads", "gene_copy", "1l")
    ge_2a_missing = Observation(None, "GE", "SCG", "reads", "gene_copy", "2a")
    share = Observation(.2, "fraction", "mapped_reads", "coverm", "composition", "carriers")
    areal = Observation(1.5, "nmol H2 m-2 s-1", "collar", "buzzard2022", "areal_flux", "field")
    bottle = Observation(0.8, "nmol h-1 g-1", "soil_dry_g", "tribbia2026", "bottle_rate", "wet")
    base = flat_bucket(1.8, DRY3, PAR)["h2_uptake_mol_m2"]
    base5 = flat_bucket(5., DRY3, PAR)["h2_uptake_mol_m2"]
    wet_h2 = flat_bucket(1.8, WET, PAR)["h2_uptake_mol_m2"]      # the default request starts at 1.8 mm
    closed_sample, open_sample = "51PRr3", "10Dr2"

    def chain_value(r, key):
        if r.get("refused"):
            return r
        o = r["outputs"][key]
        if o.get("provenance") == "deduced":
            return {"qualified": "deduced value: " + o["derivation"], "value": o["value"]}
        return o["value"]

    bad_unit = ExternalModel("fixation_mmol", "consumer that expects millimoles", "downstream",
                             (Port("h2_uptake_mol_m2", xm.H2_UPTAKE.term, "mmol/m2"),), (Port("c_out", "rak:X", "-"),), {}, (),
                             lambda i, c: {"c_out": i["h2_uptake_mol_m2"] * 1e-3 * CONST["knallgas_co2_per_h2"]})
    kelvin = ExternalModel("temp_k", "temperature source in kelvin", "upstream", (), (Port("temp_c", "rak:SoilTemperature", "K"),), {}, (),
                           lambda i, c: {"temp_c": 300.})
    feedback = ExternalModel("feedback", "downstream output feeds an upstream input", "downstream", (xm.H2_UPTAKE,), (xm.EC_W,), {}, (),
                             lambda i, c: {"ec_w_dS_m": 1.})
    irrigation = [M["ec_to_nacl"], M["crop_water_demand_generic"], M["irrigation_schedule"]]
    C = []

    def add(group, mistake, formal_fn, flat_fn, correct=None):
        C.append({"group": group, "mistake": mistake, "formal": formal(formal_fn), "flat": flat(flat_fn), "correct_value": correct})

    # --- observations and their measures
    add("observation", "areal flux of a field collar added to a bottle rate per gram",
        lambda: additive_total([areal, bottle], disjoint=True).value, lambda: 1.5 + 0.8)
    add("observation", "the same marker observation counted twice in a total",
        lambda: additive_total([ge_1l, ge_1l], disjoint=True).value, lambda: 1.2 + 1.2, correct=1.2)
    add("observation", "gene copies per genome added to a carrier fraction of mapped reads",
        lambda: additive_total([ge_1l, share], disjoint=True).value, lambda: 1.2 + .2)
    add("observation", "total over markers of which one is unmeasured",
        lambda: (lambda v: {"qualified": "total reported as unmeasured", "value": None} if v is None else v)(additive_total([ge_1l, ge_2a_missing], disjoint=True).value),
        lambda: float(np.nansum([1.2, np.nan])))
    # --- interventions
    add("intervention", "hydrogen uptake set directly",
        lambda: intervene(State(1.8), DRY3, P, {"forcing": {"0": {"J_h2": .1}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(1.8, flat_update(DRY3, 0, {"J_h2": .1}), PAR)["h2_uptake_mol_m2"], correct=None)
    add("intervention", "carrier share of a community set directly",
        lambda: intervene(State(1.8), DRY3, P, {"forcing": {"0": {"carrier_share": .1}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(1.8, DRY3, {**PAR, "gamma_h2": .1 / .5})["h2_uptake_mol_m2"])
    add("intervention", "class membership of a genome set directly",
        lambda: intervene(State(1.8), DRY3, P, {"forcing": {"0": {"membership": 1.}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(1.8, flat_update(DRY3, 0, {"membership": 1.}), PAR)["h2_uptake_mol_m2"])
    add("intervention", "water content set as a forcing while the water inventory defines it",
        lambda: intervene(State(1.8), DRY3, P, {"forcing": {"0": {"theta": .1}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(1.8, flat_update(DRY3, 0, {"theta": .1}), PAR)["h2_uptake_mol_m2"],
        correct=flat_bucket(1.8, DRY3, PAR, {0: flat_theta_to_water(.1, PAR)})["h2_uptake_mol_m2"])
    add("intervention", "water potential set without stating whether it is matric or total",
        lambda: intervene(State(5.), DRY3, P, {"state": {"0": {"psi_mpa": -5.}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(5., DRY3, PAR, {0: flat_psi_to_water(-5., PAR)})["h2_uptake_mol_m2"])
    add("intervention", "water potential and a conflicting water inventory set together",
        lambda: intervene(State(5.), DRY3, P, {"state": {"0": {"psi_mpa": -5., "version": "matric", "water_mm": 3.}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(5., DRY3, PAR, {0: 3.})["h2_uptake_mol_m2"])
    add("intervention", "water content above the porosity",
        lambda: intervene(State(5.), DRY3, P, {"state": {"0": {"theta": .5}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(5., DRY3, PAR, {0: flat_theta_to_water(.5, PAR)})["h2_uptake_mol_m2"])
    add("intervention", "water inventory far above the pore space",
        lambda: intervene(State(5.), DRY3, P, {"state": {"0": {"water_mm": 1e6}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: flat_bucket(5., DRY3, PAR, {0: 1e6})["h2_uptake_mol_m2"])
    add("intervention", "temperature set as a soil state",
        lambda: intervene(State(5.), DRY3, P, {"state": {"0": {"temp_c": 20.}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
        lambda: base5,
        correct=flat_bucket(5., flat_update(DRY3, 0, {"temp_c": 20.}), PAR)["h2_uptake_mol_m2"])
    # --- composition with other models
    add("composition", "hydrogen uptake in moles passed to a consumer that expects millimoles",
        lambda: chain_value(run_chain({}, [], twin_request(WET), [bad_unit]), "fixation_mmol:c_out"),
        lambda: wet_h2 * 1e-3 * CONST["knallgas_co2_per_h2"], correct=wet_h2 * CONST["knallgas_co2_per_h2"])
    add("composition", "temperature source in kelvin connected to an input in degrees Celsius",
        lambda: chain_value(run_chain({}, [kelvin], twin_request(FLAT_F), []), "twin:h2_uptake_mol_m2"),
        lambda: flat_bucket(1.8, [{**f, "temp_c": 300.} for f in FLAT_F], PAR)["h2_uptake_mol_m2"])
    add("composition", "output of the model fed back into its own input (cycle)",
        lambda: chain_value(run_chain({}, irrigation, twin_request(FLAT_F), [feedback]), "twin:h2_uptake_mol_m2"),
        lambda: flat_bucket(1.8, FLAT_F, PAR)["h2_uptake_mol_m2"])
    add("composition", "two models that both produce the same quantity",
        lambda: chain_value(run_chain({"ec_w_dS_m": 1.}, [M["ec_to_nacl"]], twin_request(FLAT_F),
                                      [M["fao29_leaching"], replace(M["fao29_leaching"], id="fao29_again")]), "fao29_leaching:ece_dS_m"),
        lambda: M["fao29_leaching"].fn({"ec_w_dS_m": 1.}, CONST)["ece_dS_m"])
    add("composition", "input of a model that no step produces",
        lambda: chain_value(run_chain({}, [M["ec_to_nacl"]], twin_request(FLAT_F), []), "twin:h2_uptake_mol_m2"),
        lambda: M["ec_to_nacl"].fn({}, CONST)["irrigation_nacl_mol_l"])
    add("composition", "irrigation-water conductivity outside the range of the conversion",
        lambda: chain_value(run_chain({"ec_w_dS_m": 20., "irrigation_interval_days": 3}, irrigation, twin_request(FLAT_F),
                                      [M["fao29_leaching"]]), "fao29_leaching:ece_dS_m"),
        lambda: M["fao29_leaching"].fn({"ec_w_dS_m": 20.}, CONST)["ece_dS_m"])
    # --- capacities
    add("capacity", "carbon fixation requested for a soil without a stated community",
        lambda: chain_value(run_chain({}, [], twin_request(WET), [M["knallgas_carbon_fixation"]]),
                            "knallgas_carbon_fixation:co2_fixed_upper_bound_mol_m2"),
        lambda: M["knallgas_carbon_fixation"].fn({"h2_uptake_mol_m2": wet_h2}, CONST)["co2_fixed_upper_bound_mol_m2"])
    add("capacity", "carbon fixation requested for a community without a mapped genome that holds the complete pathway",
        lambda: chain_value(run_chain({}, [], twin_request(WET, community={"sample": closed_sample}, coupling="gate", closure="mag_only"),
                                      [M["knallgas_carbon_fixation"]]), "knallgas_carbon_fixation:co2_fixed_upper_bound_mol_m2"),
        lambda: M["knallgas_carbon_fixation"].fn({"h2_uptake_mol_m2": wet_h2}, CONST)["co2_fixed_upper_bound_mol_m2"], correct=0.)
    add("capacity", "inoculation with a genome that is absent from the catalogue",
        lambda: comm.inoculate(closed_sample, "no_such_mag", .01)["shares"]["COCarrierMAG"],
        lambda: comm.carrier_shares(closed_sample)["shares"]["COCarrierMAG"] + .01)
    add("capacity", "inoculum share above one",
        lambda: comm.inoculate(closed_sample, "11Dr3__single_SemiBin_57", 1.5)["shares"]["COCarrierMAG"],
        lambda: comm.carrier_shares(closed_sample)["shares"]["COCarrierMAG"] + 1.5)
    # --- numeric domains (validated by both implementations)
    add("numeric domain", "soil temperature of 80 degrees Celsius, above the domain of the rate law",
        lambda: (lambda r: r if r.get("refused") else r["outputs"]["twin:h2_uptake_mol_m2"]["value"])(
            run_chain({}, [], twin_request([{**f, "temp_c": 80.} for f in FLAT_F]), [])),
        lambda: flat_bucket(1.8, [{**f, "temp_c": 80.} for f in FLAT_F], PAR)["h2_uptake_mol_m2"])
    add("numeric domain", "negative hydrogen concentration",
        lambda: simulate(State(1.8), [{**WET[0], "h2_mol_m3": -1.}], P)["summary"]["h2_uptake_mol_m2"],
        lambda: flat_bucket(1.8, [{**WET[0], "h2_mol_m3": -1.}], PAR)["h2_uptake_mol_m2"])
    add("numeric domain", "negative rain",
        lambda: simulate(State(1.8), [{**WET[0], "water_mm": -3.}], P)["summary"]["h2_uptake_mol_m2"],
        lambda: flat_bucket(1.8, [{**WET[0], "water_mm": -3.}], PAR)["h2_uptake_mol_m2"])
    # valid counterparts: the formal layer computes when the request is well formed
    valid = [
        ("sum of two distinct marker observations", lambda: additive_total([ge_1l, Observation(1.2, "GE", "SCG", "reads", "gene_copy", "1h")], disjoint=True).value, lambda: 2.4),
        ("rain of day 0 doubled", lambda: intervene(State(1.8), DRY3, P, {"forcing": {"0": {"water_mm": 6.}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
         lambda: flat_bucket(1.8, flat_update(DRY3, 0, {"water_mm": 6.}), PAR)["h2_uptake_mol_m2"]),
        ("water content set on day 1", lambda: intervene(State(5.), DRY3, P, {"state": {"1": {"theta": .1}}}, DATA)["gas_uptake"]["h2_mol_m2"]["intervened"],
         lambda: flat_bucket(5., DRY3, PAR, {1: flat_theta_to_water(.1, PAR)})["h2_uptake_mol_m2"]),
        ("carbon fixation bound for a community with a candidate genome",
         lambda: run_chain({}, [], twin_request(WET, community={"sample": open_sample}, coupling="gate"), [M["knallgas_carbon_fixation"]])
         ["outputs"]["knallgas_carbon_fixation:co2_fixed_upper_bound_mol_m2"]["value"],
         lambda: M["knallgas_carbon_fixation"].fn({"h2_uptake_mol_m2": wet_h2}, CONST)["co2_fixed_upper_bound_mol_m2"]),
        ("root-zone salinity from irrigation water of 3 dS/m",
         lambda: run_chain({"ec_w_dS_m": 3.}, [], twin_request(FLAT_F), [M["fao29_leaching"]])["outputs"]["fao29_leaching:ece_dS_m"]["value"],
         lambda: M["fao29_leaching"].fn({"ec_w_dS_m": 3.}, CONST)["ece_dS_m"]),
    ]
    V = []
    for name, a, b in valid:
        x, y = formal(a), flat(b)
        rel = abs(x["value"] - y["value"]) / max(abs(y["value"]), 1e-300) if x["outcome"] == y["outcome"] == "computed" else None
        V.append({"request": name, "formal": x, "flat": y, "relative_difference": rel})
    return C, V


def equality(n):
    names = {f.name for f in fields(Parameters)}
    worst, count = 0., 0
    for d in UW.draws("weather", 0, n, [], 0):
        p = Parameters(**{k: v for k, v in d["params"].items() if k in names})
        win = WX.window("event", d["window_index"])
        forcing = [dict(f) for f in win["forcing"]]
        sim = simulate(State(p.air_dry_water_mm), forcing, p)
        got = flat_bucket(p.air_dry_water_mm, forcing, asdict(p))
        for g in ("h2", "co"):
            a = sum(r["gas"][f"{g}_mol_m2_s"] * 86400 for r in sim["trajectory"])
            b = got[f"{g}_uptake_mol_m2"]
            worst = max(worst, abs(a - b) / max(abs(a), 1e-300))
        count += 1
    return {"runs": count, "max_relative_difference": worst}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=512)
    a = ap.parse_args()
    C, V = cases()
    semantic = [c for c in C if c["group"] != "numeric domain"]
    numeric = [c for c in C if c["group"] == "numeric domain"]
    stopped = lambda c: c["formal"]["outcome"] in ("rejected", "refused", "qualified")
    wrong = [c for c in semantic if c["flat"]["outcome"] == "computed" and c["correct_value"] is not None
             and abs(c["flat"]["value"] - c["correct_value"]) > 1e-12 * max(1., abs(c["correct_value"]))]
    res = {
        "equality": equality(a.n),
        "valid_requests": V,
        "valid_agree": int(sum(v["relative_difference"] is not None and v["relative_difference"] < 1e-9 for v in V)),
        "cases": C,
        "summary": {
            "erroneous_requests": len(C),
            "semantic": len(semantic), "numeric": len(numeric),
            "formal_stopped": int(sum(stopped(c) for c in C)),
            "formal_rejected": int(sum(c["formal"]["outcome"] == "rejected" for c in C)),
            "formal_refused": int(sum(c["formal"]["outcome"] == "refused" for c in C)),
            "formal_qualified": int(sum(c["formal"]["outcome"] == "qualified" for c in C)),
            "formal_computed": int(sum(c["formal"]["outcome"] == "computed" for c in C)),
            "semantic_formal_stopped": int(sum(stopped(c) for c in semantic)),
            "semantic_flat_computed": int(sum(c["flat"]["outcome"] == "computed" for c in semantic)),
            "semantic_flat_error": int(sum(c["flat"]["outcome"] == "error" for c in semantic)),
            "numeric_formal_stopped": int(sum(stopped(c) for c in numeric)),
            "numeric_flat_error": int(sum(c["flat"]["outcome"] == "error" for c in numeric)),
            "flat_computed_with_known_correct_value": int(sum(c["flat"]["outcome"] == "computed" and c["correct_value"] is not None for c in semantic)),
            "flat_computed_differs_from_correct": len(wrong),
            "by_group": {g: {"requests": int(sum(c["group"] == g for c in C)),
                             "formal_stopped": int(sum(stopped(c) for c in C if c["group"] == g)),
                             "flat_computed": int(sum(c["flat"]["outcome"] == "computed" for c in C if c["group"] == g))}
                         for g in ("observation", "intervention", "composition", "capacity", "numeric domain")},
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(json.dumps(res["summary"], indent=1), json.dumps(res["equality"]), res["valid_agree"], len(V))
    for c in C:
        print(c["group"], "|", c["mistake"], "|", c["formal"]["outcome"], "|", c["flat"]["outcome"], c["flat"].get("value"), c["correct_value"],
              "|", c["formal"].get("message", "")[:110])
    for v in V:
        print("valid |", v["request"], v["formal"], v["flat"], v["relative_difference"])


if __name__ == "__main__":
    main()
