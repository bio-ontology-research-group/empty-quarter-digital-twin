"""Write the two derived priors into the registries from the committed analyses (v0.9, real-weather design, part A).

1. Inactivation temperature T_h of H2 and CO uptake (data/external/twin_parameter_ranges.json, entries
   high_temp_h2_c and high_temp_co_c): triangular with low = th_q05, mode = th_median, high = th_q95 of
   data/external/thermal_prior/thermal_prior.json (th_prior, rounded to 0.1 C), status
   derived_from_companion_predictions.
2. Reference total cell density (data/external/energy_parameters.json, reference_cell_density_cells_g): loguniform
   over the 5 to 95 % range of the genome copies per gram of all samples (data/external/biomass/biomass_results.json,
   density.all.genomes_g), value the median (three significant digits), status derived_from_measurement.

The script is idempotent; tests/test_v09_derived_priors.py checks the registries against the JSON sources.
Usage: python reproducibility/v09/derived_priors.py
"""
from __future__ import annotations

import json
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
THERMAL = ROOT / "data/external/thermal_prior/thermal_prior.json"
BIOMASS = ROOT / "data/external/biomass/biomass_results.json"
PARAMS = ROOT / "data/external/twin_parameter_ranges.json"
ENERGY = ROOT / "data/external/energy_parameters.json"
STATUS_TH = "derived_from_companion_predictions"
GAS_NAME = {"h2": "H2", "co": "CO"}
# culture observation of the thermal companion study (the upper bound of the range sampled before); kept as context
CULTURE_CONTEXT = ("CultureAllPositiveSixty = 60 of CultureAssayed = 76 cultures formed colonies at 60 C "
                   "(CulturePositiveSixty = 50 of CulturePrimary = 61 primary genome-linked cultures; thermal companion "
                   "study, in preparation)")


def sig3(x: float) -> float:
    return float(f"{float(x):.3g}")


def th_values(gas: str) -> dict:
    t = json.loads(THERMAL.read_text())["th_prior"][gas]
    return {"low": round(t["th_q05"], 1), "value": round(t["th_median"], 1), "high": round(t["th_q95"], 1)}


def density_values() -> dict:
    doc = json.loads((BIOMASS.parent / "density_range.json").read_text())
    if doc["sample_dna_sha256"] != hashlib.sha256((BIOMASS.parent / "sample_dna.tsv").read_bytes()).hexdigest():
        raise ValueError("Density prior is stale; rebuild biomass inputs and density")
    d = doc["density"]
    return {"low": sig3(d["q05"]), "value": sig3(d["median"]), "high": sig3(d["q95"]), "n": int(d["n"])}


def update_parameters() -> None:
    doc = json.loads(PARAMS.read_text())
    prior = json.loads(THERMAL.read_text())
    for e in doc["parameters"]:
        gas = {"high_temp_h2_c": "h2", "high_temp_co_c": "co"}.get(e["id"])
        if gas is None:
            continue
        t = prior["th_prior"][gas]
        v = th_values(gas)
        if "previous_range" not in e and e["status"] != STATUS_TH:      # keep the range sampled before this change
            e["previous_range"] = {"dist": e["dist"], "low": e["low"], "value": e["value"], "high": e["high"],
                                   "status": e["status"]}
        e.update({"dist": "triangular", **v, "status": STATUS_TH})
        e.pop("culture_context", None)
        e["source"] = {
            "authors": "This work (reproducibility/v09/thermal_prior.py); Hutchinson et al.; Dlakić and Inskeep (2026) architecture",
            "year": 2026,
            "title": "Inactivation temperature of uptake transferred from polar soils by the difference in genome-predicted "
                     "optimal growth temperature of the carriers",
            "doi_or_url": "data/external/thermal_prior/thermal_prior.json (th_prior); polar fits reviews/v09/thermal_fit.json "
                          "(Hutchinson et al. 2026, ISME J 20 wrag020)",
            "page_or_table": f"th_prior.{gas}: th_q05 {t['th_q05']:.2f}, th_median {t['th_median']:.2f}, th_q95 {t['th_q95']:.2f} C; "
                             f"shift {t['shift_c']:.2f} C; nine polar soils, median T_h {t['polar_th_median']:.2f} C."}
        e["note"] = (f"Derived, not measured in a desert soil. T_h of {GAS_NAME[gas]} uptake = T_h of the nine polar soils "
                     "(Sharpe-Schoolfield fits to measured uptake) + difference between the genome-predicted optimal growth "
                     f"temperature of the Rub' al-Khali {GAS_NAME[gas]} carriers (mapped-read-weighted sample means) and of polar "
                     f"soil genomes ({t['shift_c']:.2f} C) + a normal error with the genus-held-out RMSE of the growth-temperature "
                     f"model ({prior['ogt_model']['rmse_c_genus_held_out']} C). Triangular over the 5 and 95 % quantiles with the "
                     "median as mode, rounded to 0.1 C. The transfer assumes that the inactivation temperature of uptake shifts "
                     "with the growth optimum of the carriers by the same number of degrees; no uptake measurement in a desert "
                     "soil tests this. Sampled independently for the two gases. reference_value null = no inactivation "
                     "(monotone Q10). The range sampled before (uniform 35 to 60 C, modeller assumption) is kept under "
                     "previous_range.")
    PARAMS.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")


def update_energy() -> None:
    """Replace the entry in place (the registry is hand-formatted; only this entry is rewritten)."""
    text = ENERGY.read_text()
    old = json.loads(text)["reference_cell_density_cells_g"]
    v = density_values()
    prev = old.get("previous") or {k: old[k] for k in ("dist", "low", "value", "high", "status")}
    e = {"dist": "loguniform", "low": v["low"], "value": v["value"], "high": v["high"],
         "status": "derived_from_measurement",
         "source": "data/external/biomass/biomass_results.json, density.all.genomes_g (reproducibility/v09/biomass/): "
                   f"genome copies per gram of soil from the DNA mass of the extracts of {v['n']} samples of the ecology "
                   "companion and the mean genome length of the mapped genomes; 5 % quantile, median and 95 % quantile, "
                   "three significant digits",
         "note": "total cell density of the soil (one genome copy counted as one cell), multiplied by the carrier share "
                 "of the sample to give the carrier density. Loguniform over the 5 to 95 % range of the measured samples. "
                 "Recovered genome copies include relic DNA and depend on extraction efficiency. The carbon ceiling of sample F14Dr1 "
                 "uses this sampled density, not the sample's own extract, which is near the detection range.",
         "previous": prev}
    start = text.index(' "reference_cell_density_cells_g":')
    end = text.index(' "particle_density_g_cm3":')
    body = ",\n   ".join(f"{json.dumps(k)}: {json.dumps(val, ensure_ascii=False)}" for k, val in e.items())
    text = text[:start] + ' "reference_cell_density_cells_g": {' + body + "},\n" + text[end:]
    json.loads(text)
    ENERGY.write_text(text)


def main() -> int:
    update_parameters()
    update_energy()
    print("T_h:", {g: th_values(g) for g in ("h2", "co")}, "density:", density_values())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
