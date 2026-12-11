"""Measured Rub' al-Khali soil electrical conductivity (EC_1:5) salinity initialization (v0.11).

Pure Python standard library plus ``eq_biodt.v03.process`` so the exact same module runs in both
CPython and browser Pyodide.

Conversion from measured 1:5 soil-to-water electrical conductivity (EC_1:5, uS/cm at 25 C) to
extractable NaCl-equivalent salt inventory N_0 (mol m-2) follows Richards (1954), USDA Handbook 60
(Figs. 2 & 4):
    c_ext (mol L-1) = k_ec * (EC_1:5 / 1000)       with k_ec = 0.010 mol L-1 (dS m-1)-1
    mol_salt / kg_dry_soil = 5.0 * c_ext            (1:5 w/v soil:water extract)
    N_0 (mol m-2) = mol_salt_per_kg * (1 - porosity) * rho_s * depth_m

The resulting linear conversion is physically valid strictly inside the ideal-dilute osmotic
domain (<= 0.1 mol L-1); above NaCl halite solubility (6.15 mol L-1 at 25 C), 1:5 extracts
dissolve solid-phase evaporites (halite/gypsum) and the physical model explicitly abstains.
"""
from __future__ import annotations

import csv
import json
from functools import lru_cache
from math import isfinite
from pathlib import Path

from .process import Parameters, State

K_EC_MOL_L_PER_DS_M = 0.010   # Richards (1954) USDA Handbook 60 Figs. 2 & 4
EXTRACT_L_PER_KG = 5.0        # 1:5 w/v soil:water extract (ISO 11265 ratio)
RHO_PARTICLE_KG_M3 = 2650.0   # quartz sand particle density (kg m-3)
HALITE_SAT_M = 6.15           # NaCl halite solubility in pure water at 25 C (mol L-1)
DILUTE_LIMIT_M = 0.10         # eq_biodt ideal-dilute osmotic validity limit (mol L-1)
NON_SALINE_UPPER_US_CM = 500.0
HYPERSALINE_LOWER_US_CM = 5000.0

PACKAGE = Path(__file__).parent
_BUNDLED_DIR = PACKAGE / "salinity_data"
_REPO_DIR = PACKAGE.parents[2] / "data" / "external" / "salinity"
DEFAULT_SALINITY_DIR = _BUNDLED_DIR if _BUNDLED_DIR.exists() else _REPO_DIR
DEFAULT_PRIMARY_TSV = DEFAULT_SALINITY_DIR / "ec_by_site_primary.tsv"


def ec_to_salt_mol_m2(
    ec_uS_cm: float,
    *,
    porosity: float = 0.40,
    depth_m: float = 0.05,
    rho_s_kg_m3: float = RHO_PARTICLE_KG_M3,
    k_ec: float = K_EC_MOL_L_PER_DS_M,
) -> float:
    """Convert measured EC_1:5 (uS/cm at 25 C) to layer NaCl-equivalent salt inventory (mol m-2)."""
    ec = float(ec_uS_cm)
    if not isfinite(ec) or ec < 0:
        raise ValueError(f"EC_1:5 must be finite and non-negative, got {ec_uS_cm!r}")
    if not (0.0 < porosity < 1.0) or depth_m <= 0.0:
        raise ValueError("porosity must be in (0, 1) and depth_m must be positive")
    ec_dS_m = ec / 1000.0
    mol_per_kg = EXTRACT_L_PER_KG * k_ec * ec_dS_m
    layer_mass_kg_m2 = (1.0 - porosity) * rho_s_kg_m3 * depth_m
    return mol_per_kg * layer_mass_kg_m2


def apparent_saturation_molarity(
    ec_uS_cm: float,
    *,
    porosity: float = 0.40,
    depth_m: float = 0.05,
    rho_s_kg_m3: float = RHO_PARTICLE_KG_M3,
    k_ec: float = K_EC_MOL_L_PER_DS_M,
) -> float:
    """Apparent dilute-equivalent pore molarity at full pore saturation W_max = 1000 * L * phi."""
    n0 = ec_to_salt_mol_m2(ec_uS_cm, porosity=porosity, depth_m=depth_m,
                           rho_s_kg_m3=rho_s_kg_m3, k_ec=k_ec)
    w_max_mm = 1000.0 * depth_m * porosity
    return n0 / w_max_mm


def classify_ec(ec_uS_cm: float) -> str:
    """Classify EC_1:5 (uS/cm) into non_saline (<500), moderate (500-5000), or hypersaline (>=5000)."""
    ec = float(ec_uS_cm)
    if ec < NON_SALINE_UPPER_US_CM:
        return "non_saline"
    if ec < HYPERSALINE_LOWER_US_CM:
        return "moderate"
    return "hypersaline"


def compartment_to_layer(compartment: str | None) -> str:
    """Map survey compartment or depth label to measured EC_1:5 layer column.

    Surface soil -> 'surface_0_5cm' (0-5 cm). Shallow subsurface ('Deep') and root-adjacent soil
    ('PlantRoot'/'RootAdjacent', sampled at the same 5-10 cm nominal depth) -> 'deep' (5-10 cm).
    """
    c = (compartment or "Surface").strip().lower()
    if c in ("surface", "surface_0_5cm", "0-5", "0-5 cm", "s"):
        return "surface_0_5cm"
    if c in ("deep", "subsurface", "shallow subsurface", "plantroot", "rootadjacent", "root-adjacent", "5-10", "5-10 cm", "d"):
        return "deep"
    raise ValueError(f"Unknown compartment/layer {compartment!r}; expected Surface, Deep, or PlantRoot")


@lru_cache(maxsize=8)
def load_site_salinity(path: Path | None = None) -> dict[int, dict]:
    """Load per-site measured EC_1:5 table keyed by integer site id."""
    p = Path(path) if path is not None else DEFAULT_PRIMARY_TSV
    if not p.exists():
        return {}
    out: dict[int, dict] = {}
    with p.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            site = int(row["site"])
            surf = float(row["surface_0_5cm"]) if row.get("surface_0_5cm") not in (None, "") else None
            deep = float(row["deep"]) if row.get("deep") not in (None, "") else None
            ec_geo = float(row["ec_uS_cm"]) if row.get("ec_uS_cm") not in (None, "") else None
            out[site] = {
                "site": site,
                "field": row.get("field", ""),
                "landform": row.get("landform", ""),
                "x_km": float(row["x_km"]) if row.get("x_km") not in (None, "") else None,
                "ec_uS_cm": ec_geo,
                "surface_0_5cm": surf,
                "deep": deep,
            }
    return out


def site_layer_salinity(
    site: int | str,
    compartment: str = "Surface",
    *,
    params: Parameters | None = None,
    path: Path | None = None,
) -> dict | None:
    """Resolve measured EC_1:5 and derived salt inventory N_0 for one (site, compartment)."""
    try:
        site_id = int(str(site).strip())
    except ValueError:
        return None
    table = load_site_salinity(path)
    rec = table.get(site_id)
    if rec is None:
        return None
    layer = compartment_to_layer(compartment)
    ec_val = rec.get(layer)
    if ec_val is None:
        ec_val = rec.get("ec_uS_cm")
    if ec_val is None:
        return None
    porosity = params.porosity if params is not None else 0.40
    depth_m = params.depth_m if params is not None else 0.05
    osmotic_limit = params.osmotic_domain_mol_l if params is not None else DILUTE_LIMIT_M
    n0 = ec_to_salt_mol_m2(ec_val, porosity=porosity, depth_m=depth_m)
    c_sat = apparent_saturation_molarity(ec_val, porosity=porosity, depth_m=depth_m)
    return {
        "site": site_id,
        "field": rec["field"],
        "landform": rec["landform"],
        "compartment": compartment,
        "layer": layer,
        "depth_cm": "0-5" if layer == "surface_0_5cm" else "5-10",
        "ec_uS_cm": ec_val,
        "ec_dS_m": ec_val / 1000.0,
        "regime": classify_ec(ec_val),
        "salt_mol_m2": n0,
        "c_sat_M": c_sat,
        "dilute_at_sat": bool(c_sat <= osmotic_limit),
        "exceeds_halite_sat": bool(c_sat > HALITE_SAT_M),
        "depth_m_used": depth_m,
        "porosity_used": porosity,
    }


def initial_state_for_site(
    site: int | str,
    compartment: str = "Surface",
    *,
    water_mm: float = 1.8,
    params: Parameters | None = None,
    path: Path | None = None,
) -> tuple[State, dict | None]:
    """Return (State(water_mm, salt_mol_m2), salinity_info) initialized from site EC_1:5.

    If the site has no EC_1:5 measurement (e.g. unmeasured core site 17 or auxiliary sites 62/64),
    returns State(water_mm, 0.0) and None.
    """
    info = site_layer_salinity(site, compartment, params=params, path=path)
    if info is None:
        return State(water_mm=water_mm, salt_mol_m2=0.0), None
    return State(water_mm=water_mm, salt_mol_m2=info["salt_mol_m2"]), info


def describe_all(params: Parameters | None = None, path: Path | None = None) -> dict:
    """Return structured 59-site salinity summary suitable for API and web bundle export."""
    p = params
    table = load_site_salinity(path)
    prov_path = (Path(path).parent if path is not None else DEFAULT_SALINITY_DIR) / "provenance.json"
    prov = json.loads(prov_path.read_text(encoding="utf-8")) if prov_path.exists() else {}
    sites_out = []
    counts = {"non_saline": 0, "moderate": 0, "hypersaline": 0}
    exceeds_halite = 0
    for site_id in sorted(table):
        rec = table[site_id]
        entry = {
            "site": site_id,
            "field": rec["field"],
            "landform": rec["landform"],
            "ec_uS_cm": round(rec["ec_uS_cm"], 2) if rec["ec_uS_cm"] is not None else None,
            "layers": {},
        }
        for comp, key in (("Surface", "surface_0_5cm"), ("Deep", "deep")):
            info = site_layer_salinity(site_id, comp, params=p, path=path)
            if info is not None:
                counts[info["regime"]] += 1
                if info["exceeds_halite_sat"]:
                    exceeds_halite += 1
                entry["layers"][key] = {
                    "depth_cm": info["depth_cm"],
                    "ec_uS_cm": round(info["ec_uS_cm"], 2),
                    "ec_dS_m": round(info["ec_dS_m"], 4),
                    "regime": info["regime"],
                    "c_sat_M": round(info["c_sat_M"], 5),
                    "dilute_at_sat": info["dilute_at_sat"],
                    "exceeds_halite_sat": info["exceeds_halite_sat"],
                }
        sites_out.append(entry)
    return {
        "n_sites": len(sites_out),
        "n_site_layers": sum(counts.values()),
        "core_sites_total": prov.get("core_sites_total", 60),
        "core_sites_missing": prov.get("core_sites_missing", []),
        "regime_counts": counts,
        "exceeds_halite_sat_layers": exceeds_halite,
        "dilute_limit_M": DILUTE_LIMIT_M,
        "halite_sat_M": HALITE_SAT_M,
        "conversion": {
            "method": "USDA Handbook 60 (Richards 1954) 1:5 w/v linear NaCl equivalence",
            "k_ec_mol_l_per_ds_m": K_EC_MOL_L_PER_DS_M,
            "extract_l_per_kg": EXTRACT_L_PER_KG,
            "rho_particle_kg_m3": RHO_PARTICLE_KG_M3,
        },
        "protocol": prov.get("extraction_protocol"),
        "instrument": prov.get("instrument"),
        "source_workbook": prov.get("source_workbook"),
        "source_workbook_sha256": prov.get("source_workbook_sha256"),
        "sites": sites_out,
    }
