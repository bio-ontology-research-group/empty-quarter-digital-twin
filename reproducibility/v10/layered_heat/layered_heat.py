# Extension copy of eq_biodt/v03/layered.py; original package remains read-only.
# Changes: evolving heat state, per-layer exact gas loss, energetic depth ledger.
"""Layered soil column with a wetting front (structural alternative to the one-layer bucket of process.py).

The column is a stack of layers, each with its own water inventory. It uses the mechanisms and parameters of
process.py and adds no fitted quantity:

  water     rain enters the top layer; water above the pore capacity of a layer passes at once to the layer below
            (saturation front); water above field capacity then drains to the next layer (redistribution) with the
            drainage flux of the bucket. The bucket of depth L loses the fraction d of its water above field capacity
            per day, a flux q = lambda L (theta - theta_fc) with lambda = -ln(1 - d) per day; the same flux leaves a
            layer of thickness dz, whose excess water therefore decays at the rate lambda L / dz. Water that leaves
            the lowest layer is outflow.
  drying    the evaporative demand of a substep is taken from the top layer first by the two-stage rule of the bucket
            and the unmet remainder from the next layer, down to the evaporation depth (a drying front). The
            evaporation depth is Parameters.depth_m, the depth over which the bucket evaporates.
  gases     steady diffusion and first-order reaction in a stack of layers with their own diffusivity
            (Millington-Quirk at the layer's water content) and rate coefficient (activation at the layer's water
            potential), atmospheric concentration at the surface and zero flux at the base. The surface flux is the
            atmospheric concentration times the admittance of the stack, obtained layer by layer from the base:
                Y_in = y (Y_below + y tanh(m dz)) / (y + Y_below tanh(m dz)),  y = sqrt(D k),  m = sqrt(k / D).
            One layer returns the bucket's flux C sqrt(D k) tanh(L sqrt(k / D)).
  heat      implicit finite-volume conduction with evolving water-dependent coefficients.

A column of one layer whose thickness is Parameters.depth_m reproduces process.simulate (tests/test_layered.py).
Salt is not carried: the layered column is defined for forcing without salt.
"""
from __future__ import annotations

from math import exp, isfinite, sqrt, tanh

from eq_biodt.v03.process import Parameters, activation, inactivation, temperature_domain, water_potential
from eq_biodt.v03 import energy as E_MOD

import numpy as np
from heat_physics import step as heat_step, local_uptake

COLUMN_M = 1.0          # depth of the column
FINE_M = 0.01           # layer thickness down to FINE_TO_M
FINE_TO_M = 0.30
COARSE_M = 0.05         # layer thickness below FINE_TO_M


def grid(column_m: float = COLUMN_M, fine_m: float = FINE_M, fine_to_m: float = FINE_TO_M,
         coarse_m: float = COARSE_M) -> list[float]:
    """Layer thicknesses (m) from the surface down: fine layers to fine_to_m, coarse layers below."""
    if min(column_m, fine_m, coarse_m) <= 0 or fine_to_m < 0:
        raise ValueError("Invalid grid")
    dz, z = [], 0.0
    while z < column_m - 1e-12:
        step = fine_m if z < fine_to_m - 1e-12 else coarse_m
        step = min(step, column_m - z)
        dz.append(step)
        z += step
    return dz


def stack_flux(concentration: float, diffusivity: list[float], k: list[float], dz: list[float]) -> float:
    """Surface flux (mol m-2 s-1) into a stack of layers, listed from the surface down, with zero flux at the base."""
    y_in = 0.0
    for d, kk, h in zip(reversed(diffusivity), reversed(k), reversed(dz)):
        if d <= 0.0:                      # saturated layer: no gas passes
            y_in = 0.0
        elif kk <= 0.0:                   # inert layer: a resistance in series with what lies below
            y_in = 0.0 if y_in == 0.0 else 1.0 / (h / d + 1.0 / y_in)
        else:
            y = sqrt(d * kk)
            t = tanh(h * sqrt(kk / d))
            y_in = y * (y_in + y * t) / (y + y_in * t)
    return concentration * y_in


def _evaporate(water: float, demand: float, w_c: float, w_res: float) -> float:
    """Two-stage evaporation of process.evaporation_loss for one layer with its own W_c and W_res."""
    w_e = water - w_res
    if w_e <= 0.0 or demand <= 0.0:
        return 0.0
    if w_c == 0.0:
        return min(demand, w_e)
    if w_e >= w_c:
        stage1 = w_e - w_c
        if demand <= stage1:
            return demand
        return stage1 + w_c * (1.0 - exp(-(demand - stage1) / w_c))
    return w_e * (1.0 - exp(-demand / w_c))


def _settle(w: list[float], cap: list[float]) -> float:
    """Pass water above the pore capacity of each layer to the layer below; returns what leaves the base."""
    out = 0.0
    for i in range(len(w)):
        excess = w[i] - cap[i]
        if excess > 0.0:
            w[i] = cap[i]
            if i + 1 < len(w):
                w[i + 1] += excess
            else:
                out += excess
    return out


def simulate(theta0: float | list[float], forcing: list[dict], p: Parameters, dz: list[float] | None = None,
             evaporation_depth_m: float | None = None, depth_heat=True, initial_heat=None, conductivity_scale=1.,
             k_scale_per_layer: list[float] | None = None) -> dict:
    """Layered column under daily forcing (water_mm, evaporation_mm, temp_c, temp_profile_c, h2_mol_m3, co_mol_m3).

    theta0 is the initial volumetric water content of every layer, or one value per layer. Returns the daily
    trajectory (uptake of both gases, water per layer at the end of the day, wetted depth) and the final water."""
    dz = list(dz) if dz is not None else grid()
    n = len(dz)
    z_evap = p.depth_m if evaporation_depth_m is None else evaporation_depth_m
    if not isfinite(z_evap) or z_evap <= 0 or z_evap > sum(dz) + 1e-12:
        raise ValueError("Evaporation depth must lie within the soil column")
    th0 = [float(theta0)] * n if isinstance(theta0, (int, float)) else [float(v) for v in theta0]
    if len(th0) != n or any(not isfinite(v) or v < 0 for v in th0):
        raise ValueError("Invalid initial water content")
    # Put an exact cell boundary at the evaporation depth. Both new cells inherit
    # the original volumetric content, preserving the initial water inventory.
    top = 0.0
    for j, h in enumerate(dz):
        overlap = z_evap - top
        if 1e-12 < overlap < h - 1e-12:
            dz[j:j + 1] = [overlap, h - overlap]
            th0[j:j + 1] = [th0[j], th0[j]]
            break
        top += h
    n = len(dz)
    k_scales = [1.0] * n if k_scale_per_layer is None else [float(v) for v in k_scale_per_layer]
    if len(k_scales) != n:
        raise ValueError(f"k_scale_per_layer length {len(k_scales)} != n layers {n}")
    cap = [1000.0 * h * p.porosity for h in dz]
    fc = [c * p.field_capacity_fraction for c in cap]
    w_res = [p.air_dry_water_mm * h / p.depth_m for h in dz]
    tops, z = [], 0.0
    for h in dz:
        tops.append(z)
        z += h
    active = [max(0.0, min(h, z_evap - top)) for h, top in zip(dz, tops)]
    w_c = [min(p.evaporable_water_stage2_mm / z_evap, max(0.0, c - r) / h) * overlap
           for h, c, r, overlap in zip(dz, cap, w_res, active)]
    w = [1000.0 * h * t for h, t in zip(dz, th0)]
    initial_outflow = _settle(w, cap)      # an arm with a lower porosity than the state it inherits passes the excess down
    # layers reached by evaporation: those whose top lies above the evaporation depth (at least the surface layer)
    n_evap = max(1, sum(1 for t in tops if t < z_evap - 1e-12))
    steps = p.integration_steps_per_day
    # same drainage flux q(theta) as the bucket: the excess of a layer of thickness h decays L / h times faster
    drain = [1 - (1 - p.drainage_fraction_day) ** (p.depth_m / h / steps) for h in dz]
    t_lo, t_hi = temperature_domain(p)
    heat = np.full(n,forcing[0]['temp_c']) if initial_heat is None else np.asarray(initial_heat).copy()
    e_layers=np.zeros(n); m_layers=np.zeros(n); h2_layers=np.zeros(n)
    old_top=forcing[0].get('temp_profile_c',[forcing[0]['temp_c']])[0]
    old_bottom=forcing[0].get('bottom_temp_profile_c',[old_top])[0]
    rows = []
    for day, f in enumerate(forcing):
        if f.get("nacl_mol_l", 0.0):
            raise ValueError("The layered column is defined for forcing without salt")
        rain, evap = float(f.get("water_mm", 0.0)), float(f["evaporation_mm"])
        profile = f.get("temp_profile_c")
        temps = [f["temp_c"]] if profile is None else list(profile)
        if steps % len(temps) or min(rain, evap) < 0 or not all(isfinite(v) and t_lo <= v <= t_hi for v in temps):
            raise ValueError("Invalid forcing")
        block = steps // len(temps)
        c_h2, c_co = f.get("h2_mol_m3", p.h2_mol_m3), f.get("co_mol_m3", p.co_mol_m3)
        w[0] += rain
        outflow = _settle(w, cap) + (initial_outflow if day == 0 else 0.0)
        evaporation = h2 = co = 0.0
        for i in range(steps):
            temp = temps[i // block]
            before = list(w)
            for j in range(n):                                   # redistribution above field capacity
                d = (w[j] - fc[j]) * drain[j]
                if d > 0.0:
                    w[j] -= d
                    if j + 1 < n:
                        w[j + 1] += d
                    else:
                        outflow += d
            outflow += _settle(w, cap)
            demand = evap / steps
            for j in range(n_evap):                              # drying front
                if demand <= 0.0:
                    break
                loss = _evaporate(w[j], demand, w_c[j], w_res[j])
                w[j] = max(0.0, w[j] - loss)
                demand -= loss
                evaporation += loss
            bottom = f.get('bottom_temp_profile_c',temps)[i // block]
            theta_heat = np.minimum(p.porosity,np.asarray(w)/(1000*np.asarray(dz)))
            heat = heat_step(heat,old_top,temp,old_bottom,bottom,theta_heat,dz,86400/steps,conductivity_scale) if depth_heat else np.full(n,temp)
            old_top,old_bottom=temp,bottom
            thermal = p.q10 ** ((temp - p.reference_temp_c) / 10)
            th_h2 = thermal * inactivation(temp, p.high_temp_h2_c, p.deactivation_h2_kj_mol)
            th_co = thermal * inactivation(temp, p.high_temp_co_c, p.deactivation_co_kj_mol)
            d_h2, d_co, k_h2, k_co = [], [], [], []
            for j in range(n):                                   # midpoint quadrature, as in the bucket
                thermal = p.q10 ** ((heat[j] - p.reference_temp_c) / 10)
                th_h2 = thermal * inactivation(heat[j],p.high_temp_h2_c,p.deactivation_h2_kj_mol)
                th_co = thermal * inactivation(heat[j],p.high_temp_co_c,p.deactivation_co_kj_mol)
                theta = min(p.porosity, (w[j] + before[j]) / 2 / (1000.0 * dz[j]))
                a = activation(water_potential(theta, p), p)
                mq = (p.porosity - theta) ** (10 / 3) / p.porosity ** 2
                d_h2.append(p.d_h2_m2_s * mq)
                d_co.append(p.d_co_m2_s * mq)
                k_h2.append(p.k_h2_s * p.gamma_h2 * k_scales[j] * a * th_h2)
                k_co.append(p.k_co_s * p.gamma_co * k_scales[j] * a * th_co)
            j_h2, j_co = stack_flux(c_h2, d_h2, k_h2, dz), stack_flux(c_co, d_co, k_co, dz)
            oxygen = 0.5 * (j_h2 + j_co)
            frac = min(1.0, p.oxygen_supply_mol_m2_s / oxygen) if oxygen else 1.0
            local_h2=local_uptake(c_h2,d_h2,k_h2,dz)*frac
            local_co=local_uptake(c_co,d_co,k_co,dz)*frac
            assert abs(sum(local_h2)-j_h2*frac)<max(1e-18,j_h2*1e-8)
            h2_layers+=local_h2*86400/steps
            # Unified Option 2A convention: in-situ reaction Gibbs energy at daily mean temperature and gross Gibbs dissipation (capture_fraction=1.0), matching eq_biodt.v03.energy.arm_energy
            t_k_day = float(f["temp_c"]) + 273.15
            x_h2 = E_MOD._atm("h2_mixing_ratio")
            p_tot_bar = p.h2_mol_m3 / x_h2 * E_MOD.R * t_k_day / 1e5
            y_h2_insitu = -E_MOD.dg("h2", t_k_day, p_gas_bar=c_h2 * E_MOD.R * t_k_day / 1e5,
                                    p_o2_bar=E_MOD._atm("o2_mixing_ratio") * p_tot_bar)
            y_co_insitu = -E_MOD.dg("co", t_k_day, p_gas_bar=c_co * E_MOD.R * t_k_day / 1e5,
                                    p_o2_bar=E_MOD._atm("o2_mixing_ratio") * p_tot_bar,
                                    p_co2_bar=E_MOD._atm("co2_mixing_ratio") * p_tot_bar)
            e_layers+=(local_h2*y_h2_insitu+local_co*y_co_insitu)*86400/steps
            m_layers+=1.9e-17*np.exp(69000/8.314462618*(1/283.15-1/(heat+273.15)))*86400/steps
            h2 += j_h2 * frac / steps
            co += j_co * frac / steps
        wet = 0.0                                                # depth to which water exceeds the air-dry content
        for j in range(n):
            if w[j] > w_res[j] + 1e-9 * cap[j]:
                wet = tops[j] + dz[j]
        rows.append({"day": day, "water_input_mm": rain, "outflow_mm": outflow, "evaporation_mm": evaporation,
                     "water_mm": sum(w), "wetted_depth_m": wet,
                     "gas": {"h2_mol_m2_s": h2, "co_mol_m2_s": co}})
    return {"final_heat":heat.tolist(),"layer_captured_energy_j_m2":e_layers.tolist(),"layer_maintenance_j_cell":m_layers.tolist(),"layer_h2_mol_m2":h2_layers.tolist(),"trajectory": rows, "dz_m": dz, "final_theta": [w[j] / (1000.0 * dz[j]) for j in range(n)],
            "summary": {"h2_uptake_mol_m2": sum(r["gas"]["h2_mol_m2_s"] * 86400 for r in rows),
                        "co_uptake_mol_m2": sum(r["gas"]["co_mol_m2_s"] * 86400 for r in rows),
                        "outflow_mm": sum(r["outflow_mm"] for r in rows),
                        "max_wetted_depth_m": max((r["wetted_depth_m"] for r in rows), default=0.0)}}
