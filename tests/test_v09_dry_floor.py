"""v0.9 D2: residual dry-soil activity floor a0 (activation = a0 + (1 - a0) * ramp)."""
from dataclasses import replace
from math import isclose

import pytest

from eq_biodt.v03.process import Parameters, State, activation, gas_exchange, simulate
from eq_biodt.v03.uq_inputs import inputs_for, load_parameter_ranges

P = Parameters(k_h2_s=.001, k_co_s=.001)


def test_default_floor_is_zero_and_reproduces_v08_activation():
    assert P.dry_activity_floor == 0.
    assert activation(-200., P) == 0. and activation(None, P) == 0.
    assert activation(-.05, P) == 1.


def test_floor_lifts_dry_state_and_keeps_wet_end():
    p = replace(P, dry_activity_floor=.01)
    assert activation(-200., p) == pytest.approx(.01)
    assert activation(None, p) == pytest.approx(.01)          # air-dry bucket floor (theta -> 0)
    assert activation(-.05, p) == 1.
    ramp = activation(-1., P)
    assert activation(-1., p) == pytest.approx(.01 + .99 * ramp)


def test_floor_validation():
    for bad in (-.1, 1.1):
        with pytest.raises(ValueError):
            replace(P, dry_activity_floor=bad)


def test_diffusion_only_ignores_floor():
    p = replace(P, mechanism="diffusion_only", dry_activity_floor=.2)
    assert activation(-500., p) == 1.


def test_dry_deposition_velocity_is_reaction_limited():
    """Under very dry soil the Millington-Quirk diffusivity is maximal, so the floor gives
    J ~ C k a0 L (thin-layer, reaction-limited limit) and v_d = J / C."""
    a0 = .007
    p = replace(P, dry_activity_floor=a0)
    g = gas_exchange(.005, 25., p)
    assert g["activation"] == pytest.approx(a0)
    vd = g["h2_mol_m2_s"] / p.h2_mol_m3
    assert isclose(vd, p.k_h2_s * a0 * p.depth_m, rel_tol=.02)
    assert g["moisture_activation"] == 0.


def test_dry_control_uptake_positive_with_floor_and_zero_without():
    forcing = [{"water_mm": 0., "evaporation_mm": 1., "temp_c": 25.} for _ in range(14)]
    assert simulate(State(1.8), forcing, P)["summary"]["h2_uptake_mol_m2"] == 0.
    up = simulate(State(1.8), forcing, replace(P, dry_activity_floor=.01))["summary"]["h2_uptake_mol_m2"]
    assert up > 0


def test_registry_entry_and_v08_input_space_unchanged():
    R = load_parameter_ranges()
    e = R["dry_activity_floor"]
    assert e["dist"] == "loguniform" and 0 < e["low"] < e["high"] < .1
    assert e["since"] == "0.9" and e["reference_value"] == 0.
    assert "Jordaan" in e["note"] and "Tribbia" in e["note"]
    v08 = [i.name for i in inputs_for([], release="0.8")]
    v09 = [i.name for i in inputs_for([])]
    assert "dry_activity_floor" not in v08 and "dry_activity_floor" in v09
    assert len(v08) == 13
