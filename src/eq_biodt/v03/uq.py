"""Saltelli / Jansen quasi-Monte Carlo uncertainty and sensitivity analysis for EQ-BioDT v0.8.

Provides:
- `task_seed(key)` — deterministic 64-bit integer seed from sha256(key).
- `design(inputs, n, seed)` — scrambled Sobol' (2d) Saltelli design with individual and status-group
  re-sampling blocks `[A, B, AB_1..AB_d, AB_G1..AB_G3]`, shape `(n * (d + 5), d)`.
- `evaluate_rows(spec, inputs, rows)` — evaluate a `LevelSpec` on each design row.
- `analyse(inputs, n, outputs, headline, boot=500, seed=0)` — joint intervals, Saltelli (2010) first-order
  and Jansen (1999) total-order Sobol' indices (individual and grouped by audit status), refusal handling
  (< 5 % variance mode, >= 5 % binary refusal-indicator mode, closed-gate exact deductive zero), and
  N/2 vs N quantile convergence diagnostics.
"""
from __future__ import annotations

from dataclasses import asdict
import hashlib
from typing import Callable

import numpy as np
from scipy.stats import qmc

from .external_models import MODELS
from .questions import QUESTIONS, LevelSpec, evaluate, excluded_params
from .uq_inputs import Input, inputs_for

GROUP_STATUSES: tuple[str, ...] = ("verified_in_source", "modeller_assumption", "source_not_checked")


# Input designs (v0.9). 'process': scenario fixed at the v0.8 reference (process parameters and constants sampled);
# 'joint12': plus temperature, evaporation, air-dry potential and pressure with the 12 mm reference event;
# 'joint': plus the event depth from the primary rain product; 'joint_nasa': event depth from the second product.
DESIGNS = {"process": (), "joint12": ("temp_c", "evaporation_mm", "psi_air_dry_mpa", "surface_pressure_hpa"),
           "joint": ("temp_c", "evaporation_mm", "psi_air_dry_mpa", "surface_pressure_hpa", "event_mm"),
           "joint_nasa": ("temp_c", "evaporation_mm", "psi_air_dry_mpa", "surface_pressure_hpa", "event_mm_nasapower")}


def inputs_for_spec(spec: LevelSpec, release: str | None = None, design: str = "process") -> list[Input]:
    """Sorted `Input` list for a `LevelSpec`: constants of its chain, non-intervened twin parameters (of `release`, None =
    current registry) and, for joint designs, the sampled scenario settings."""
    cids = [c for mid in (*spec.upstream, *spec.downstream) for c in MODELS[mid].constants]
    items = inputs_for(cids, excluded_params(spec, release), release=release)
    if DESIGNS[design]:
        from .scenario import scenario_inputs
        items = sorted(items + list(scenario_inputs(DESIGNS[design]).values()), key=lambda x: x.name)
    return items


def groups_for(inputs: list[Input]) -> tuple[str, ...]:
    """Grouped re-sampling blocks: the three audit statuses (v0.8), further statuses of sampled parameters (v0.9:
    'derived_from_measurement') and 'scenario' when scenario inputs are present. v0.8 input lists give the v0.8 blocks."""
    extra = sorted({i.status for i in inputs if i.kind != "scenario"} - set(GROUP_STATUSES))
    return GROUP_STATUSES + tuple(extra) + (("scenario",) if any(i.kind == "scenario" for i in inputs) else ())


def _in_group(inp: Input, g: str) -> bool:
    return inp.kind == "scenario" if g == "scenario" else (inp.kind != "scenario" and inp.status == g)


def task_seed(key: str) -> int:
    """Deterministic non-negative 64-bit seed from the first 8 bytes of sha256(key)."""
    return int.from_bytes(hashlib.sha256(key.encode("utf-8")).digest()[:8], "big")


def _icdf(u: np.ndarray, inp: Input) -> np.ndarray:
    """Map uniform u in [0, 1) through the inverse CDF of `inp`."""
    lo, mode, hi = float(inp.low), float(inp.value), float(inp.high)
    if hi == lo:
        return np.full_like(u, lo, dtype=float)
    if inp.dist == "uniform":
        return lo + u * (hi - lo)
    if inp.dist == "empirical":
        # piecewise linear through (0.05, p05) ... (0.95, p95); u in [0, 1) is mapped onto [0.05, 0.95]
        return np.interp(0.05 + 0.9 * u, (0.05, 0.25, 0.50, 0.75, 0.95), inp.knots)
    if inp.dist == "loguniform":
        if lo > 0.0 and hi > 0.0:
            return np.exp(np.log(lo) + u * (np.log(hi) - np.log(lo)))
        if lo < 0.0 and hi < 0.0:
            a, b = abs(hi), abs(lo)  # 0 < a <= b
            return -np.exp(np.log(a) + (1.0 - u) * (np.log(b) - np.log(a)))
        raise ValueError(f"loguniform requires bounds of the same strict sign, got [{lo}, {hi}] for {inp.name}")
    if inp.dist == "triangular":
        c = min(max(mode, lo), hi)
        span = hi - lo
        fc = (c - lo) / span
        out = np.empty_like(u, dtype=float)
        left = u <= fc
        if c > lo:
            out[left] = lo + np.sqrt(np.maximum(0.0, u[left] * span * (c - lo)))
        else:
            out[left] = lo
        if hi > c:
            out[~left] = hi - np.sqrt(np.maximum(0.0, (1.0 - u[~left]) * span * (hi - c)))
        else:
            out[~left] = hi
        return out
    raise ValueError(f"Unknown distribution {inp.dist!r} for input {inp.name!r}")


def design(inputs: list[Input], n: int, seed: int) -> np.ndarray:
    """Build the Saltelli (2010) + group-Sobol' design matrix of shape `(n * (d + 5), d)`.

    Blocks of `n` rows each:
    - Block 0: A
    - Block 1: B
    - Blocks 2 .. d+1: AB_j (A with column j from B)
    - Blocks d+2 .. d+4: AB_G for each status in GROUP_STATUSES (A with all columns of that status from B)
    """
    d = len(inputs)
    groups = groups_for(inputs)
    if d == 0:
        return np.empty(((2 + len(groups)) * n, 0), dtype=float)
    sampler = qmc.Sobol(d=2 * d, scramble=True, seed=seed)
    u = sampler.random(n)
    u_a, u_b = u[:, :d], u[:, d:]
    a = np.column_stack([_icdf(u_a[:, j], inp) for j, inp in enumerate(inputs)])
    b = np.column_stack([_icdf(u_b[:, j], inp) for j, inp in enumerate(inputs)])

    blocks = [a, b]
    for j in range(d):
        ab_j = a.copy()
        ab_j[:, j] = b[:, j]
        blocks.append(ab_j)
    for g in groups:
        ab_g = a.copy()
        for j, inp in enumerate(inputs):
            if _in_group(inp, g):
                ab_g[:, j] = b[:, j]
        blocks.append(ab_g)
    return np.vstack(blocks)


# ---------------------------------------------------------------- energy inputs (v0.9 D9)
ENERGY_RAW_KEYS = ("power_h2_w_m2", "power_co_w_m2", "power_w_m2", "power_fixed_yield_w_m2",
                   "nstar_culture_cells_g", "nstar_basal_cells_g", "coverage_culture", "coverage_basal",
                   "power_change_pct", "power_h2_change_pct", "power_co_change_pct", "nstar_change_pct",
                   "maintenance_change_pct", "nstar_density_change_pct",
                   "nstar_culture_reference_cells_g", "nstar_basal_reference_cells_g",
                   "nstar_culture_cells_m2", "nstar_basal_cells_m2",
                   "net_ceiling_culture_g_c_m2_yr", "net_ceiling_basal_g_c_m2_yr",
                   "maintenance_exceeds_power_culture", "maintenance_exceeds_power_basal")
ENERGY_SETTING = {"maintenance_activation_energy_kj_mol": "ea_kj_mol", "reference_cell_density_cells_g": "rho_ref_cells_g"}


def energy_inputs() -> list[Input]:
    """The two sampled energy-budget inputs, appended after the inputs of a level (they do not enter the simulation,
    so the uptake design of the level is unchanged): Ea of maintenance and the reference total cell density."""
    from . import energy as _en
    m = _en.registry()
    ea, rho = m["maintenance"]["activation_energy_kj_mol"], m["reference_cell_density_cells_g"]
    return [Input("maintenance_activation_energy_kj_mol", "energy", ea["dist"], ea["low"], ea["value"], ea["high"], ea["status"]),
            Input("reference_cell_density_cells_g", "energy", rho["dist"], rho["low"], rho["value"], rho["high"], rho["status"])]


def energy_central() -> dict:
    return {ENERGY_SETTING[i.name]: float(i.value) for i in energy_inputs()}


def energy_settings(inputs: list[Input], n: int, seed: int, start: int, stop: int) -> list[list[dict]]:
    """Energy settings for design rows start..stop-1 of `design(inputs, n, seed)`, extended by the energy inputs.

    The extended design has the blocks [A, B, AB_1..AB_d, AB_e1..AB_ee, AB_G..] for inputs + energy_inputs(); the energy
    columns come from a separate scrambled Sobol' stream, so the uptake rows are those of the v0.9 design. Every design
    row gets its own setting (B and the group blocks that contain an energy input take that column from B); rows of
    block A also get the settings of the blocks AB_ek (A with energy column k from B), which need no new simulation."""
    ext = energy_inputs()
    e = len(ext)
    d = len(inputs)
    groups = groups_for(inputs)
    if groups != groups_for(inputs + ext):
        raise ValueError("energy inputs would add an input group; the extended design is not block compatible")
    sampler = qmc.Sobol(d=2 * e, scramble=True, seed=(seed + 0x9E3779B97F4A7C15) % (2 ** 63))
    u = sampler.random(n)
    a = np.column_stack([_icdf(u[:, j], inp) for j, inp in enumerate(ext)])
    b = np.column_stack([_icdf(u[:, e + j], inp) for j, inp in enumerate(ext)])
    names = [ENERGY_SETTING[i.name] for i in ext]

    def st(vals):
        return {k: float(v) for k, v in zip(names, vals)}

    out = []
    for k in range(start, stop):
        blk, i = divmod(k, n)
        if blk == 1:
            row = b[i]
        elif blk >= d + 2:
            g = groups[blk - d - 2]
            row = np.array([b[i, j] if _in_group(inp, g) else a[i, j] for j, inp in enumerate(ext)])
        else:
            row = a[i]
        sets = [st(row)]
        if blk == 0:
            for j in range(e):
                v = a[i].copy()
                v[j] = b[i, j]
                sets.append(st(v))
        out.append(sets)
    return out


def extended_energy_rows(rows: list[dict], n: int, d: int, groups: tuple[str, ...]) -> list[dict]:
    """Rows of the extended design for the energy outputs, built from raw rows carrying `__energy__` lists."""
    e = len(energy_inputs())
    own = [r.get("__energy__", [{}])[0] for r in rows]
    blocks = [own[b * n:(b + 1) * n] for b in range(d + 2)]
    for j in range(e):
        blocks.append([(rows[i].get("__energy__") or [{}] * (e + 1))[1 + j] for i in range(n)])
    for g in range(len(groups)):
        b = d + 2 + g
        blocks.append(own[b * n:(b + 1) * n])
    out = []
    for blk in blocks:
        out.extend({k: r.get(k) for k in ENERGY_RAW_KEYS} for r in blk)
    return out


def evaluate_rows(spec: LevelSpec, inputs: list[Input], rows: np.ndarray, *, closure: str = "reads",
                  fixed_params: dict | None = None, energy: list[list[dict]] | None = None,
                  release: str | None = None) -> list[dict]:
    """Evaluate `spec` on each row of `rows` (`shape = (m, len(inputs))`). `closure='mag_only'` is the v0.8 gate rule;
    `fixed_params` are held at the given values in every row (unless sampled)."""
    const_idx = [(j, inp.name) for j, inp in enumerate(inputs) if inp.kind == "constant"]
    param_idx = [(j, inp.name) for j, inp in enumerate(inputs) if inp.kind == "parameter"]
    scen_idx = [(j, inp.name) for j, inp in enumerate(inputs) if inp.kind == "scenario"]
    results: list[dict] = []
    for k, row in enumerate(rows):
        consts = {name: float(row[j]) for j, name in const_idx}
        params = {**(fixed_params or {}), **{name: float(row[j]) for j, name in param_idx}}
        scen = {name: float(row[j]) for j, name in scen_idx} or None
        r = evaluate(spec, constants=consts, params=params, scenario=scen, closure=closure,
                     keep_twin_result=False, energy=energy[k] if energy is not None else None, release=release)
        if energy is not None:
            r["__energy__"] = [{key: o.get(key) for key in ENERGY_RAW_KEYS} for o in r["__energy__"]]
        results.append(r)
    return results


def _sobol_block_estimates(
    mat: np.ndarray,
    d: int,
    names: list[str],
    boot: int,
    seed: int,
    groups: tuple[str, ...] | None = None,
) -> tuple[dict[str, list[float]], dict[str, list[float]], dict[str, list[float]], dict[str, list[float]]]:
    """Compute Saltelli 2010 S1 and Jansen 1999 ST with bootstrap 95% CIs on `mat` of shape `(d + 5, m)`."""
    zero_s1 = {name: [0.0, 0.0, 0.0] for name in names}
    zero_st = {name: [0.0, 0.0, 0.0] for name in names}
    groups = groups if groups is not None else GROUP_STATUSES
    zero_gs1 = {g: [0.0, 0.0, 0.0] for g in groups}
    zero_gst = {g: [0.0, 0.0, 0.0] for g in groups}

    m = mat.shape[1]
    if m < 2:
        return zero_s1, zero_st, zero_gs1, zero_gst

    ya = mat[0]
    yb = mat[1]
    y_ab = mat[2:]  # shape (d + 3, m)
    var_y = float(np.var(np.concatenate([ya, yb]), ddof=0))
    if not np.isfinite(var_y) or var_y <= 1e-30:
        return zero_s1, zero_st, zero_gs1, zero_gst

    diff = y_ab - ya[None, :]  # shape (d + 3, m)
    term_s1 = yb[None, :] * diff
    term_st = 0.5 * (diff * diff)

    s1_est = np.mean(term_s1, axis=1) / var_y
    st_est = np.mean(term_st, axis=1) / var_y

    if boot > 0:
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, m, size=(boot, m))
        counts = np.zeros((boot, m), dtype=float)
        rows_grid = np.broadcast_to(np.arange(boot)[:, None], (boot, m))
        np.add.at(counts, (rows_grid, idx), 1.0 / m)

        mean_ab = 0.5 * (counts @ (ya + yb))
        var_b = 0.5 * (counts @ (ya * ya + yb * yb)) - mean_ab * mean_ab
        valid_b = var_b > 1e-30
        if np.any(valid_b):
            counts_v = counts[valid_b]
            var_v = var_b[valid_b][:, None]
            s1_boot = (counts_v @ term_s1.T) / var_v
            st_boot = (counts_v @ term_st.T) / var_v
            s1_lo, s1_hi = np.quantile(s1_boot, [0.025, 0.975], axis=0)
            st_lo, st_hi = np.quantile(st_boot, [0.025, 0.975], axis=0)
        else:
            s1_lo = s1_hi = s1_est
            st_lo = st_hi = st_est
    else:
        s1_lo = s1_hi = s1_est
        st_lo = st_hi = st_est

    s1 = {names[j]: [float(s1_est[j]), float(s1_lo[j]), float(s1_hi[j])] for j in range(d)}
    st = {names[j]: [float(st_est[j]), float(st_lo[j]), float(st_hi[j])] for j in range(d)}
    gs1 = {
        g: [float(s1_est[d + k]), float(s1_lo[d + k]), float(s1_hi[d + k])]
        for k, g in enumerate(groups)
    }
    gst = {
        g: [float(st_est[d + k]), float(st_lo[d + k]), float(st_hi[d + k])]
        for k, g in enumerate(groups)
    }
    return s1, st, gs1, gst


def analyse(
    inputs: list[Input],
    n: int,
    outputs: list[dict],
    headline: list[str],
    boot: int = 500,
    seed: int = 0,
) -> dict:
    """Analyse the `n * (d + 5)` output rows produced on `design(inputs, n, ...)`.

    Returns `{output_name: {median, q05, q25, q75, q95, refusal_fraction, mode, S1, ST, group_S1, group_ST, convergence,
    dropped_column_fraction, conditional_on_valid_runs}}`. In variance mode with refusals below 5 %, Saltelli columns with a
    refused run in any block are dropped: the indices then describe the runs without refusal (conditional_on_valid_runs).
    """
    d = len(inputs)
    names = [inp.name for inp in inputs]
    groups = groups_for(inputs)
    nb = d + 2 + len(groups)
    expected = n * nb
    if len(outputs) != expected:
        raise ValueError(f"Expected {expected} output rows for n={n}, d={d}, got {len(outputs)}")

    result: dict[str, dict] = {}
    for key in headline:
        deduced_rows = sum(1 for r in outputs if key in r.get("__deduced__", ()))
        if deduced_rows == expected or (
            deduced_rows > 0 and all(r.get(key) in (0.0, None) for r in outputs)
        ):
            result[key] = {
                "median": 0.0,
                "q05": 0.0,
                "q25": 0.0,
                "q75": 0.0,
                "q95": 0.0,
                "frac_neg": 0.0,
                "frac_zero": 1.0,
                "frac_pos": 0.0,
                "refusal_fraction": 0.0,
                "mode": "deduced",
                "S1": {name: [0.0, 0.0, 0.0] for name in names},
                "ST": {name: [0.0, 0.0, 0.0] for name in names},
                "group_S1": {g: [0.0, 0.0, 0.0] for g in groups},
                "group_ST": {g: [0.0, 0.0, 0.0] for g in groups},
                "convergence": {"half_n_shift_frac": 0.0, "flagged": False},
                "dropped_column_fraction": 0.0,
                "conditional_on_valid_runs": False,
            }
            continue

        raw_blocks = [
            [outputs[b * n + i].get(key) for i in range(n)]
            for b in range(nb)
        ]
        base_vals = raw_blocks[0] + raw_blocks[1]
        refused_base = sum(1 for v in base_vals if v is None)
        refusal_fraction = float(refused_base / len(base_vals)) if base_vals else 0.0

        admitted_full = np.array([float(v) for v in base_vals if v is not None], dtype=float)
        half = max(1, n // 2)
        base_half = raw_blocks[0][:half] + raw_blocks[1][:half]
        admitted_half = np.array([float(v) for v in base_half if v is not None], dtype=float)

        if admitted_full.size > 0:
            q05, q25, median, q75, q95 = [
                float(x) for x in np.quantile(admitted_full, [0.05, 0.25, 0.50, 0.75, 0.95])
            ]
            if admitted_half.size > 0:
                q05_h, q95_h = [float(x) for x in np.quantile(admitted_half, [0.05, 0.95])]
                span = q95 - q05
                shift = float(max(abs(q05_h - q05), abs(q95_h - q95)) / span) if span > 1e-15 else 0.0
            else:
                shift = 0.0
            discrete = bool(np.all(admitted_full == np.round(admitted_full)))
            # integer-valued outputs (e.g. active days) have quantiles that jump by whole units; the 5 % rule does not apply
            convergence = {"half_n_shift_frac": shift, "discrete": discrete, "flagged": bool(shift > 0.05 and not discrete)}
        else:
            median = q05 = q25 = q75 = q95 = None
            convergence = {"half_n_shift_frac": 0.0, "flagged": False}

        dropped = 0.0
        if refusal_fraction >= 0.05:
            mode = "refusal_indicator"
            ind_mat = np.array(
                [[1.0 if v is None else 0.0 for v in block] for block in raw_blocks],
                dtype=float,
            )
            s1, st, gs1, gst = _sobol_block_estimates(ind_mat, d, names, boot, seed, groups)
        elif admitted_full.size > 0 and float(np.max(admitted_full) - np.min(admitted_full)) <= 1e-9 * max(
            1.0, abs(float(np.mean(admitted_full)))
        ):
            mode = "constant"
            s1 = {}
            st = {}
            gs1 = None
            gst = None
        else:
            mode = "variance"
            valid_cols = [
                i for i in range(n) if all(raw_blocks[b][i] is not None for b in range(nb))
            ]
            # v0.10: a Saltelli column (one row in each block) with a refused run in any block is dropped, so the indices
            # are conditional on the parameter-dependent event 'no block refused'; the share of dropped columns is kept
            dropped = float((n - len(valid_cols)) / n) if n else 0.0
            if len(valid_cols) >= 2:
                val_mat = np.array(
                    [[float(raw_blocks[b][i]) for i in valid_cols] for b in range(nb)],
                    dtype=float,
                )
                s1, st, gs1, gst = _sobol_block_estimates(val_mat, d, names, boot, seed, groups)
            else:
                s1 = {name: [0.0, 0.0, 0.0] for name in names}
                st = {name: [0.0, 0.0, 0.0] for name in names}
                gs1 = {g: [0.0, 0.0, 0.0] for g in groups}
                gst = {g: [0.0, 0.0, 0.0] for g in groups}

        if admitted_full.size == 0:
            frac_neg = frac_zero = frac_pos = None
        elif mode == "constant":
            c_val = float(median)
            frac_neg = 1.0 if c_val < 0.0 else 0.0
            frac_zero = 1.0 if c_val == 0.0 else 0.0
            frac_pos = 1.0 if c_val > 0.0 else 0.0
        else:
            frac_neg = float(f"{float(np.mean(admitted_full < 0.0)):.6g}")
            frac_zero = float(f"{float(np.mean(admitted_full == 0.0)):.6g}")
            frac_pos = float(f"{float(np.mean(admitted_full > 0.0)):.6g}")

        result[key] = {
            "median": median,
            "q05": q05,
            "q25": q25,
            "q75": q75,
            "q95": q95,
            "frac_neg": frac_neg,
            "frac_zero": frac_zero,
            "frac_pos": frac_pos,
            "refusal_fraction": refusal_fraction,
            "mode": mode,
            "S1": s1,
            "ST": st,
            "group_S1": gs1,
            "group_ST": gst,
            "convergence": convergence,
            "dropped_column_fraction": dropped,
            "conditional_on_valid_runs": bool(mode == "variance" and dropped > 0.0),
        }
    return result


# ---------------------------------------------------------------- test & convenience helpers


def uniform_inputs(d: int, low: float, high: float) -> list[Input]:
    """Create `d` synthetic uniform inputs named `x1 .. xd` for benchmark tests."""
    mid = 0.5 * (low + high)
    return [
        Input(
            name=f"x{j + 1}",
            kind="constant",
            dist="uniform",
            low=float(low),
            value=float(mid),
            high=float(high),
            status=GROUP_STATUSES[j % len(GROUP_STATUSES)],
        )
        for j in range(d)
    ]


def ishigami(x: np.ndarray, a: float = 7.0, b: float = 0.1) -> float:
    """Standard Ishigami (1990) test function on `[-pi, pi]^3`."""
    return float(np.sin(x[0]) + a * (np.sin(x[1]) ** 2) + b * (x[2] ** 4) * np.sin(x[0]))


def analyse_function(
    fn: Callable[[np.ndarray], float],
    inputs: list[Input],
    n: int = 1024,
    boot: int = 500,
    seed: int = 0,
) -> dict:
    """Run `design` and `analyse` on a pure scalar function `fn(row) -> float`."""
    rows = design(inputs, n, seed)
    outputs = [{"y": float(fn(row)), "__refused__": None, "__deduced__": []} for row in rows]
    return analyse(inputs, n, outputs, ["y"], boot=boot, seed=seed)["y"]


def level_of(
    slug: str,
    *,
    series: str | int = 0,
    x: float | str | None = None,
    sample: str | None = None,
) -> LevelSpec:
    """Locate a `LevelSpec` in `QUESTIONS[slug]` by series index/id and `x` or `sample`."""
    q = QUESTIONS[slug]
    s = q.series[series] if isinstance(series, int) else next(sr for sr in q.series if sr.id == series)
    if sample is not None:
        return next(l for l in s.levels if l.sample == sample or l.x == sample)
    if x is not None:
        return next(l for l in s.levels if l.x == x)
    return s.levels[0]


def run_level(
    spec: LevelSpec,
    n: int = 32,
    headline: list[str] | None = None,
    boot: int = 200,
    seed: int = 0,
    *,
    release: str | None = None,
    closure: str = "reads",
    input_design: str = "process",
) -> dict:
    """Design, evaluate, and analyse a single `LevelSpec` at sample size `n` (release='0.8', closure='mag_only' is v0.8)."""
    inps = inputs_for_spec(spec, release=release, design=input_design)
    rows = design(inps, n, seed)
    raw = evaluate_rows(spec, inps, rows, closure=closure, release=release)
    hl = headline or [k for k in raw[0] if not k.startswith("__")]
    return {
        "n": n,
        "inputs": [asdict(i) for i in inps],
        "outputs": analyse(inps, n, raw, hl, boot=boot, seed=seed),
    }
