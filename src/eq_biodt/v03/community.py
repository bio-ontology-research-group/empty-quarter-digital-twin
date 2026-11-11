"""Community factors gamma_g from reasoner memberships and mapped-read weights.

q_s(C) = sum_{g in C} w_sg / sum_g w_sg over mapped reference MAGs, where C is a class whose
members are entailed by the OWL reasoner (data/v03/entailed_memberships.json), not read from
table flags. These are deduced quantities: they have no causal ancestors and no intervention
changes them. Samples with missing mapping weights are excluded, not treated as zero.
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from .evidence import sha256, source_directory
from .ontology import load_classification

DATA = Path(__file__).resolve().parents[3] / "data" / "v03"
if not DATA.exists():
    DATA = Path(__file__).parent / "data"
MODES = ("reference", "gate", "proportional")
GAS_CLASS = {"h2": "H2CarrierMAG", "co": "COCarrierMAG"}
CLASSES = ("H2CarrierMAG", "COCarrierMAG", "H2AutotrophicCandidateMAG", "CBBCompleteMAG",
           "HighQualityH2AutotrophicCandidateMAG", "DualH2COAutotrophicCandidateMAG",
           "ThreeGeneCBBMAG", "RuBisCOPRKMAG", "RuBisCOMAG", "ArchaealRuBisCOMAG")
# v0.9 hydrogenase-group carrier subclasses (present once the v0.9 reasoner output is installed)
H2_GROUPS = {"1l": "H2Group1lCarrierMAG", "1h": "H2Group1hCarrierMAG", "2a": "H2Group2aCarrierMAG"}
# Entailed subsumptions (sub, super) from the TBox definitions in ontology.py.
SUBSUMPTIONS = (("H2AutotrophicCandidateMAG", "H2CarrierMAG"), ("H2AutotrophicCandidateMAG", "CBBCompleteMAG"),
                ("HighQualityH2AutotrophicCandidateMAG", "H2AutotrophicCandidateMAG"),
                ("DualH2COAutotrophicCandidateMAG", "H2AutotrophicCandidateMAG"),
                ("DualH2COAutotrophicCandidateMAG", "COCarrierMAG"),
                ("CBBCompleteMAG", "RuBisCOPRKMAG"), ("ThreeGeneCBBMAG", "RuBisCOPRKMAG"),
                ("RuBisCOPRKMAG", "RuBisCOMAG"), ("ArchaealRuBisCOMAG", "RuBisCOMAG"))
TOL = 1e-12
# Read-level marker (genome equivalents, 60 % identity read screen, independent of the MAG catalogue) that can license
# the closure premise of a gated class. The candidate class has no read marker of its own; absence of every H2 marker
# read is a necessary condition for it, so its closure premise uses the H2 marker.
READ_MARKER = {"H2CarrierMAG": "total_h2_marker_ge", "COCarrierMAG": "coxL_formI",
               "H2AutotrophicCandidateMAG": "total_h2_marker_ge"}
CLOSURE_RULES = ("reads", "mag_only")      # v0.9 default: closure needs read-level support; mag_only = v0.8
STATES = ("open", "closed", "unresolved")
STATE_LABELS = {"open": "carrier genome mapped",
                "closed": "no capacity: no carrier genome and no marker reads",
                "unresolved": "capacity detected in reads, carrier genome unresolved"}


@lru_cache(maxsize=1)
def _load(data: Path = DATA) -> dict:
    classified = load_classification(data)
    sources = source_directory()
    entry = __import__("json").loads((sources / "manifest.json").read_text())["sources"]["read_mapping"]
    path = sources / entry["file"]
    digest = sha256(path)
    if digest != entry["sha256"]:
        raise ValueError("Read-mapping source digest mismatch")
    cover = pd.read_csv(path, sep="\t", names=["sample", "rep", "pct"])
    bad = cover.loc[cover.pct.isna(), "sample"].unique()
    cover = cover.loc[~cover["sample"].isin(bad) & cover.rep.ne("unmapped")]
    total = cover.groupby("sample").pct.sum()
    classes = classified["classes_by_mag"]
    shares = {}
    present = [c for c in (*CLASSES, *H2_GROUPS.values()) if c in CLASSES or any(c in v for v in classes.values())]
    for c in present:
        members = {m for m, v in classes.items() if c in v}
        shares[c] = cover.pct.where(cover.rep.isin(members), 0.).groupby(cover["sample"]).sum()/total.replace(0, np.nan)
    panel = pd.read_csv(data / "sample_evidence.tsv", sep="\t",
                        usecols=["sample", "site", "compartment", "trip_num", *sorted(set(READ_MARKER.values()))])
    table = pd.DataFrame(shares).dropna()
    table = table.loc[table.index.isin(panel["sample"])]       # the 551 evidence-panel samples
    medians = {c: float(table[c].median()) for c in CLASSES}
    reads = panel.set_index("sample")[sorted(set(READ_MARKER.values()))]
    return {"table": table, "panel": panel, "medians": medians, "classes": classes, "reads": reads,
            "evidence_sha256": classified["evidence_sha256"], "ontology_sha256": classified["ontology_sha256"],
            "read_mapping_sha256": digest, "excluded_samples": sorted(bad.tolist())}


def medians() -> dict[str, float]:
    return dict(_load()["medians"])


def samples_of(community: dict) -> list[str]:
    """Resolve {"sample": id} or {"site","compartment","trip"} to replicate sample ids."""
    c = _load()
    if not isinstance(community, dict):
        raise ValueError("community must be an object")
    if "sample" in community and set(community) == {"sample"}:
        ids = [str(community["sample"])]
    elif set(community) == {"site", "compartment", "trip"}:
        p = c["panel"]
        hit = p.loc[p.site.astype(str).eq(str(community["site"])) & p.compartment.eq(community["compartment"])
                    & p.trip_num.astype(str).eq(str(community["trip"])), "sample"]
        ids = sorted(hit.tolist())
        if not ids:
            raise ValueError(f"No samples for visit {community}")
    else:
        raise ValueError("community must be {'sample': id} or {'site':..., 'compartment':..., 'trip':...}")
    missing = [i for i in ids if i not in c["table"].index]
    if missing:
        raise ValueError(f"No usable read-mapping weights (unknown sample or excluded for missing weights): {missing}")
    return ids


def carrier_shares(sample_id: str | None = None, *, community: dict | None = None) -> dict:
    """Mean class shares over the replicate samples of a sample or visit, with provenance."""
    ids = samples_of(community if community is not None else {"sample": sample_id})
    c = _load()
    q = c["table"].loc[ids].mean()
    return {"samples": ids, "shares": {k: float(q[k]) for k in CLASSES},
            "evidence_sha256": c["evidence_sha256"], "ontology_sha256": c["ontology_sha256"],
            "read_mapping_sha256": c["read_mapping_sha256"]}


def inoculate(samples, mag_id: str, share: float, *, mode: str = "gate", base_shares: dict | None = None) -> dict:
    """Constitutive intervention: the community of `samples` plus reference MAG `mag_id` at relative share `share`.

    `samples` is a sample id, a community object (as carrier_shares) or a list of sample ids (mean of their
    shares). The existing community is rescaled by (1 - share) and the MAG adds `share` to every class it is
    entailed to belong to (reasoner memberships via load_classification, never table flags). The TBox and the
    evidence are untouched; the deduction D_K is recomputed for the counterfactual unit, so q and gamma follow
    through the same code path as for an observed sample (gamma(), lifted_consistency()).
    """
    if isinstance(share, bool) or not isinstance(share, (int, float)) or not 0 <= share <= 1:
        raise ValueError("Inoculum share must be a number in [0, 1]")
    c = _load()
    classes = c["classes"]
    if mag_id not in classes:
        raise ValueError(f"Unknown reference MAG {mag_id!r}")
    if isinstance(samples, str):
        base = carrier_shares(samples)
    elif isinstance(samples, dict):
        base = carrier_shares(community=samples)
    else:
        ids = [i for s in samples for i in samples_of({"sample": s})]
        q = c["table"].loc[ids].mean()
        base = {"samples": ids, "shares": {k: float(q[k]) for k in CLASSES}, "evidence_sha256": c["evidence_sha256"],
                "ontology_sha256": c["ontology_sha256"], "read_mapping_sha256": c["read_mapping_sha256"]}
    if base_shares is not None:                 # e.g. the upper end of an unresolved capacity interval
        base = {**base, "shares": dict(base_shares)}
    members = set(classes[mag_id])
    shares = {k: (1 - share) * v + (share if k in members else 0.) for k, v in base["shares"].items()}
    return {"samples": base["samples"], "mag_id": mag_id, "inoculum_share": float(share),
            "mag_classes": sorted(members), "baseline_shares": base["shares"], "shares": shares,
            "gamma": gamma(shares, mode), "baseline_gamma": gamma(base["shares"], mode), "mode": mode,
            "consistency": lifted_consistency(shares),
            "evidence_sha256": base["evidence_sha256"], "ontology_sha256": base["ontology_sha256"],
            "read_mapping_sha256": base["read_mapping_sha256"],
            "kind": "constitutive intervention: K and E unchanged, D_K recomputed for a counterfactual unit"}


def gamma(shares: dict, mode: str) -> dict[str, float]:
    """gamma_h2, gamma_co from class shares under a coupling mode."""
    if mode not in MODES:
        raise ValueError(f"Unknown coupling mode {mode!r}; choose from {list(MODES)}")
    out = {}
    for gas, cls in GAS_CLASS.items():
        if mode == "reference":
            out[gas] = 1.
            continue
        q = shares[cls]
        if not np.isfinite(q) or q < 0:
            raise ValueError(f"Invalid share for {cls}")
        if mode == "gate":
            out[gas] = 1. if q > 0 else 0.
        else:
            med = medians()[cls]
            if med <= 0:
                raise ValueError(f"Median share of {cls} is zero; proportional coupling undefined")
            out[gas] = q/med
    return out


def lifted_consistency(shares: dict | None = None) -> dict:
    """q(sub) <= q(super) for every entailed subsumption; with no argument, over all samples."""
    c = _load()
    checks = {}
    for sub, sup in SUBSUMPTIONS:
        if shares is None:
            checks[f"{sub}<={sup}"] = bool((c["table"][sub] <= c["table"][sup] + TOL).all())
        else:
            checks[f"{sub}<={sup}"] = bool(shares[sub] <= shares[sup] + TOL)
    if shares is None:
        checks.update(membership_consistency(c["classes"]))
    return checks


def membership_consistency(classes: dict | None = None) -> dict:
    """Every MAG entailed in a subclass is entailed in its superclass (reasoner output only)."""
    classes = classes if classes is not None else _load()["classes"]
    return {f"members({sub})subset({sup})": all(sup in v for v in classes.values() if sub in v)
            for sub, sup in SUBSUMPTIONS}


def closed_gates() -> dict:
    """Counts of samples whose H2 / CO gate is closed (zero carrier share)."""
    t = _load()["table"]
    return {"samples": int(len(t)),
            "h2_closed": t.index[t["H2CarrierMAG"] <= 0].tolist(),
            "co_closed": t.index[t["COCarrierMAG"] <= 0].tolist()}


def state_of(q: float, reads: float | None, rule: str = "reads") -> str:
    """Three-valued capacity state of one gated class in one community.

    open: a carrier MAG is entailed (q > 0). closed: no carrier is entailed AND the closure premise holds; under the
    v0.9 rule the premise is asserted only when the read-level marker is measured and zero (rule 'mag_only' is the
    v0.8 closed-world reading of the MAG catalogue). unresolved: no carrier is entailed but reads detect the marker
    (or the read measurement is missing), so absence of entailment is not absence of capacity."""
    if rule not in CLOSURE_RULES:
        raise ValueError(f"Unknown closure rule {rule!r}; choose from {list(CLOSURE_RULES)}")
    if q > 0:
        return "open"
    if rule == "mag_only":
        return "closed"
    return "closed" if reads is not None and np.isfinite(reads) and reads == 0 else "unresolved"


def read_markers(sample_id: str | None = None, *, community: dict | None = None) -> dict[str, float | None]:
    """Mean read-level marker GE over the replicate samples of a sample or visit (None if not measured)."""
    ids = samples_of(community if community is not None else {"sample": sample_id})
    r = _load()["reads"].loc[ids]
    out = {}
    for cls, col in READ_MARKER.items():
        v = r[col].dropna()
        out[cls] = float(v.mean()) if len(v) else None
    return out


@lru_cache(maxsize=None)
def cohort_relation(cls: str) -> dict:
    """Cohort relation between read-level marker GE and the MAG-derived share of `cls`.

    Method: ratio through the origin. For every sample with q > 0 and GE > 0, r_s = q_s / GE_s (mapped-share per
    genome equivalent). The upper bound of the share in a sample whose class is MAG-empty but read-positive is
    q_up = GE_s * Q95(r); the median ratio is reported as the central relation. Distribution-free, one number."""
    c = _load()
    t = c["table"][[cls]].join(c["reads"][READ_MARKER[cls]].rename("ge_value"))
    ok = t.loc[(t[cls] > 0) & (t.ge_value > 0)]
    r = ok[cls] / ok.ge_value
    rho = float(t.dropna()[[cls, "ge_value"]].corr(method="spearman").iloc[0, 1])
    return {"class": cls, "marker": READ_MARKER[cls], "method": "ratio through the origin, upper bound GE x Q95(q/GE)",
            "n": int(len(ok)), "ratio_median": float(r.median()), "ratio_q95": float(r.quantile(.95)),
            "spearman": rho, "interval": "[0, GE x Q95(q/GE)] for the share; gamma interval = gamma(share interval)"}


def resolved_shares(shares: dict, reads: dict, rule: str = "reads") -> dict:
    """{'state': {class: state}, 'low': shares, 'high': shares with unresolved classes at their upper bound}."""
    states, high = {}, dict(shares)
    for cls in READ_MARKER:
        states[cls] = state_of(shares[cls], reads.get(cls), rule)
        if states[cls] == "unresolved":
            ge = reads.get(cls)
            high[cls] = (float(ge) * cohort_relation(cls)["ratio_q95"]) if ge is not None and np.isfinite(ge) else \
                cohort_relation(cls)["ratio_q95"] * float(_load()["reads"][READ_MARKER[cls]].max())
    # keep the upper-end shares a consistent model of the TBox: an unresolved class is capped by its gated superclasses
    # and its (MAG-only) superclasses are lifted to contain it, so q(sub) <= q(super) holds at both ends
    for sub, sup in SUBSUMPTIONS:
        if states.get(sub) == "unresolved" and sup in READ_MARKER:
            high[sub] = min(high[sub], high[sup])
    for _ in range(len(SUBSUMPTIONS)):
        for sub, sup in SUBSUMPTIONS:
            high[sup] = max(high[sup], high[sub])
    return {"state": states, "low": dict(shares), "high": high}


def gamma_interval(sample_id: str | None = None, mode: str = "gate", *, community: dict | None = None,
                   rule: str = "reads") -> dict:
    """{'h2': [lo, hi], 'co': [lo, hi], 'state': {'h2': ..., 'co': ...}} for a sample or visit."""
    s = carrier_shares(sample_id, community=community)
    res = resolved_shares(s["shares"], read_markers(sample_id, community=community), rule)
    lo, hi = gamma(res["low"], mode), gamma(res["high"], mode)
    out = {g: [lo[g], hi[g]] for g in GAS_CLASS}
    out["state"] = {g: res["state"][cls] for g, cls in GAS_CLASS.items()}
    return out


def state_counts(rule: str = "reads") -> dict:
    """Number of samples per capacity state for every gated class."""
    c = _load()
    out = {}
    for cls, col in READ_MARKER.items():
        st = [state_of(q, None if pd.isna(c["reads"].at[i, col]) else float(c["reads"].at[i, col]), rule)
              for i, q in c["table"][cls].items()]
        out[cls] = {k: st.count(k) for k in STATES}
    return out


def states_by_sample(cls: str, state: str, rule: str = "reads") -> list[str]:
    c = _load()
    col = READ_MARKER[cls]
    return [i for i, q in c["table"][cls].items()
            if state_of(q, None if pd.isna(c["reads"].at[i, col]) else float(c["reads"].at[i, col]), rule) == state]


def describe(sample_id: str) -> dict:
    s = carrier_shares(sample_id)
    res = resolved_shares(s["shares"], read_markers(sample_id))
    return {**s, "gamma": {m: gamma(s["shares"], m) for m in MODES}, "medians": medians(),
            "read_markers": read_markers(sample_id), "capacity_state": res["state"],
            "gamma_interval": {k: v for k, v in gamma_interval(sample_id, "gate").items() if k != "state"},
            "consistency": lifted_consistency(s["shares"]),
            "mapping_check": "shares from entailed memberships and CoverM mapped weights"}
