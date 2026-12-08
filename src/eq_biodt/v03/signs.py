"""Sign calculus on the causal graph of the twin.

The graph of `theory.graph()` is a causal knowledge graph in the sense of the companion theory: definition arrows
(zones constitutive and deduced) hold in every regime, mechanism arrows (zone causal) are removed for a variable that
a regime sets. Unrolled over time the graph is acyclic, so the steady-state sign calculus reduces to four rules:
(Src) a changed source has its own sign, (Unr) a variable that no changed source reaches does not change,
(Phi-sign) and (M-sign) a variable takes the combination of sign(edge) x sign(parent) over its parents. The
combination of opposite signs is undetermined, and the calculus abstains.

Each edge carries the sign of the partial derivative of the child's equation with respect to the parent on the
admitted domain: "+", "-", or "?" where the equation is not monotone in that parent. A derived "+" or "-" therefore
holds for every parameter value and every forcing in the domain; "0" states that the output is not reached.
"""
from __future__ import annotations

from functools import lru_cache

from . import theory

PLUS, MINUS, ZERO, UNKNOWN = "+", "-", "0", "?"

# Energy ledger nodes that extend the slice graph of theory.py (energy.py): maintenance power per cell is an assumed
# Arrhenius mechanism of temperature; the supportable population is defined as captured power over maintenance power.
EXTRA_NODES = {
    "m_cell": {"label": "Maintenance power per cell", "zone": "causal", "parents": ["T"]},
    "N_star": {"label": "Supportable population", "zone": "constitutive", "parents": ["P_cap", "m_cell"]},
}

# Dependencies of process.gas_exchange that the slice graph does not draw: the shared oxygen demand is computed from
# the potential fluxes of both gases, so the concentration of one gas enters the uptake of the other.
EXTRA_EDGES = [("C_h2", "J_co"), ("C_co", "J_h2")]

# (parent, child) -> sign of d child / d parent. Every edge of the graph between variables has an entry.
EDGE_SIGNS = {
    # water storage W_{t+1} = clip(W_t + I - drainage - evaporation, 0, W_max); lag edge W -> W is "+"
    ("I", "W"): PLUS, ("Evap", "W"): MINUS, ("W_max", "W"): PLUS, ("phi", "W"): PLUS, ("L", "W"): UNKNOWN,
    ("drain_par", "W"): UNKNOWN, ("W", "W"): PLUS,
    # salt inventory N_{t+1} = N_t + I c - leached salt
    ("I", "N"): UNKNOWN, ("c", "N"): PLUS, ("W", "N"): UNKNOWN, ("drain_par", "N"): UNKNOWN, ("N", "N"): PLUS,
    # definitions
    ("L", "W_max"): PLUS, ("phi", "W_max"): PLUS, ("W", "theta"): PLUS, ("L", "theta"): MINUS,
    ("psi_m", "psi"): PLUS, ("psi_o", "psi"): PLUS,
    # psi_m = psi_e (theta/phi)^(-b), psi_e < 0, theta <= phi
    ("theta", "psi_m"): PLUS, ("phi", "psi_m"): MINUS, ("psi_e", "psi_m"): PLUS, ("b", "psi_m"): MINUS,
    # psi_o = -2 varphi (N/W) R T
    ("N", "psi_o"): MINUS, ("W", "psi_o"): PLUS, ("T", "psi_o"): MINUS, ("osm_par", "psi_o"): MINUS,
    # D_g = D_0 (phi - theta)^(10/3) / phi^2: increasing in phi because 10 phi > 6 (phi - theta)
    ("D0", "D_h2"): PLUS, ("phi", "D_h2"): PLUS, ("theta", "D_h2"): MINUS,
    ("D0", "D_co"): PLUS, ("phi", "D_co"): PLUS, ("theta", "D_co"): MINUS,
    ("psi", "A"): PLUS, ("act_par", "A"): UNKNOWN,
    # k_g = k_ref gamma A Q10^((T - T_ref)/10) / (1 + exp(...)): rises below and falls above the thermal optimum
    ("k_ref", "k_h2"): PLUS, ("gamma_h2", "k_h2"): PLUS, ("A", "k_h2"): PLUS, ("Q10", "k_h2"): UNKNOWN, ("T", "k_h2"): UNKNOWN,
    ("k_ref", "k_co"): PLUS, ("gamma_co", "k_co"): PLUS, ("A", "k_co"): PLUS, ("Q10", "k_co"): UNKNOWN, ("T", "k_co"): UNKNOWN,
    # J_g = C sqrt(D k) tanh(L sqrt(k/D)) increases in C, D, k and L; the oxygen limit scales both gases by
    # min(1, S_O2 / demand), so the other gas enters with "-"
    ("C_h2", "J_h2"): PLUS, ("D_h2", "J_h2"): PLUS, ("k_h2", "J_h2"): PLUS, ("L", "J_h2"): PLUS, ("O2", "J_h2"): PLUS,
    ("D_co", "J_h2"): MINUS, ("k_co", "J_h2"): MINUS, ("C_co", "J_h2"): MINUS,
    ("C_co", "J_co"): PLUS, ("D_co", "J_co"): PLUS, ("k_co", "J_co"): PLUS, ("L", "J_co"): PLUS, ("O2", "J_co"): PLUS,
    ("D_h2", "J_co"): MINUS, ("k_h2", "J_co"): MINUS, ("C_h2", "J_co"): MINUS,
    ("J_h2", "P"): PLUS, ("J_co", "P"): PLUS, ("P", "P_cap"): PLUS, ("capture", "P_cap"): PLUS,
    ("T", "m_cell"): PLUS, ("P_cap", "N_star"): PLUS, ("m_cell", "N_star"): MINUS,
    # deduction: shares and community factors are functions of the ontology and the evidence
    ("K", "D_K"): UNKNOWN, ("E", "D_K"): UNKNOWN, ("D_K", "q_h2"): UNKNOWN, ("E", "q_h2"): UNKNOWN,
    ("D_K", "q_co"): UNKNOWN, ("E", "q_co"): UNKNOWN, ("q_h2", "gamma_h2"): PLUS, ("q_co", "gamma_co"): PLUS,
    ("C_a", "C_h2"): PLUS, ("C_a", "C_co"): PLUS,
}

OUTPUTS = {"J_h2": "Hydrogen uptake", "P": "Chemical power", "N_star": "Supportable population",
           "m_cell": "Maintenance power per cell"}

# The canonical actions of the management questions as changes of manipulable inputs. A redistribution of rain
# raises the water input on some days and lowers it on others, so its source sign is undetermined.
ACTIONS = {
    "Four equal showers vs one event": {"I": UNKNOWN},
    "Daily drizzle vs one event": {"I": UNKNOWN},
    "Irrigation every 10 d vs reference": {"I": PLUS},
    "+5 % rain": {"I": PLUS},
    "Daily irrigation, 8 dS/m": {"I": PLUS, "c": PLUS},
    "+4 °C air with faster drying": {"T": PLUS, "Evap": PLUS},
    "+10 °C soil, fixed evaporation": {"T": PLUS},
    "Full mulch": {"Evap": MINUS},
    "Full shade net": {"T": MINUS},
    "Full panel cover": {"T": MINUS, "Evap": MINUS, "I": PLUS},
    "50 vehicle passes": {"phi": MINUS},
    "5 % w/w": {"phi": PLUS},
    "Twice background H2": {"C_h2": PLUS},
}


def times(a: str, b: str) -> str:
    if ZERO in (a, b):
        return ZERO
    if UNKNOWN in (a, b):
        return UNKNOWN
    return PLUS if a == b else MINUS


def plus(a: str, b: str) -> str:
    if a == ZERO:
        return b
    if b == ZERO:
        return a
    return a if a == b else UNKNOWN


@lru_cache(maxsize=1)
def signed_graph() -> dict:
    """Nodes with zone and signed parent edges; lag edges are included as parents of the next time slice."""
    g = theory.graph()
    nodes = {n["id"]: {"zone": n["zone"], "manipulable": n["manipulable"], "parents": []} for n in g["nodes"]}
    for k, v in EXTRA_NODES.items():
        nodes[k] = {"zone": v["zone"], "manipulable": False, "parents": []}
    pairs = [(e["source"], e["target"]) for e in g["edges"]] + list(EXTRA_EDGES)
    pairs += [(p, k) for k, v in EXTRA_NODES.items() for p in v["parents"]]
    missing = sorted(set(pairs) - set(EDGE_SIGNS))
    if missing:
        raise ValueError(f"Edges without a sign: {missing}")
    for p, c in pairs:
        nodes[c]["parents"].append((p, EDGE_SIGNS[(p, c)]))
    return nodes


# Contexts whose entailed values make edges inert (deductive value closure, identification.py). With a salt inventory
# of zero and salt-free water the definition psi_o = -2 varphi (N/W) R T entails psi_o = 0 in every regime that leaves
# c and N alone. With an oxygen supply above the demand of both gases the limiting factor is one and each uptake is
# independent of the other gas.
CONTEXTS = ("zero_salt", "oxygen_sufficient")
CROSS_GAS = {("D_co", "J_h2"), ("k_co", "J_h2"), ("C_co", "J_h2"), ("D_h2", "J_co"), ("k_h2", "J_co"), ("C_h2", "J_co")}


def _inert(parent: str, child: str, sources: dict, context: tuple) -> bool:
    if "zero_salt" in context and not {"c", "N"} & set(sources) and child in ("N", "psi_o"):
        return True
    return "oxygen_sufficient" in context and (parent, child) in CROSS_GAS


def derive(sources: dict[str, str], context: tuple = ()) -> dict[str, str]:
    """Sign of the response of every node to a regime that changes `sources` (node -> sign of its change)."""
    unknown = set(context) - set(CONTEXTS)
    if unknown:
        raise ValueError(f"Unknown context: {sorted(unknown)}")
    nodes = {n: {**rec, "parents": [(p, e) for p, e in rec["parents"] if not _inert(p, n, sources, context)]}
             for n, rec in signed_graph().items()}
    for s in sources:
        if not nodes[s]["manipulable"]:
            raise ValueError(f"{s} is not a manipulable input or state; a regime cannot set it")
    sign = {n: ZERO for n in nodes}
    sign.update(sources)
    for _ in range(len(nodes) + 1):                      # fixed point; lag edges make W and N depend on themselves
        changed = False
        for n, rec in nodes.items():
            if n in sources:                             # mechanism arrows into a set variable are removed
                continue
            s = ZERO
            for p, e in rec["parents"]:
                s = plus(s, times(e, sign[p]))
            if s != sign[n]:
                sign[n], changed = s, True
        if not changed:
            return sign
    raise RuntimeError("Sign derivation did not reach a fixed point")


def opposed_routes(sources: dict[str, str], output: str, context: tuple = ()) -> list[str]:
    """Parents of the nearest undetermined ancestor of `output` whose contributions have opposite or unknown sign."""
    sign = derive(sources, context)
    nodes = {n: {**rec, "parents": [(p, e) for p, e in rec["parents"] if not _inert(p, n, sources, context)]}
             for n, rec in signed_graph().items()}
    node = output
    while True:
        deeper = [p for p, e in nodes[node]["parents"] if sign[p] == UNKNOWN and p not in sources and p != node]
        contrib = {p: times(e, sign[p]) for p, e in nodes[node]["parents"] if p != node}
        if {PLUS, MINUS} <= set(contrib.values()) or not deeper:
            return sorted(f"{p}:{s}" for p, s in contrib.items() if s != ZERO)
        node = deeper[0]


def judgments(context: tuple = ()) -> list[dict]:
    rows = []
    for action, sources in ACTIONS.items():
        sign = derive(sources, context)
        for out, label in OUTPUTS.items():
            rows.append({"action": action, "sources": dict(sources), "output": out, "output_label": label,
                         "sign": sign[out],
                         "opposed": opposed_routes(sources, out, context) if sign[out] == UNKNOWN else []})
    return rows
