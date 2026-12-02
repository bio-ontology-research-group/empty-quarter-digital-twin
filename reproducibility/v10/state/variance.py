#!/usr/bin/env python3
"""Variance partition of carrier shares and read-level markers (worklist items 41, 45).

Unit: library (all five campaigns; primary mapping product for carrier shares, read screen for markers). Factors:
compartment (3 levels), site (61), campaign (5), as fixed effects in ordinary least squares. Reported per response:
  alone    R^2 of the factor entered first (one-way model), and the same adjusted for its degrees of freedom;
  unique   increase in R^2 when the factor enters last (full additive model minus the model without it);
  full     R^2 of the additive model of all three; residual = 1 - full.
Sensitivity: the same on ranks. The companion ecology study reports for taxonomic composition (PERMANOVA R^2):
site 26.4 %, campaign 4.1 %, compartment 3.2 %.
Output: reviews/v10/state/variance.json
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from common import panel, primary_shares, write_json

FACTORS = ("compartment", "site", "campaign")
RESPONSES = {"h2": "hydrogenase carrier share", "cbb": "CBB carrier share", "h2cbb": "hydrogenase and CBB carrier share",
             "co": "CO carrier share", "total_h2_marker_ge": "hydrogenase markers per genome (reads)",
             "hydB_1l": "group 1l markers per genome (reads)", "coxL_formI": "form-I coxL per genome (reads)"}


def r2(y: np.ndarray, factors: list[pd.Series]) -> tuple[float, int]:
    X = [np.ones(len(y))]
    for f in factors:
        X.append(pd.get_dummies(f, drop_first=True).to_numpy(float))
    X = np.column_stack(X)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    e = y - X @ beta
    rank = np.linalg.matrix_rank(X)
    return float(1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum()), int(rank - 1)


def partition(y: np.ndarray, F: dict) -> dict:
    n = len(y)
    full, dff = r2(y, list(F.values()))
    out = {"full": full, "residual": 1 - full, "full_df": dff}
    for k in FACTORS:
        a, df = r2(y, [F[k]])
        without, _ = r2(y, [F[j] for j in FACTORS if j != k])
        out[k] = {"alone": a, "alone_adjusted": 1 - (1 - a) * (n - 1) / (n - df - 1), "unique": full - without, "df": df}
    out["shared"] = full - sum(out[k]["unique"] for k in FACTORS)
    out["order_alone"] = sorted(FACTORS, key=lambda k: -out[k]["alone"])
    out["order_alone_adjusted"] = sorted(FACTORS, key=lambda k: -out[k]["alone_adjusted"])
    out["order_unique"] = sorted(FACTORS, key=lambda k: -out[k]["unique"])
    return out


def main():
    S = panel()
    q, excluded = primary_shares()
    D = q[["h2", "cbb", "h2cbb", "co"]].join(S[["total_h2_marker_ge", "hydB_1l", "coxL_formI", "site", "compartment", "trip"]])
    res = {"definition": __doc__.split("Output:")[0].strip(), "excluded_libraries": excluded, "responses": {}}
    for col, label in RESPONSES.items():
        d = D[[col, "site", "compartment", "trip"]].dropna()
        F = {"compartment": d.compartment, "site": d.site, "campaign": d.trip.astype(str)}
        y = d[col].to_numpy(float)
        res["responses"][col] = {"label": label, "libraries": int(len(d)), "raw": partition(y, F),
                                 "ranks": partition(d[col].rank().to_numpy(float), F)}
    p = write_json("variance.json", res)
    print(p)


if __name__ == "__main__":
    main()
