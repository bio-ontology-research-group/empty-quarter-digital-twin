#!/usr/bin/env python3
"""Campaign hold-out with an explicit update cycle.

Twin_k is built only from what was known after campaign k: the catalogue C_k (species with at least one bin recovered
in campaigns 1..k), the class memberships of those genomes, and the libraries of campaigns 1..k mapped to C_k.
Its biological state is, for every site x compartment, a shrunken estimate of each endpoint (carrier shares of the
hydrogenase, CBB, hydrogenase-plus-CBB and CO classes; mapped read share) with a predictive distribution for the next
visit. Twin_3 predicts campaign 4; the twin is updated with campaign 4 (catalogue and state) and predicts campaign 5;
the frozen Twin_3 predicts campaign 5 as well, and both are scored against the same observations.

Usage: holdout_twin.py MODE MAPDIR OUT   MODE = remap (MAPDIR/C{3,4,5}/<sample>.tsv from map_chunk.sbatch)
                                               | restrict (existing full-catalogue table, columns restricted)"""
import sys, json, gzip, itertools
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; HERE = Path(__file__).resolve().parent
MODE, MAPDIR, OUT = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]); OUT.mkdir(parents=True, exist_ok=True)
MINCOV = float(sys.argv[4]) if len(sys.argv) > 4 else 0.10
mag = pd.read_csv(ROOT/'data/v03/mag_evidence.tsv', sep='\t').set_index('rep')
CLASSES = {'h2': 'h2_carrier_union', 'cbb': 'cbb_all_steps_detected', 'h2cbb': 'h2_cbb_all_steps', 'co': 'co_form1'}
S = pd.read_csv(ROOT/'data/v03/sample_evidence.tsv', sep='\t').set_index('sample')
S = S[S.trip_num.notna() & S.site.notna()]; S['trip'] = S.trip_num.astype(int); S['site'] = S.site.astype(str)
sp = pd.read_csv(HERE/'holdout/species_first_campaign.tsv', sep='\t').set_index('rep')
CAT = {k: set(sp.index[sp.first_campaign_with_bin <= k]) for k in (3, 4, 5)}
CAT_STRICT = {k: set(sp.index[sp.rep_campaign <= k]) for k in (3, 4, 5)}

def load_weights(k, strict=False):
    """sample -> Series(rep -> weight, percent of reads) under catalogue C_k."""
    cat = (CAT_STRICT if strict else CAT)[k]; W = {}
    if MODE == 'restrict' or strict:
        if MODE == 'restrict':
            L = pd.read_csv(ROOT/'data/sources/coverm_rep_abundance_long.tsv.gz', sep='\t', names=['sample', 'rep', 'pct'])
            L = L[L.rep.isin(cat) & L['sample'].isin(S.index)]
            for s, d in L.groupby('sample'): W[s] = d.set_index('rep').pct
        else:  # strict variant from the remap to C_k with the later-derived representatives removed
            for s, w in load_weights(k).items(): W[s] = w[w.index.isin(cat)]
        return W
    for f in sorted((MAPDIR/f'C{k}').glob('*.tsv')):
        d = pd.read_csv(f, sep='\t', comment='#'); d.columns = ['rep', 'ra', 'count', 'cov']
        d = d[d.rep != 'unmapped']; d = d[(d['cov'] >= MINCOV) & (d.ra > 0)]
        if f.stem in S.index: W[f.stem] = d.set_index('rep').ra
    return W

def endpoints(W, k):
    rows = {}
    for s, w in W.items():
        tot = w.sum()
        if not tot > 0: continue
        r = {'mapped': float(tot)}
        for n, col in CLASSES.items(): r[n] = float(100 * w[mag.loc[w.index, col].astype(bool).values].sum() / tot)
        rows[s] = r
    E = pd.DataFrame(rows).T; E['co_open'] = (E.co > 0).astype(float)
    return E.join(S[['site', 'compartment', 'trip', 'lat', 'lon', 'collection_date']])

def visits(E):
    v = E.groupby(['site', 'compartment', 'trip'], as_index=False).agg(**{c: (c, 'mean') for c in ['mapped', 'h2', 'cbb', 'h2cbb', 'co', 'co_open']}, n=('h2', 'size'))
    return v
EPS = 0.05
def tr(x): x = np.clip(np.asarray(x, float), EPS, 100 - EPS); return np.log(x / (100 - x))
def inv(z): return 100 / (1 + np.exp(-np.asarray(z, float)))

def fit_state(train, col):
    """One-way random effects per compartment on the logit scale, plus a between-campaign variance."""
    st = {}
    for c, d in train.groupby('compartment'):
        z = pd.Series(tr(d[col]), index=d.index); mu = z.mean()
        g = z.groupby(d.site); n = g.size(); m = g.mean()
        within = ((z - d.site.map(m)) ** 2).sum() / max(1, len(z) - len(m)) if len(z) > len(m) else z.var()
        n0 = (len(z) - (n ** 2).sum() / len(z)) / max(1, len(m) - 1)
        between = max(0., (((m - mu) ** 2) * n).sum() / max(1, len(m) - 1) - within) / max(n0, 1e-9)
        camp = z.groupby(d.trip).mean(); omega = max(0., camp.var() - within / max(1., z.groupby(d.trip).size().mean())) if len(camp) > 1 else 0.
        st[c] = dict(mu=float(mu), within=float(within), between=float(between), omega=float(omega), site_mean=m.to_dict(), site_n=n.to_dict())
    return st
def predict_state(st, target):
    mu, sd = [], []
    for _, r in target.iterrows():
        s = st.get(r.compartment)
        if s is None: mu.append(np.nan); sd.append(np.nan); continue
        n = s['site_n'].get(r.site, 0)
        if n and s['between'] > 0:
            sh = s['between'] / (s['between'] + s['within'] / n); m = s['mu'] + sh * (s['site_mean'][r.site] - s['mu']); pv = s['between'] * (1 - sh)
        else: m = s['mu']; pv = s['between']
        mu.append(m); sd.append(np.sqrt(pv + s['within'] + s['omega']))
    return np.array(mu), np.array(sd)
def baselines(train, target, col):
    cm = train.groupby('compartment')[col].mean(); last = train.sort_values('trip').groupby(['site', 'compartment'])[col].last()
    comp = target.compartment.map(cm).to_numpy()
    pers = np.array([last.get((r.site, r.compartment), np.nan) for _, r in target.iterrows()]); pers = np.where(np.isnan(pers), comp, pers)
    return comp, pers
def score(obs, pred):
    e = np.asarray(pred, float) - np.asarray(obs, float); ok = np.isfinite(e); e = e[ok]
    return dict(n=int(ok.sum()), rmse=float(np.sqrt((e ** 2).mean())), mae=float(np.abs(e).mean()), bias=float(e.mean()))
def site_boot(target, obs, pa, pb, B=2000, seed=1):
    """site-bootstrap interval of RMSE(a) - RMSE(b)"""
    rng = np.random.default_rng(seed); sites = target.site.unique(); idx = {s: np.where(target.site.values == s)[0] for s in sites}; out = []
    for _ in range(B):
        i = np.concatenate([idx[s] for s in rng.choice(sites, len(sites))])
        out.append(np.sqrt(((pa[i] - obs[i]) ** 2).mean()) - np.sqrt(((pb[i] - obs[i]) ** 2).mean()))
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]

W = {k: load_weights(k) for k in (3, 4, 5)}; E = {k: endpoints(W[k], k) for k in (3, 4, 5)}; V = {k: visits(E[k]) for k in (3, 4, 5)}
res = {'mode': MODE, 'min_covered_fraction': MINCOV if MODE == 'remap' else None, 'catalogue': {}, 'forecast': [], 'update_value': [], 'gates': {}, 'state': {}}
for k in (3, 4, 5):
    c = CAT[k]; m = mag.loc[list(c)]
    res['catalogue'][f'C{k}'] = dict(species=len(c), representative_from_later_campaign=int(len(c - CAT_STRICT[k])), **{n: int(m[col].astype(bool).sum()) for n, col in CLASSES.items()},
                                     dual=int(m['dual_h2_co_cbb_all_steps'].astype(bool).sum()),
                                     **{f'mapped_median_trip{t}': float(E[k][E[k].trip == t].mapped.median()) for t in (1, 2, 3, 4, 5)}, libraries=int(len(E[k])))
COLS = ['h2', 'cbb', 'h2cbb', 'co', 'mapped']
def run(train_k, train_trips, test_trip, target_k, label):
    """state from catalogue C_train_k and campaigns train_trips; predict campaign test_trip; score against observation under C_target_k"""
    tv = V[train_k][V[train_k].trip.isin(train_trips)]; tg = V[target_k][V[target_k].trip == test_trip].reset_index(drop=True); out = {}
    for col in COLS:
        st = fit_state(tv, col); mu, sd = predict_state(st, tg); pred = inv(mu); lo, hi = inv(mu - 1.645 * sd), inv(mu + 1.645 * sd)
        comp, pers = baselines(tv, tg, col); obs = tg[col].to_numpy()
        r = dict(label=label, endpoint=col, train_catalogue=train_k, train_campaigns=list(train_trips), test_campaign=test_trip, target_catalogue=target_k,
                 twin=score(obs, pred), compartment_mean=score(obs, comp), persistence=score(obs, pers), coverage90=float(((obs >= lo) & (obs <= hi)).mean()),
                 twin_minus_compartment_ci=site_boot(tg, obs, pred, comp), twin_minus_persistence_ci=site_boot(tg, obs, pred, pers),
                 observed_mean=float(obs.mean()), campaign_sd_logit={c: float(np.sqrt(s['omega'])) for c, s in st.items()})
        res['forecast'].append(r); out[col] = (tg, obs, pred)
    # CO gate: probability that a visit has an open gate
    st = tv.groupby('compartment').co_open.mean(); p = tg.compartment.map(st).to_numpy(); o = (tg.co_open > 0).astype(float).to_numpy()
    res['forecast'].append(dict(label=label, endpoint='co_gate_open', train_catalogue=train_k, test_campaign=test_trip, target_catalogue=target_k,
                                brier=float(((p - o) ** 2).mean()), observed_open_share=float(o.mean()), predicted_open_share=float(p.mean()), n=int(len(o))))
    return out
a = run(3, (1, 2, 3), 4, 3, 'twin3_predicts_4_own_terms'); run(3, (1, 2, 3), 4, 5, 'twin3_predicts_4_full_evidence')
b = run(4, (1, 2, 3, 4), 5, 4, 'twin4_predicts_5_own_terms')
def run_method(label='updated_twin4_protocol_term_predicts_5'):
    """Update that treats campaign 4 as the first campaign of the automated extraction protocol: site states from
    campaigns 1-4 after removing, per compartment, the mean logit shift of campaign 4 against the state of campaigns
    1-3; the shift is added back for campaign 5 (same protocol). The shift is protocol and time together."""
    tv3 = V[4][V[4].trip.isin((1, 2, 3))]; t4 = V[4][V[4].trip == 4].reset_index(drop=True); tg = V[5][V[5].trip == 5].reset_index(drop=True); out = {}
    for col in COLS:
        st3 = fit_state(tv3, col); mu4, _ = predict_state(st3, t4); r4 = pd.Series(tr(t4[col]) - mu4); shift = r4.groupby(t4.compartment.values).mean()
        adj = V[4][V[4].trip.isin((1, 2, 3, 4))].copy(); z = tr(adj[col]) - np.where(adj.trip == 4, adj.compartment.map(shift), 0.); adj[col] = inv(z)
        st = fit_state(adj, col); mu, sd = predict_state(st, tg); mu = mu + tg.compartment.map(shift).to_numpy(); pred = inv(mu); obs = tg[col].to_numpy()
        lo, hi = inv(mu - 1.645 * sd), inv(mu + 1.645 * sd); last = t4.groupby('compartment')[col].mean(); lastp = tg.compartment.map(last).to_numpy()
        res['forecast'].append(dict(label=label, endpoint=col, train_catalogue=4, train_campaigns=[1, 2, 3, 4], test_campaign=5, target_catalogue=5, twin=score(obs, pred),
                                    last_campaign_compartment_mean=score(obs, lastp), coverage90=float(((obs >= lo) & (obs <= hi)).mean()), observed_mean=float(obs.mean()),
                                    protocol_shift_logit={c: float(v) for c, v in shift.items()}, twin_minus_last_campaign_ci=site_boot(tg, obs, pred, lastp)))
        out[col] = (tg, obs, pred)
    return out
f = run(3, (1, 2, 3), 5, 5, 'frozen_twin3_predicts_5'); m = run_method(); c = run(4, (1, 2, 3), 5, 5, 'catalogue_update_only_predicts_5'); u = run(4, (1, 2, 3, 4), 5, 5, 'updated_twin4_predicts_5')
for col in COLS:
    tg, obs, pf = f[col]; pu = u[col][2]; pc = c[col][2]
    res['update_value'].append(dict(endpoint=col, n=int(len(obs)), rmse_frozen=score(obs, pf)['rmse'], rmse_catalogue_update_only=score(obs, pc)['rmse'], rmse_updated=score(obs, pu)['rmse'], rmse_updated_protocol_term=score(obs, m[col][2])['rmse'], bias_updated_protocol_term=score(obs, m[col][2])['bias'], protocol_minus_frozen_ci=site_boot(tg, obs, m[col][2], pf),
                                    bias_frozen=score(obs, pf)['bias'], bias_updated=score(obs, pu)['bias'], updated_minus_frozen_ci=site_boot(tg, obs, pu, pf)))
# what the update changes for the libraries of the new campaign
for new, old in ((4, 3), (5, 4)):
    a_, b_ = E[old][E[old].trip == new], E[new][E[new].trip == new]; j = a_.index.intersection(b_.index); full = E[5].loc[E[5].index.intersection(j)]
    res['gates'][f'campaign{new}_C{old}_to_C{new}'] = dict(libraries=int(len(j)), co_closed_before=int((a_.loc[j].co_open == 0).sum()), co_closed_after=int((b_.loc[j].co_open == 0).sum()),
        opened_by_update=int(((a_.loc[j].co_open == 0) & (b_.loc[j].co_open > 0)).sum()), co_closed_full_evidence=int((full.co_open == 0).sum()),
        h2cbb_zero_before=int((a_.loc[j].h2cbb == 0).sum()), h2cbb_zero_after=int((b_.loc[j].h2cbb == 0).sum()),
        mapped_median_before=float(a_.loc[j].mapped.median()), mapped_median_after=float(b_.loc[j].mapped.median()),
        **{f'{c_}_median_change_pp': float((b_.loc[j, c_] - a_.loc[j, c_]).median()) for c_ in ('h2', 'cbb', 'h2cbb', 'co')},
        **{f'{c_}_spearman': float(a_.loc[j, c_].corr(b_.loc[j, c_], method='spearman')) for c_ in ('h2', 'cbb', 'h2cbb', 'co')})
# compartment contrast learned from campaigns 1-3 and observed in the held-out campaigns (paired within visit)
def paired(Vk, trips, col, a_='Deep', b_='PlantRoot'):
    p = Vk[Vk.trip.isin(trips)].pivot_table(index=['site', 'trip'], columns='compartment', values=col); d = (p[a_] - p[b_]).dropna()
    rng = np.random.default_rng(2); sites = d.index.get_level_values(0).unique(); bs = [np.mean(np.concatenate([d.xs(s, level=0).values for s in rng.choice(sites, len(sites))])) for _ in range(2000)]
    return dict(n=int(len(d)), estimate=float(d.mean()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))
for col in ('cbb', 'h2', 'h2cbb'):
    res['state'][f'deep_minus_root_{col}'] = {'twin3_campaigns_1_3': paired(V[3], (1, 2, 3), col), 'campaign4_under_C3': paired(V[3], (4,), col), 'campaign4_under_C4': paired(V[4], (4,), col),
                                             'campaign5_under_C4': paired(V[4], (5,), col), 'campaign5_under_C5': paired(V[5], (5,), col), 'all_under_C5': paired(V[5], (1, 2, 3, 4, 5), col)}
if MODE == 'remap':  # sensitivity: representatives that derive from a later campaign removed
    for k in (3, 4):
        Es = endpoints(load_weights(k, strict=True), k); j = Es.index.intersection(E[k].index)
        res['catalogue'][f'C{k}_strict'] = dict(species=len(CAT_STRICT[k]), **{f'{c_}_spearman_with_C{k}': float(Es.loc[j, c_].corr(E[k].loc[j, c_], method='spearman')) for c_ in COLS},
                                                **{f'{c_}_median_abs_diff_pp': float((Es.loc[j, c_] - E[k].loc[j, c_]).abs().median()) for c_ in COLS})
(OUT/'holdout_summary.json').write_text(json.dumps(res, indent=1) + '\n')
for k in (3, 4, 5): E[k].to_csv(OUT/f'library_endpoints_C{k}.tsv', sep='\t', float_format='%.6g')
F = pd.json_normalize(res['forecast']); F.to_csv(OUT/'forecast_scores.tsv', sep='\t', index=False, float_format='%.4g')
print(F[F.endpoint != 'co_gate_open'][['label', 'endpoint', 'twin.n', 'twin.rmse', 'compartment_mean.rmse', 'persistence.rmse', 'twin.bias', 'coverage90']].round(3).to_string(index=False))
print(pd.DataFrame(res['update_value']).round(3).to_string(index=False)); print(json.dumps(res['catalogue'], indent=1)); print(json.dumps(res['gates'], indent=1)); print(json.dumps(res['state']['deep_minus_root_cbb'], indent=1))
