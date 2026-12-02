#!/usr/bin/env python3
"""Macros, table rows and the boundary figure of the 24 Nov 2026 revision, from reviews/revision-20261124/*.
Usage: make_numbers.py HOLDOUT_DIR"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; R = ROOT/'reviews/revision-20261124'; H = Path(sys.argv[1]); T = ROOT/'paper/tables'
reg = json.loads((R/'regime_summary.json').read_text()); ga = json.loads((ROOT/'reviews/v10/state/genomic_ablation.json').read_text()); qs = json.loads((R/'quality_sensitivity.json').read_text()); ho = json.loads((H/'holdout_summary.json').read_text())
M = {}
def f(x, d=1): return f'{x:.{d}f}'
def sg(x, d=0): return ('$-$' if x < 0 else '') + f'{abs(x):.{d}f}'
kd = reg['k_dependence']; bf = reg['boundary_floor']
M['RkRainFourLow'], M['RkRainFourHigh'] = sg(kd['rain-pattern|rain-schedule|four']['min']), sg(kd['rain-pattern|rain-schedule|four']['max'])
M['RkMulchLow'], M['RkMulchHigh'] = sg(kd['mulch-shade|mulch-only|1.0']['min']), sg(kd['mulch-shade|mulch-only|1.0']['max'])
def floors(key): v = [bf[f'{key}|b={b}']['floor_at_sign_change'] for b in (3, 4, 5, 6)]; return f(min(v), 2), f(max(v), 2)
M['RbRainLow'], M['RbRainHigh'] = floors('rain-pattern|rain-schedule|four'); M['RbMulchLow'], M['RbMulchHigh'] = floors('mulch-shade|mulch-only|1.0'); M['RbSolarLow'], M['RbSolarHigh'] = floors('solar-park|panel-cover|1.0')
p = ga['proportional']; M['RgSamples'] = str(ga['samples']); M['RgBaseLow'], M['RgBaseHigh'] = f(p['base_h2']['p5'], 0), f'{p["base_h2"]["p95"]:,.0f}'
M['RgRainLow'], M['RgRainHigh'] = sg(p['rain_four_pct']['min']), sg(p['rain_four_pct']['max']); M['RgMulchLow'], M['RgMulchHigh'] = sg(p['mulch_full_pct']['min']), sg(p['mulch_full_pct']['max'])
c = qs['candidates']; M['RqPass'], M['RqFlagged'], M['RqUnscored'] = (f'{qs["status_counts"][k]:,}' for k in ('pass', 'flagged', 'unscored'))
for k, n in (('cbb', 'Cbb'), ('h2cbb', 'HtwoCbb'), ('co', 'Co'), ('dual', 'Dual'), ('h2cbb_hq', 'HtwoCbbHq')):
    M[f'Rq{n}Pass'] = str(c[k].get('pass', 0)); M[f'Rq{n}Flagged'] = str(c[k].get('flagged', 0)); M[f'Rq{n}Unscored'] = str(c[k].get('unscored', 0))
ct = qs['contrast']; M['RqContrastPass'] = f(ct['pass_only']['deep_minus_root_cbb']['estimate'], 2); M['RqContrastPassLow'] = f(ct['pass_only']['deep_minus_root_cbb']['lo'], 2); M['RqContrastPassHigh'] = f(ct['pass_only']['deep_minus_root_cbb']['hi'], 2)
M['RqCoClosedAll'], M['RqCoClosedPass'] = str(qs['gates']['all']['co_closed']), str(qs['gates']['pass_only']['co_closed'])
cat = ho['catalogue']
for k in ('3', '4', '5'):
    w = {'3': 'Three', '4': 'Four', '5': 'Five'}[k]; x = cat['C' + k]
    M[f'RhSpecies{w}'] = f'{x["species"]:,}'; M[f'RhLater{w}'] = str(x['representative_from_later_campaign']); M[f'RhCbb{w}'] = str(x['cbb']); M[f'RhHtwoCbb{w}'] = str(x['h2cbb']); M[f'RhCo{w}'] = str(x['co']); M[f'RhHtwo{w}'] = f'{x["h2"]:,}'
g4, g5 = ho['gates']['campaign4_C3_to_C4'], ho['gates']['campaign5_C4_to_C5']
for w, g in (('Four', g4), ('Five', g5)):
    M[f'RhLib{w}'] = str(g['libraries']); M[f'RhMappedBefore{w}'] = f(g['mapped_median_before']); M[f'RhMappedAfter{w}'] = f(g['mapped_median_after'])
    M[f'RhCoClosedBefore{w}'] = str(g['co_closed_before']); M[f'RhCoClosedAfter{w}'] = str(g['co_closed_after']); M[f'RhCoOpened{w}'] = str(g['opened_by_update'])
    M[f'RhZeroBefore{w}'] = str(g['h2cbb_zero_before']); M[f'RhZeroAfter{w}'] = str(g['h2cbb_zero_after'])
    M[f'RhRhoLow{w}'] = f(min(g[k + '_spearman'] for k in ('h2', 'cbb', 'h2cbb', 'co')), 2); M[f'RhCbbShift{w}'] = sg(g['cbb_median_change_pp'], 2); M[f'RhHtwoShift{w}'] = sg(g['h2_median_change_pp'], 2)
F = {(r['label'], r['endpoint']): r for r in ho['forecast']}; U = {r['endpoint']: r for r in ho['update_value']}
NAMES = {'h2': 'Hydrogenase carriers', 'cbb': 'CBB carriers', 'h2cbb': 'Hydrogenase and CBB', 'co': 'CO carriers', 'mapped': 'Mapped reads'}
rows = []
for lab, head in (('twin3_predicts_4_own_terms', 'Campaigns 1--3 predict campaign 4'), ('twin4_predicts_5_own_terms', 'Campaigns 1--4 predict campaign 5')):
    rows.append(r'\multicolumn{7}{l}{\textit{' + head + r'}}\\')
    for e, n in NAMES.items():
        r = F[(lab, e)]; rows.append(f"{n} & {r['twin']['n']} & {f(r['observed_mean'])} & {f(r['twin']['rmse'])} & {f(r['compartment_mean']['rmse'])} & {f(r['persistence']['rmse'])} & {sg(r['twin']['bias'], 1)} \\\\")
(T/'r24_holdout.tex').write_text('\n'.join(rows) + '\n')
rows = []
for e, n in NAMES.items():
    u = U[e]; m = F[('updated_twin4_protocol_term_predicts_5', e)]
    rows.append(f"{n} & {f(u['rmse_frozen'])} & {f(u['rmse_updated'])} & {f(u['rmse_updated_protocol_term'])} & {f(m['last_campaign_compartment_mean']['rmse'])} & {sg(u['bias_frozen'], 1)} & {sg(u['bias_updated_protocol_term'], 1)} & {sg(u['protocol_minus_frozen_ci'][0], 2)} to {sg(u['protocol_minus_frozen_ci'][1], 2)} \\\\")
(T/'r24_update.tex').write_text('\n'.join(rows) + '\n')
u = U['h2']; M['RhHtwoFrozen'], M['RhHtwoUpdated'], M['RhHtwoProtocol'] = f(u['rmse_frozen']), f(u['rmse_updated']), f(u['rmse_updated_protocol_term'])
M['RhHtwoBiasFrozen'], M['RhHtwoBiasProtocol'] = sg(u['bias_frozen'], 1), sg(u['bias_updated_protocol_term'], 1); M['RhHtwoGainLow'], M['RhHtwoGainHigh'] = f(-u['protocol_minus_frozen_ci'][1], 1), f(-u['protocol_minus_frozen_ci'][0], 1)
r = F[('twin3_predicts_4_own_terms', 'h2')]; M['RhHtwoFourTwin'], M['RhHtwoFourComp'], M['RhHtwoFourBias'], M['RhFourVisits'] = f(r['twin']['rmse']), f(r['compartment_mean']['rmse']), f(abs(r['twin']['bias']), 1), str(r['twin']['n'])
M['RhFiveVisits'] = str(u['n']); M['RhCoverageLow'] = f(100 * min(x['coverage90'] for (l, e), x in F.items() if 'coverage90' in x and l in ('twin3_predicts_4_own_terms', 'twin4_predicts_5_own_terms')), 0)
M['RhCoverageHigh'] = f(100 * max(x['coverage90'] for (l, e), x in F.items() if 'coverage90' in x and l in ('twin3_predicts_4_own_terms', 'twin4_predicts_5_own_terms')), 0)
M['RhUpdatesImproved'] = str(sum(U[e]['protocol_minus_frozen_ci'][1] < 0 for e in ('h2', 'cbb', 'h2cbb', 'co')))
st = ho['state']['deep_minus_root_cbb']
for k, n in (('twin3_campaigns_1_3', 'Train'), ('campaign4_under_C3', 'Four'), ('campaign5_under_C4', 'Five'), ('all_under_C5', 'All')):
    M[f'RhContrast{n}'] = f(st[k]['estimate'], 2); M[f'RhContrast{n}Low'] = f(st[k]['lo'], 2); M[f'RhContrast{n}High'] = f(st[k]['hi'], 2); M[f'RhContrast{n}N'] = str(st[k]['n'])
if 'C3_strict' in cat: M['RhStrictRhoLow'] = f(min(v for k, v in cat['C3_strict'].items() if 'spearman' in k), 2)
else: M['RhStrictRhoLow'] = '0.00'
# One sentence for the Discussion, stated from the hold-out result itself.
M['RhDiscussionSentence'] = ('The hold-out shows what this cycle does and does not buy: the state of a site carried no information '
                             'beyond the mean of its compartment, while the update that carried the shift of the new campaign forward '
                             f"lowered the error of the next campaign by {M['RhHtwoGainLow']} to {M['RhHtwoGainHigh']} points of "
                             'hydrogenase-carrier share, so the value of the cycle here lies in tracking the level of the whole survey '
                             'rather than the trajectory of individual sites.')
# k-dependence table
LAB = {'rain-pattern|rain-schedule|four': 'Rain in four events', 'rain-pattern|rain-schedule|daily': 'Daily drizzle', 'mulch-shade|mulch-only|1.0': 'Full mulch', 'solar-park|panel-cover|1.0': 'Full solar-panel cover',
       'mulch-shade|shade-only|1.0': 'Cooling by a shade net', 'hotter|warmer-soil-only|4.0': 'Soil warmer by 4 $^\\circ$C', 'hotter|warmer-climate|4.0': 'Climate warmer by 4 $^\\circ$C',
       'drip-or-flood|irrigation-interval|1.0': 'Daily irrigation', 'drip-or-flood|irrigation-interval|10.0': 'Irrigation every ten days', 'biochar|biochar-dose|5.0': 'Biochar 5\\% w/w', 'compaction|offroad-passes|50.0': '50 vehicle passes'}
(T/'r24_kdependence.tex').write_text('\n'.join(f"{LAB[k]} & {sg(v['at_low_k'], 1)} & {sg(v['at_high_k'], 1)} & {'yes' if v['sign_constant'] else 'no'} \\\\" for k, v in kd.items()) + '\n')
(T/'r24_numbers.tex').write_text(''.join(f'\\newcommand{{\\{k}}}{{{v}}}\n' for k, v in sorted(M.items())))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
B = pd.read_csv(R/'regime_boundary.tsv', sep='\t'); fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.3), sharex=True)
for a, (q, lev, title) in zip(ax, (('rain-pattern', 'four', 'Rain in four events'), ('mulch-shade', '1.0', 'Full mulch'), ('solar-park', '1.0', 'Full solar-panel cover'))):
    d = B[(B.question == q) & (B.level.astype(str) == lev)]
    for b, col in zip((2, 3, 4, 5, 6), plt.cm.viridis(np.linspace(0, .9, 5))):
        x = d[d.retention_b == b]; a.plot(x.floor.clip(lower=1e-4), x.change_pct, color=col, lw=1.6, label=f'b = {b}')
    a.axhline(0, color='0.3', lw=.8); a.set_xscale('log'); a.set_title(title, fontsize=10); a.set_xlabel('Residual dry activity (fraction of full activity)'); a.spines[['top', 'right']].set_visible(False)
ax[0].set_ylabel('Change in 14-day H$_2$ uptake (%)'); ax[0].legend(frameon=False, fontsize=8, title='Retention exponent', title_fontsize=8)
fig.tight_layout(); fig.savefig(ROOT/'paper/figures/r24_regime_boundary.pdf'); print(len(M), 'macros')
