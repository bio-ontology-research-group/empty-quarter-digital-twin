"""Tie reported thresholds to their selected variable, dimension and prose.

The numerical macro checker cannot infer what a nearby noun or unit means.
These explicit contracts fail when either selected predictors or wording change.
"""
from pathlib import Path
import json

# question, JSON path, expected predictor, required wording around its threshold
MIXED = [
    ('WarmSoil', ('first',), 'margin_mean_c', r'$T_h$ exceeded the mean soil temperature of the window by more than \CondWarmSoilThr~$^\circ$C'),
    ('WarmAir', ('first',), 'margin_mean_c', r'the same margin leads (threshold \CondWarmAirThr~$^\circ$C)'),
    ('WarmAir', ('second', 'above'), 'in_q10', r'a $Q_{10}$ above \CondWarmAirSecAThr'),
    ('Showers', ('first',), 'window_event_mm', r'events deeper than \CondShowersThr~mm'),
    ('Showers', ('second', 'below'), 'window_spinup_rain_mm', r'more than \CondShowersSecBThr~mm of rain during the preceding 14 days'),
    ('Drizzle', ('first',), 'window_event_mm', r'Daily drizzle for one event & event depth, \CondDrizzleThr~mm'),
    ('Seed', ('first',), 'window_rain_total_mm', r'windows with at most \CondSeedThr~mm of rain'),
    ('Compact', ('first',), 'window_rain_total_mm', r'Compaction, 50 passes & rain in the window, \CondCompactThr~mm'),
    ('Biochar', ('first',), 'window_rain_total_mm', r'Biochar, 5\% w/w & rain in the window, \CondBiocharThr~mm'),
]


def check_mixed(questions, text):
    errors = []
    for key, path, predictor, phrase in MIXED:
        obj = questions[key]
        for part in path:
            obj = obj.get(part) if isinstance(obj, dict) else None
        if not obj or obj.get('predictor') != predictor:
            errors.append(f'{key}/{"/".join(path)}: prose expects {predictor}, result is {obj}')
        if phrase not in text:
            errors.append(f'{key}/{"/".join(path)}: missing predictor/unit wording {phrase}')
    return errors


def check(root):
    root = Path(root)
    q = json.loads((root / 'reviews/v09/conditions.json').read_text())['questions']
    main = (root / 'paper/main.tex').read_text()
    supplement = (root / 'paper/supplementary.tex').read_text()
    errors = check_mixed(q, main)
    levels = json.loads((root / 'reviews/v10/layered/layered.json').read_text())['levels']
    for key, quantity, phrase in LAYERED:
        if levels[key]['layered_rule']['quantity'] != quantity:
            errors.append(f'{key}: layered prose expects {quantity}')
        if phrase not in main + supplement:
            errors.append(f'{key}: missing layered predictor/unit wording {phrase}')
    return errors


LAYERED = [
    ('four', 'wetted_depth_m', r'the single event wetted more than \LyFourRuleThr~cm'),
    ('drizzle', 'wetted_depth_m', r'wetted depth of the single event (\LyDrizzleRuleThr~cm'),
    ('irrigation10', 'rain_mm', r'windows with at most \LyIrrigRuleThr~mm of rain'),
    ('compaction50', 'rain_mm', r'compaction the rain in the window (\LyCompactRuleThr~mm'),
]
