import json, os, sys
from pathlib import Path
PKG = Path(__file__).resolve().parents[3]
BASE = Path(os.environ.get('DT_BASE', str(PKG)))
for _p in (PKG / 'src', PKG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import numpy as np
from eq_biodt.v03.process import Parameters

def params(**changes):
    d = json.loads((PKG / 'data/external/twin_parameter_ranges.json').read_text())
    vals = {p['id']: p['value'] for p in d['parameters'] if p['id'] in Parameters.__dataclass_fields__}
    vals.update(changes)
    # -100 MPa air-dry matric equilibrium, explicit sensitivity assumption.
    vals['air_dry_water_mm'] = 1000 * vals['depth_m'] * vals['porosity'] * (100 / abs(vals['psi_entry_mpa'])) ** (-1 / vals['retention_b'])
    return Parameters(**vals)

def write_json(path, d):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + '.partial.' + str(os.getpid()))
    part.write_text(json.dumps(d, indent=2, default=lambda v: v.item() if hasattr(v, 'item') else str(v), allow_nan=False) + '\n')
    os.replace(part, path)

def interval(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return [float(v) for v in np.quantile(x, [.05, .5, .95])] if len(x) else [None, None, None]
