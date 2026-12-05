"""Calculate the fixed-gap clock forecast using single-source data only."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk, y0

here = Path(__file__).resolve().parent
rows = []
for subset in ('brighter','extended'):
    for rec in json.loads((here/subset/'screen.json').read_text()):
        if rec.get('retention',0) >= .95:
            rows.append(dict(rec, subset=subset))
chosen = max(rows, key=lambda row: row['P'])
nearest = sorted(rows, key=lambda row: abs(row['E']-chosen['E']))[1]
derivative = (chosen['omega']-nearest['omega']) / (chosen['E']-nearest['E'])
dx, dt, w = .25, .04, 3*chosen['omega']
def dispersion(k):
    spatial = (30-32*np.cos(dx*k)+2*np.cos(2*dx*k))/(12*dx**2)
    return spatial + 3.24 - (2*np.sin(w*dt/2)/dt)**2
k = brentq(dispersion, 1, 8)
d = 40.174*4.8188/k
c = 2*derivative*chosen['P']*y0(k*d+.40)
cross = float(ellipk(np.sin(3*np.pi/8)**2)/np.sqrt(3*c)) if c>0 else None
forecast = dict(profile=chosen['name'], subset=chosen['subset'], nearest=nearest['name'],
                brightness_ratio=chosen['P']/rows[0]['P'], derivative=derivative, k=k, gap=d,
                C=c, force_flip_time=cross, stall_time=2*cross if cross else None,
                horizon=int(np.ceil(min(3*cross,12000))) if cross else 12000)
print(json.dumps(forecast,indent=2))
