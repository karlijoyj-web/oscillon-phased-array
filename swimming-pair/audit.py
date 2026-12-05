"""Score paired traces, fit the three force observables, and read the brighter pilot."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import curve_fit
from scipy.special import y1

HERE = Path(__file__).resolve().parent


def load(path):
    a = np.genfromtxt(path, delimiter=',', names=True)
    if not np.isfinite(a.view(np.float64)).all() or not np.all(np.diff(a['t']) > 0):
        raise ValueError(path)
    return a


def endpoints(a):
    t = a['t']
    start = (t >= 400) & (t <= 460)
    end = t >= t[-1]-60
    duration = t[end].mean()-t[start].mean()
    def change(k):
        return a[k][end].mean()-a[k][start].mean()
    return {'dXcm': (change('X2')+change('X1'))/2, 'dd': change('X2')-change('X1'),
            'dPp/dt': change('P_pair')/duration,
            'dPrel/dt': (change('P2x')-change('P1x'))/(2*duration),
            'dX1': change('X1'), 'phase_first': a['dalpha_deg'][start].mean(),
            'phase_last': a['dalpha_deg'][end].mean()}


def fit_ladder(rows):
    k = 4.8188
    rows = sorted(rows, key=lambda row: float(row['d']))
    d = np.array([float(r['d']) for r in rows])
    def model(gap, amplitude, shift):
        return amplitude*y1(k*gap+shift)
    fits = {}
    for key in ('dPrel/dt','Fbind3','Fbind_bb'):
        y = 1e7 * np.array([float(r[key]) for r in rows])
        p, _ = curve_fit(model, d, y, p0=(36,.4))
        residuals = y-model(d,*p)
        cross = np.flatnonzero((y[:-1]>0) & (y[1:]<0))
        roots = d[cross] - y[cross]*np.diff(d)[cross]/np.diff(y)[cross]
        fits[key] = dict(amplitude=p[0]*1e-7, phase=p[1],
                         r_squared=1-np.sum(residuals**2)/np.sum((y-y.mean())**2),
                         descending_zeroes=roots.tolist())
    return fits


def replay_name(tag):
    if tag.startswith('fine_phase_'):
        return 'fine_' + tag.removeprefix('fine_phase_').removesuffix('.0')
    if tag.startswith('bind_c_'):
        return tag
    if tag.startswith('fine_swim_') and tag.endswith('_40.485'):
        return 'rung_'+tag.split('_')[2].removesuffix('.0')
    return None


def trajectory_windows(trace):
    """Use disjoint 200-unit windows after the radiative transient."""
    t = trace['t']
    midpoint = (trace['X1']+trace['X2'])/2
    gap = trace['X2']-trace['X1']
    rows = []
    for start in range(400, int(t[-1]), 200):
        i, j = np.searchsorted(t, [start, start+200])
        select = slice(i, j)
        slope = np.polyfit(t[select]-start, midpoint[select], 1)[0]
        rows.append((start, slope, gap[select].mean(), trace['dalpha_deg'][select].mean()))
    return np.array(rows)


def fixed_gap_phase(time, coefficient):
    def motion(t, state):
        angle, speed = state
        return [speed, coefficient*np.sin(3*angle)]
    solution = solve_ivp(motion, [0, np.max(time)], [np.deg2rad(105), 0],
                         t_eval=time, method='DOP853', rtol=1e-11, atol=1e-13)
    if not solution.success:
        raise ValueError(solution.message)
    return np.rad2deg(solution.y[0])


def gap_extension(checks):
    forecast = json.loads((checks/'clock-forecast.json').read_text())
    d0 = forecast['gap']
    tolerance = 2*np.pi/(8*forecast['k'])
    predicted = fixed_gap_phase([12000, 48000], forecast['C'])
    result = {'gap_half_width': tolerance, 'model_lead_at_12000': predicted[0],
              'model_lead_at_48000': predicted[1]}
    for label in ('lead', 'mirror', 'single'):
        prefix = load(checks/('pilot-'+label+'.csv'))
        trace = load(checks/'extended-pair'/(label+'.csv'))
        if trace['t'][-1] != 48000:
            raise ValueError(f'Incomplete 48,000-unit recording for {label}')
        columns = ('t', 'X1') if label == 'single' else ('t', 'X1', 'X2', 'dalpha_deg')
        for column in columns:
            np.testing.assert_allclose(trace[column][:len(prefix)], prefix[column],
                                       atol=2e-7, rtol=0, err_msg=label+'/'+column)
        if label == 'single':
            result[label] = {'dX1': endpoints(trace)['dX1']}
            continue
        windows = trajectory_windows(trace)
        start, velocity, gap, phase = windows.T
        outside = abs(gap-d0) > tolerance
        hits = np.flatnonzero(outside[:-2] & outside[1:-1] & outside[2:])
        initial_sign = -1 if label=='lead' else 1
        flipped = velocity*initial_sign < 0
        flips = np.flatnonzero(flipped[:-2] & flipped[1:-1] & flipped[2:])
        result[label] = dict(endpoints(trace), velocity_range_200=[min(velocity),max(velocity)],
                             gap_range_200=[min(gap),max(gap)], phase_range_200=[min(phase),max(phase)],
                             first_gap_departure=None, first_three_reverse_slopes=None)
        if len(hits):
            i = hits[0]
            result[label]['first_gap_departure'] = dict(window_start=start[i], mean_gap=gap[i],
                                                        mean_phase=phase[i])
        if len(flips):
            result[label]['first_three_reverse_slopes'] = start[flips[0]]
    result['displacement_over_single_drift'] = abs(result['lead']['dXcm']/result['single']['dX1'])
    return result


def measure():
    ref, checks = HERE/'reference', HERE/'checks'
    for line in (ref/'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ',1)
        if hashlib.sha256((ref/name).read_bytes()).hexdigest()!=digest:
            raise ValueError(name)
    with (HERE/'primary-summaries.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    grid = {}
    for r in rows:
        tag = r['trace']
        a = load(ref/(tag+'.csv'))
        measured = endpoints(a)
        for k in ('dd','dXcm','dPrel/dt','dPp/dt'):
            np.testing.assert_allclose(measured[k],float(r[k]),rtol=1e-4,
                                       atol=2e-8 if k in ('dd','dXcm') else 2e-11,err_msg=tag+'/'+k)
        rerun = replay_name(tag)
        if rerun:
            msg = (checks/(rerun+'.log')).read_text()
            for key in ('Fcm3','Fcm_bb','Fbind3','dPrel/dt','P3','(P2-P1)_3'):
                value = re.search(re.escape(key)+r'=([+\-\deE.]+)',msg)
                np.testing.assert_allclose(float(value.group(1)),float(r[key]),
                                           rtol=1.5e-5,atol=1e-13,err_msg=tag+'/'+key)
        if float(r['ph']) in (30,60,90):
            grid.setdefault((r['L'],r['dx'],r['d']),{})[int(float(r['ph']))]=r
    directions = {}
    for (width, dx, gap), phases in grid.items():
        a,z,b = (phases[angle] for angle in (30,60,90))
        f0,fz,f1 = (float(r['Fcm3']) for r in (a,z,b))
        expected = -1 if float(gap)<40 else 1
        directions[f'{width}/{dx}/{gap}'] = dict(
            direction_pass=bool(np.sign(f0)==expected and np.sign(f1)==-expected and abs(fz/f0)<.15),
            null_fraction=abs(fz/f0), power_mismatch_pct=100*abs(float(b['P3'])/float(a['P3'])-1),
            recoil_fraction=abs(f0/float(a['P3'])),
            broadband_balance_pct=[100*abs(float(r['dPp/dt'])/float(r['Fcm_bb'])-1) for r in (a,z,b)],
            asymmetric_drain=[float(r['(P2-P1)_3']) for r in (a,z,b)])
    quiet = {}
    for label, prefix in (('coarse', 'swim_c_'), ('wide', 'wide_swim_'), ('fine', 'fine_swim_')):
        paired = []
        for phase in (15, 105):
            paired.append(sorted((r for r in rows if r['trace'].startswith(prefix)
                                   and float(r['ph']) == phase), key=lambda r: float(r['d'])))
        low, high = paired
        if len(low) != 3 or [r['d'] for r in low] != [r['d'] for r in high]:
            raise ValueError(f'Incomplete comparison on {label} grid')
        quiet[label] = dict(
            gaps=[float(r['d']) for r in low],
            midpoint_moves=[[float(r['dXcm']) for r in group] for group in paired],
            gap_changes=[[float(r['dd']) for r in group] for group in paired],
            harmonic_thrust_mismatch_pct=[100*abs(float(a['Fcm3']) + float(b['Fcm3'])) /
                                          abs(float(a['Fcm3'])) for a,b in zip(low, high)],
            restoring_mismatch_pct=[100*abs(float(high[i]['Fbind3'])/float(low[i]['Fbind3'])-1)
                                    for i in (0,2)])
        if label in ('coarse', 'fine'):
            controls = []
            for row in (low[1], high[1]):
                control = load(checks/'quiet-controls'/row['trace']/'trace.csv')
                drift = endpoints(control)['dX1']
                displacement = endpoints(load(ref/(row['trace']+'.csv')))['dXcm']
                controls.append(dict(single_drift=drift, displacement_over_drift=abs(displacement/drift)))
            quiet[label]['matched_controls'] = controls
    bright = {}
    for label in ('lead', 'mirror'):
        trace = load(checks/('pilot-'+label+'.csv'))
        bright[label] = endpoints(trace)
        slopes = trajectory_windows(trace)[:,1]
        bright[label]['velocity_range_200'] = [min(slopes), max(slopes)]
        phase = trace['dalpha_deg'][trace['t'] >= 400]
        bright[label]['phase_range'] = [phase.min(), phase.max()]
    single = load(checks/'pilot-single.csv')
    bright['single'] = {'dX1': endpoints(single)['dX1']}
    bright['displacement_over_single_drift'] = abs(bright['lead']['dXcm']/bright['single']['dX1'])
    return dict(ladder=fit_ladder([r for r in rows if r['trace'].startswith('bind_c_')]),
                directions=directions, quiet_swimmers=quiet, brighter_pilot=bright,
                gap_extension=gap_extension(checks))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    result=measure()
    if args.check:
        saved=json.loads((HERE/'measurements.json').read_text())
        def compare(a,b):
            if isinstance(a,dict):
                if a.keys()!=b.keys(): raise ValueError('Different metric names')
                for k in a: compare(a[k], b[k])
            elif isinstance(a,list):
                for actual, expected in zip(a,b,strict=True): compare(actual,expected)
            elif a is None or b is None:
                if a is not b: raise ValueError('Different threshold-crossing result')
            else: np.testing.assert_allclose(a,b,rtol=2e-7,atol=1e-9)
        compare(result,saved)
        print('Verified primary hashes, 64 pair summaries, 29 harmonic replays, four matched quiet controls, binding fits, and both brighter-pair durations.')
    else:
        print(json.dumps(result,indent=2,allow_nan=False))
