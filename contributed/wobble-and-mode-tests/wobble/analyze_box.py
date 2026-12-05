"""Measure the slow torque and near-threshold detector frequencies from raw traces."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
WINDOWS=((400,600),(400,800),(800,1200),(400,1200))
FFT_SIZE=65536
DT=.2


def peak(grid,spectrum,lo,hi):
    candidates=np.flatnonzero((grid>=lo)&(grid<=hi))
    i=candidates[np.argmax(spectrum[candidates])]
    resolved=i not in (candidates[0],candidates[-1])
    delta=0.
    if resolved:
        a,b,c=np.log(np.maximum(spectrum[i-1:i+2],1e-80))
        delta=.5*(a-c)/(a-2*b+c)
    return float(grid[i]+delta*(grid[i+1]-grid[i])),bool(resolved)


def analyze_window(data,begin,end,w0):
    x=data[(data['t']>=begin)&(data['t']<=end)]
    t=x['t']-begin
    weights=np.hanning(len(t))
    rootw=np.sqrt(weights)
    baseline=np.column_stack((np.ones_like(t),t/t[-1]-.5))
    def detrend(y):
        coeff=np.linalg.lstsq(baseline*rootw[:,None],y*rootw,rcond=None)[0]
        return y-baseline@coeff
    freq=np.fft.rfftfreq(FFT_SIZE,DT)
    y=detrend(x['recoil'])
    slow_f,valid=peak(freq,abs(np.fft.rfft(y*weights,FFT_SIZE)),1/100,1/35)
    kernel=weights*np.exp(-2j*np.pi*slow_f*t)*(2/weights.sum())
    full=y@kernel
    modes={}
    lower=[]
    for m in (1,3,5,7):
        u=x[f'u{m}_re']+1j*x[f'u{m}_im']
        ur=x[f'ur{m}_re']+1j*x[f'ur{m}_im']
        dtheta=2*np.pi/512
        meff=(8*np.sin(m*dtheta)-np.sin(2*m*dtheta))/(6*dtheta)
        torque=-4*np.pi*32*meff*(ur*u.conj()).imag
        lower.append(detrend(torque)@kernel)
        modes[str(m)]=float(abs(lower[-1])/abs(full))
    # Seek a second frequency in an independent observable, the dipolar field
    # on the circle. Remove the fundamental and its local linear drift first.
    u1=x['u1_re']+1j*x['u1_im']
    span=t/t[-1]-.5
    carrier=np.exp(1j*w0*t)
    basis=np.column_stack((np.ones(len(t)),carrier,carrier.conj(),span*carrier,span*carrier.conj()))
    residual=u1-basis@np.linalg.lstsq(basis*rootw[:,None],u1*rootw,rcond=None)[0]
    ft=abs(np.fft.fft(residual*weights,FFT_SIZE))**2
    dirs=ft[:len(freq)]+ft[(-np.arange(len(freq)))%FFT_SIZE]
    omega,interior=peak(2*np.pi*freq,dirs,1.8,1.90)
    beat=2*np.pi/(omega-w0)
    return dict(start=begin,end=end,period=1/slow_f,slow_peak_interior=valid,slow_amplitude=float(abs(full)),
                low_mode_ratio_to_total=modes,low_modes_complex_relative_error=float(abs(sum(lower)-full)/abs(full)),
                dipole_secondary_omega=omega,dipole_peak_interior=interior,dipole_beat_period=beat)


def measure(folder):
    with (HERE.parent/'upstream/sweep_summary.csv').open() as f:
        published=list(csv.DictReader(f))
    out=[]
    for box in (92,116,140):
        for grid in ('coarse','fine'):
            tag=f'{grid}_{box}'
            with (folder/(tag+'_row.csv')).open() as f:
                row,=csv.DictReader(f)
            data=np.genfromtxt(folder/(tag+'_low.csv'),names=True,delimiter=',')
            np.testing.assert_allclose(data['t'],400+DT*np.arange(4001),rtol=0,atol=1e-8)
            harmonic=float(row['negSumPhi_m'])
            t0=float(row['T0_live'])
            trace=np.genfromtxt(folder/(tag+'_trace.csv'),names=True,delimiter=',')
            first=(trace['t']>=400)&(trace['t']<=400+2*t0)
            last=(trace['t']>=600-2*t0)&(trace['t']<=600)
            disk=(trace['L_disk'][last].mean()-trace['L_disk'][first].mean())/(trace['t'][last].mean()-trace['t'][first].mean())
            if box==92:
                ref,=[r for r in published if float(r['d'])==24.8 and float(r['dx'])==float(row['dx']) and r['mode']=='chiral']
                np.testing.assert_allclose([disk,harmonic],[float(ref['tau_late_net']),float(ref['negSumPhi_m'])],rtol=4e-6)
            out.append(dict(box=box,grid=grid,w0=float(row['w0_live']),third_harmonic_recoil=harmonic,
                            disk_400_600=float(disk),windows=[analyze_window(data,a,b,float(row['w0_live'])) for a,b in WINDOWS]))
    return out


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--runs',type=Path,default=HERE/'runs')
    cli.add_argument('--out',type=Path,default=HERE/'box_results.json')
    args=cli.parse_args()
    records=measure(args.runs)
    args.out.write_text(json.dumps(records,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for row in records:
        print(row['grid'],row['box'],'3w',row['third_harmonic_recoil'])
        for x in row['windows']:
            print(x['start'],x['end'],'T',round(x['period'],2),'A',format(x['slow_amplitude'],'.3g'),
                  'dipole beat',round(x['dipole_beat_period'],2),x['dipole_peak_interior'],
                  'low-mode residual',round(x['low_modes_complex_relative_error'],3))
