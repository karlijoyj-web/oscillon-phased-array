"""Resolve products of two temporal frequencies contributing to the slow torque."""
import argparse
import json
from pathlib import Path
import numpy as np
from analyze_box import DT, HERE


def decompose(data,window):
    start,end=window["start"],window["end"]
    x=data[(data['t']>=start)&(data['t']<=end)]
    t=x['t']-start
    w=np.hanning(len(t))
    slow=2*np.pi/window["period"]
    phase=np.exp(-.5j*slow*t)
    # DFT midpoint frequencies. Opposing half shifts select input frequencies
    # Omega+slow/2 and Omega-slow/2. Parseval then gives the EXACT lag product.
    nfft=32768
    midpoint=np.fft.fftfreq(nfft,DT)*2*np.pi
    f,g=abs(midpoint+slow/2),abs(midpoint-slow/2)
    fsmall,flarge=np.minimum(f,g),np.maximum(f,g)
    spectra=np.zeros(nfft,dtype=complex)
    low_time=np.zeros(len(t))
    for m in (1,3,5,7):
        u=x[f'u{m}_re']+1j*x[f'u{m}_im']
        v=x[f'ur{m}_re']+1j*x[f'ur{m}_im']
        dtheta=2*np.pi/512
        meff=(8*np.sin(m*dtheta)-np.sin(2*m*dtheta))/(6*dtheta)
        coeff=-4*np.pi*32*meff
        low_time+=coeff*np.imag(v*u.conj())
        uu=u*np.sqrt(w)
        vv=v*np.sqrt(w)
        vu=np.fft.fft(vv*phase,nfft)*np.fft.fft(uu*phase.conj(),nfft).conj()
        uv=np.fft.fft(uu*phase,nfft)*np.fft.fft(vv*phase.conj(),nfft).conj()
        spectra+=coeff*(vu-uv)/(2j*nfft)
    norm=2/w.sum()
    spectra*=norm
    full=np.sum(w*x['recoil']*phase**2)*norm
    low=np.sum(w*low_time*phase**2)*norm
    np.testing.assert_allclose(spectra.sum(),low,rtol=3e-12,atol=1e-16)
    def ratio(v):
        return dict(magnitude_ratio=float(abs(v/full)),phase_difference_deg=float(np.angle(v/full,deg=True)),
                    complex_relative_error=float(abs(v/full-1)))
    def restrict(a,b,c,d):
        return spectra[(fsmall>=a)&(fsmall<b)&(flarge>=c)&(flarge<=d)].sum()
    return dict(start=start,end=end,period=window['period'],low_angular_orders=ratio(low),
                core_and_near_threshold=ratio(restrict(1.64,1.755,1.755,1.90)),
                narrower_bands=ratio(restrict(1.66,1.74,1.78,1.85)),
                high_frequency_pairs=ratio(spectra[(fsmall>4.5)&(flarge<5.7)].sum()))


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--box',type=Path,default=HERE/'box_results.json')
    cli.add_argument('--runs',type=Path,default=HERE/'runs')
    cli.add_argument('--out',type=Path,default=HERE/'beat_results.json')
    args=cli.parse_args()
    rows=[]
    for r in json.loads(args.box.read_text()):
        tag=f"{r['grid']}_{r['box']}"
        data=np.genfromtxt(args.runs/(tag+'_low.csv'),names=True,delimiter=',')
        values=[decompose(data,w) for w in r['windows']]
        rows.append(dict(grid=r['grid'],box=r['box'],windows=values))
        print(tag,[(z['period'],round(z['core_and_near_threshold']['complex_relative_error'],3),
                    round(z['narrower_bands']['complex_relative_error'],3)) for z in values])
    args.out.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n',encoding='utf-8')
