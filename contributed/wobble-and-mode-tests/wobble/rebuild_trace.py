"""Predict the measured slow recoil waveform from two bands of the ring field."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from analyze_box import HERE, DT


def spectral_mask(f,lo,hi,edge):
    a=np.clip((abs(f)-lo)/edge,0,1)
    b=np.clip((hi-abs(f))/edge,0,1)
    return np.sin(np.pi*a/2)**2*np.sin(np.pi*b/2)**2


def rebuild(data):
    t=data['t']
    end_taper=np.clip(np.minimum(t-t[0],t[-1]-t)/80.,0.,1.)
    window=np.sin(np.pi*end_taper/2)**2
    nfft=16384
    omega=np.fft.fftfreq(nfft,DT)*2*np.pi
    first=spectral_mask(omega,1.64,1.755,.008)
    second=spectral_mask(omega,1.755,1.90,.008)
    slow=spectral_mask(omega,2*np.pi/100,2*np.pi/35,.010)
    mixed=np.zeros(len(t))
    def filtered(a,mask):
        return np.fft.ifft(np.fft.fft(a,nfft)*mask)[:len(t)]
    for m in (1,3,5,7):
        u=(data[f'u{m}_re']+1j*data[f'u{m}_im'])*window
        v=(data[f'ur{m}_re']+1j*data[f'ur{m}_im'])*window
        a,b=filtered(u,first),filtered(u,second)
        c,d=filtered(v,first),filtered(v,second)
        da=2*np.pi/512
        meff=(8*np.sin(m*da)-np.sin(2*m*da))/(6*da)
        mixed+=-4*np.pi*32*meff*(c*b.conj()+d*a.conj()).imag
    predicted=filtered(mixed,slow).real
    observed=filtered(data['recoil']*window**2,slow).real
    inside=(t>=550)&(t<=1050)
    ref=observed[inside]; value=predicted[inside]
    return t,observed,predicted,dict(
        correlation=float(np.corrcoef(ref,value)[0,1]),
        relative_rms_error=float(np.linalg.norm(ref-value)/np.linalg.norm(ref)),
        start=550,end=1050)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--runs',type=Path,default=HERE/'runs')
    cli.add_argument('--out',type=Path,default=HERE/'waveform_results.json')
    cli.add_argument('--trace',type=Path,default=HERE/'waveform.csv')
    args=cli.parse_args()
    records=[]
    for box in (92,116,140):
        for grid in ('coarse','fine'):
            tag=f'{grid}_{box}'
            data=np.genfromtxt(args.runs/(tag+'_low.csv'),delimiter=',',names=True)
            t,y,z,r=rebuild(data)
            records.append(dict(grid=grid,box=box,**r))
            if grid=='fine' and box==92:
                with args.trace.open('w',newline='') as f:
                    writer=csv.writer(f);writer.writerow(('t','measured_slow_recoil','reconstructed_slow_recoil'))
                    writer.writerows((float(a),float(b),float(c)) for a,b,c in zip(t,y,z) if 550<=a<=1050)
            print(tag,round(r['correlation'],5),round(r['relative_rms_error'],4))
    args.out.write_text(json.dumps(records,indent=2)+'\n',encoding='utf-8')
