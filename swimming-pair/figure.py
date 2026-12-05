"""Plot the measured binding ladder and trajectories of the brighter pair."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.special import y1

from audit import HERE, fixed_gap_phase, load, trajectory_windows


def plot(output):
    with (HERE/'primary-summaries.csv').open(newline='') as source:
        ladder = [r for r in csv.DictReader(source) if r['trace'].startswith('bind_c_')]
    gaps = np.array([float(r['d']) for r in ladder])
    domain = np.linspace(gaps.min(), gaps.max(), 600)
    fits = json.loads((HERE/'measurements.json').read_text())['ladder']
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 4.8))
    fig.subplots_adjust(left=.081, right=.984, bottom=.18, top=.73, wspace=.29)
    fig.text(.081,.91,'Two freely radiating oscillons', fontsize=20, weight='bold')
    fig.text(.081,.84,'Quiet-core binding forces and a brighter pair released from rest',fontsize=12)
    teal, violet, gray = '#006e72', '#7645a3', '#414951'
    for key, name, color, marker, line in (
        ('dPrel/dt','Relative momentum rate',teal,'o','-'),
        ('Fbind3','Third-harmonic stress',violet,'s','--')):
        values = [1e7*float(r[key]) for r in ladder]
        fit = fits[key]
        left.scatter(gaps,values,s=24,facecolors='white',edgecolors=color,marker=marker,zorder=3)
        pred = fit['amplitude']*y1(4.8188*domain+fit['phase'])
        left.plot(domain,1e7*pred,color=color,ls=line,lw=1.9,
                  label=f"{name}   δ = {fit['phase']:.3f}")
    left.set(xlabel='Initial core separation',
             ylabel='Binding force or momentum rate (×10⁻⁷)', ylim=(-2.85,3.55))
    left.legend(loc='upper right',fontsize=8.8,frameon=False)
    for tag, label, color, style in (
        ('mirror','Mirrored pair',violet,'--'),
        ('lead','105° pair',teal,'-'),
        ('single','Lone-core drift',gray,':')):
        a = load(HERE/'checks'/('pilot-'+tag+'.csv'))
        pos = a['X1'] if tag=='single' else (a['X1']+a['X2'])/2
        select = a['t'] >= 400
        baseline = pos[(a['t']>=400) & (a['t']<=460)].mean()
        right.plot(a['t'][select]/1000, pos[select]-baseline, color=color, ls=style,
                   lw=1.9, label=label)
    right.set(xlabel='Time (thousands)',ylabel='Displacement',
              ylim=(-.08,.08))
    right.legend(loc='lower left',fontsize=9,frameon=False)
    for axis, title in ((left, '21 in-phase separations'), (right, 'Brighter-pair pilot')):
        axis.spines[['top','right']].set_visible(False)
        axis.axhline(0, color='#969da3',lw=.7,zorder=0)
        axis.grid(axis='y',color='#d7dce0',alpha=.55,lw=.65)
        axis.xaxis.set_major_locator(MaxNLocator(7))
        axis.set_title(title,loc='left',weight='semibold',fontsize=12,pad=8)
    fig.savefig(output,dpi=165)
    plt.close(fig)


def plot_clock(output):
    forecast = json.loads((HERE/'checks'/'clock-forecast.json').read_text())
    trace = load(HERE/'checks'/'extended-pair'/'lead.csv')
    windows = trajectory_windows(trace)
    centers = windows[:,0]+100
    tolerance = 2*np.pi/(8*forecast['k'])
    fig,(left,right) = plt.subplots(1,2,figsize=(12.5,4.8))
    fig.subplots_adjust(left=.077,right=.98,bottom=.18,top=.73,wspace=.32)
    fig.text(.077,.91,'Does the swimmer stay at its launch separation?',size=19,weight='bold')
    fig.text(.077,.84,'Brighter pair, 105° initial lead. Measurements average 200-unit windows.',size=12)
    left.axhspan(-tolerance,tolerance,color='#e8f0ee',label='Forecast range (±λ/8)')
    left.axhline(tolerance,color='#879e97',ls='--',lw=1)
    left.axhline(-tolerance,color='#879e97',ls='--',lw=1)
    left.plot(centers/1000, windows[:,2]-forecast['gap'],color='#006e72',lw=2.3,
              label='Measured gap change')
    left.set_ylabel('Change in separation')
    right.plot(centers/1000,windows[:,3],color='#006e72',lw=2.3,label='Measured lead')
    right.plot(centers/1000,fixed_gap_phase(centers,forecast['C']),color='#7645a3',lw=2,ls='--',
               label='Fixed-gap forecast')
    right.set_ylabel('Left core phase lead (degrees)')
    for axis,title in ((left,'Distance between the cores'),(right,'Phase between the cores')):
        axis.set_title(title,loc='left',weight='semibold',fontsize=12,pad=8)
        axis.set_xlabel('Time (thousands)')
        axis.set_xlim(0,48)
        axis.legend(loc='best',frameon=False,fontsize=9)
        axis.grid(axis='y',color='#d7dce0',alpha=.55,lw=.65)
        axis.spines[['top','right']].set_visible(False)
    fig.savefig(output,dpi=165)
    plt.close(fig)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output', type=Path)
    cli.add_argument('--gap', action='store_true', help='show the longer fixed-gap clock test')
    args = cli.parse_args()
    if args.gap:
        plot_clock(args.output)
    else:
        plot(args.output)
