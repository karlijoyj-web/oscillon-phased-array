"""Animate the recorded centroids of the brighter pair and both controls."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib.animation import FFMpegWriter
import matplotlib.pyplot as plt
import numpy as np

from audit import HERE, load


def render(output):
    source = HERE/'checks'/'extended-pair'
    lead, mirror, single = [load(source/(name+'.csv')) for name in ('lead','mirror','single')]
    runs = [lead,mirror]
    colors = ['#006e72','#7645a3','#5a6269']
    fig = plt.figure(figsize=(10,6))
    fig.text(.115,.925,'Two pulses swimming on their own radiation',fontsize=20,weight='bold')
    fig.text(.115,.865,'Recorded core positions in the brighter-pair simulation',fontsize=12)
    pos = fig.add_axes([.115,.58,.85,.19])
    path = fig.add_axes([.115,.15,.85,.29])
    pos.set(xlim=(-25,25),ylim=(-.65,1.65),yticks=[0,1],yticklabels=['Mirror','105° pair'],
            xlabel='Core position')
    for center in (lead['X1'][0],lead['X2'][0]):
        pos.axvline(center,color='#a8b1b2',lw=1,ls=':')
    pairs = []
    for i in range(2):
        artist, = pos.plot([],[],color=colors[i],marker='o',mec='white',mew=1.2,ms=12,lw=1)
        pairs.append(artist)
    paths = []
    mid = [(run['X1']+run['X2'])/2 for run in runs]+[single['X1']]
    time = lead['t']
    path.set(xlim=(0,48),ylim=(-1.3,1.3),xlabel='Time (thousands)',ylabel='Displacement')
    path.axhline(0,color='#a8b1b2',lw=.8)
    for label,color,style in zip(('105° midpoint','Mirrored midpoint','Lone-core drift'),colors,('-','--',':')):
        line, = path.plot([],[],label=label,color=color,lw=2.3,ls=style)
        paths.append(line)
    path.legend(loc='upper left',frameon=False,ncol=3,fontsize=9)
    path.grid(axis='y',color='#d9dddf',lw=.6)
    for axis in (pos,path):
        axis.spines[['right','top']].set_visible(False)
    pos.spines['left'].set_visible(False)
    pos.tick_params(axis='y',length=0,pad=8)
    stamp = fig.text(.115,.805,'',fontsize=11,weight='semibold')
    ticks = np.linspace(0,len(time)-1,216,dtype=int)
    writer = FFMpegWriter(fps=20,codec='libx264',extra_args=['-crf','19','-pix_fmt','yuv420p','-movflags','+faststart'])
    with writer.saving(fig,str(output),112):
        for index in np.r_[ticks,np.repeat(ticks[-1],24)]:
            stamp.set_text(f"t = {time[index]:,.0f}       Gap {lead['X2'][index]-lead['X1'][index]:.3f}"
                           f"       Left core leads by {lead['dalpha_deg'][index]:.2f}°")
            for i,(run,artist) in enumerate(zip(runs,pairs)):
                artist.set_data([run['X1'][index],run['X2'][index]],[1-i,1-i])
            # Keep the frame's current sample and show the history at 20-unit intervals.
            history = np.r_[np.arange(0,index,10),index]
            for series,line in zip(mid,paths):
                line.set_data(time[history]/1000,series[history]-series[0])
            writer.grab_frame()
    plt.close(fig)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('output',type=Path)
    render(cli.parse_args().output)
