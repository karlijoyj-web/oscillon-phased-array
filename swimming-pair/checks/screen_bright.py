"""One-body calibration for the prospective brighter-pair test."""
import argparse
import json
from pathlib import Path
import re
import struct
import subprocess

import numpy as np


def run(args, cwd):
    return subprocess.run(args, cwd=cwd, text=True, capture_output=True, check=True).stdout


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('primary', type=Path)
    cli.add_argument('out', type=Path)
    cli.add_argument('--extended', action='store_true')
    args = cli.parse_args()
    source, dest = args.primary.resolve(), args.out.resolve()
    dest.mkdir()
    fields = [(3.10, 2.40), (2.70, 2.40), (3.35, 2.60), (3.60, 2.80), (2.90, 3.00)]
    if args.extended:
        fields = [(3.60, r) for r in (3.0, 3.2, 3.4, 3.6)]
    base = (source.parent.parent/'relax_oscillon.c').read_text()
    expr = '3.10 * exp(-(r * r) / (2.0 * 2.4 * 2.4))'
    if base.count(expr) != 1: raise ValueError('Unexpected Gaussian in reference source')
    run(['cc','-O3',str(source/'make_cycle.c'),'-lm','-o','cycle'], dest)
    run(['cc','-O3',str(source/'osc2d_pair.c'),'-lm','-pthread','-o','pair'], dest)
    rows = []
    for amplitude, width in fields:
        field = dest / f'A{amplitude:.2f}_R{width:.2f}'
        field.mkdir()
        seed = field/'repo2'
        seed.mkdir()
        source_text = base.replace(expr, f'{amplitude} * exp(-(r * r) / (2.0 * {width} * {width}))')
        (field/'relax.c').write_text(source_text)
        run(['cc','-O3','relax.c','-lm','-o','relax'], field)
        report = run(['./relax','repo2/osc2d_peak.bin','repo2/osc2d_eighth.bin'], field)
        if not (seed/'osc2d_eighth.bin').exists():
            rows.append(dict(name=field.name, state='no persistent peak passed the relaxation code'))
            continue
        report += run([str(dest/'cycle')],field)
        with (field/'osc2d_cycle.bin').open('rb') as f:
            _, _, _, omega, _ = struct.unpack('<2i3d', f.read(32))
        msg = run([str(dest/'pair'),'osc2d_cycle.bin','40.174','105','112','.25','.04','400','900',
                   'single.csv','4','1'], field)
        (field/'record.txt').write_text(report+msg)
        power = float(re.search(r'\bP3=([+\-\deE.]+)',msg).group(1))
        a = np.genfromtxt(field/'single.csv', delimiter=',', names=True)
        def average(key, lo, hi):
            return a[key][(a['t']>=lo)&(a['t']<=hi)].mean()
        rows.append(dict(name=field.name, omega=omega, P=power, E=average('E1',400,900),
                         retention=average('E1',840,900)/average('E1',400,460),
                         drift=average('X1',840,900)-average('X1',400,460)))
        print(rows[-1],flush=True)
    (dest/'screen.json').write_text(json.dumps(rows, indent=2)+'\n')
