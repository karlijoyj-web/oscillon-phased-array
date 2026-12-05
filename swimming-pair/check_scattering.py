"""Rebuild the radial cycle and compare eight normalized elastic scattering ratios."""
from math import isclose, pi
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile

import numpy as np


def fields(line):
    return {name: float(value) for name, value in (entry.split('=') for entry in line.split())}


def main():
    here = Path(__file__).resolve().parent
    ref = here/'reference'
    expected = [fields(row) for row in (here/'checks/scattering-phases.txt').read_text().splitlines()]
    with tempfile.TemporaryDirectory() as temporary:
        out = Path(temporary)
        (out/'repo2').mkdir()
        shutil.copyfile(here.parent/'osc2d_eighth.bin',out/'repo2/osc2d_eighth.bin')
        for source, executable in ((ref/'make_cycle.c','cycle'), (here/'checks/scatter_modes.c','modes')):
            subprocess.run(['cc','-O3',str(source),'-lm','-o',str(out/executable)],check=True)
        subprocess.run([out/'cycle'],cwd=out,stdout=subprocess.DEVNULL,check=True)
        generated = (out/'osc2d_cycle.bin').read_bytes()
        original = (ref/'osc2d_cycle.bin').read_bytes()
        agreement = 'byte-identical'
        if generated != original:
            new = struct.unpack_from('<2i3d',generated)
            old = struct.unpack_from('<2i3d',original)
            if new[:2] != old[:2]:
                raise ValueError('Regenerated cycle has different dimensions')
            np.testing.assert_allclose(new[2:],old[2:],rtol=1e-11,atol=1e-12)
            np.testing.assert_allclose(np.frombuffer(generated,'<f8',offset=32),
                                       np.frombuffer(original,'<f8',offset=32),rtol=1e-9,atol=1e-11)
            agreement = 'numerically matching'
        cases = [(order, phase) for order in (0,1) for phase in (0,pi/4,pi/2,3*pi/4)]
        for (order, phase), saved in zip(cases,expected,strict=True):
            raw = subprocess.check_output([out/'modes',str(order),str(phase)],cwd=out,text=True)
            actual = fields(raw.splitlines()[-1])
            for key in ('m','phase','|S|','delta','argS'):
                if not isclose(actual[key],saved[key],rel_tol=2e-7,abs_tol=2e-8):
                    raise ValueError(f'order {order}, drive {phase}, {key}: {actual[key]} vs {saved[key]}')
    print(f'Regenerated a {agreement} cycle and reproduced all eight normalized partial-wave measurements.')


if __name__ == '__main__':
    main()
