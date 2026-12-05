"""Scattering off the time-averaged curvature of the archived 720-phase cycle."""
import argparse
from pathlib import Path
import struct

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import jv, jvp, yv, yvp


def one_phase(k, order, potential, match):
    # The regular solution starts as J_m(k_local r) inside a smooth core.
    r0 = 1e-4
    k0 = np.sqrt(k*k-potential(0))
    init = [jv(order,k0*r0), k0*jvp(order,k0*r0)]
    def rhs(r, y):
        return [y[1], -y[1]/r - (k*k-order**2/r**2-potential(r))*y[0]]
    sol = solve_ivp(rhs, (r0, match), init, method='DOP853', rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise ValueError(sol.message)
    j, y = jv(order,k*match), yv(order,k*match)
    jr, yr = k*jvp(order,k*match), k*yvp(order,k*match)
    a, b = np.linalg.solve([[j,y],[jr,yr]], sol.y[:,-1])
    return np.angle((a-1j*b)/(a+1j*b))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cycle', type=Path)
    args=parser.parse_args()
    with args.cycle.open('rb') as source:
        m, n, dr, w, period = struct.unpack('<2i3d',source.read(32))
        u = np.fromfile(source,dtype='<f8',count=m*n).reshape(m,n)
    r = dr*np.arange(n)
    curvature = CubicSpline(r, np.mean(-0.90*u**2+0.15*u**4, axis=0))
    k = np.sqrt((3*w)**2 - 3.24)
    for order in (0,1):
        for match in (18,24,30):
            print(f'm={order} R={match} argS={one_phase(k,order,curvature,match):.8f}')
    print(f'Eikonal argS={-curvature.integrate(0,30)/k:.8f} at k={k:.8f}')
