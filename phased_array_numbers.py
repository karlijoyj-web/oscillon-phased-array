#!/usr/bin/env python3
"""Every number on the phased-array page, recomputed from the sweep's own files.
Reads sweep_summary.csv, runs/*_spectrum.csv and runs/*_trace.csv from the folder given as the
first argument, or from this script's own folder. Writes nothing.
Claude Opus 5.5 (Anthropic), December 1, 2026."""
import csv, math, sys
from pathlib import Path
import numpy as np
from scipy.special import jv, jn_zeros
from scipy.optimize import brentq, minimize_scalar, least_squares

B = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
M2 = 3.24
rows = list(csv.DictReader(open(B / "sweep_summary.csv")))
for r in rows:
    for k in list(r):
        if k not in ("tag", "mode"):
            r[k] = float(r[k])

def kdisc(w0, dx, dt, diag=False):
    # leapfrog in time, 5-point 4th-order Laplacian; wave along an axis or along the 45-degree diagonal
    lhs = (2.0 / dt * math.sin(1.5 * w0 * dt)) ** 2 - M2
    s, g = (1 / math.sqrt(2), 2.0) if diag else (1.0, 1.0)
    f = lambda k: g * (30 - 32 * math.cos(k * s * dx) + 2 * math.cos(2 * k * s * dx)) / (12 * dx * dx) - lhs
    return brentq(f, 1e-3, math.pi / (s * dx) - 1e-9, xtol=1e-14)
def r2(y, p): return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)
def law(ds, y, k, dl=0.0):          # A * kd * J1(kd + dl), A by least squares
    b = (k * ds) * jv(1, k * ds + dl); A = float(np.dot(y, b) / np.dot(b, b)); return A, A * b
def best(fun, lo, hi): return float(minimize_scalar(fun, bounds=(lo, hi), method="bounded", options={"xatol": 1e-11}).x)
def wobble(ds, P, k, d2):          # P = a + b * (-J0(sqrt2 k d + d2)); four point sources: b/a = 1
    g = -jv(0, math.sqrt(2) * k * ds + d2); X = np.vstack([np.ones_like(g), g]).T
    c, *_ = np.linalg.lstsq(X, P, rcond=None); return c, X @ c
def zeros(ds, y):
    return np.array([ds[i] - y[i] * (ds[i+1] - ds[i]) / (y[i+1] - y[i]) for i in range(len(ds) - 1) if y[i] * y[i+1] < 0])
def freq(t, u, t0, t1):            # corner-0 frequency: w0 and 3w0 sinusoids plus offset, least squares
    m = (t >= t0) & (t <= t1); tt, uu = t[m], u[m]
    X = lambda w: np.vstack([np.cos(w*tt), np.sin(w*tt), np.cos(3*w*tt), np.sin(3*w*tt), np.ones_like(tt)]).T
    w = min(np.linspace(1.69, 1.715, 26), key=lambda w: np.sum((X(w) @ np.linalg.lstsq(X(w), uu, rcond=None)[0] - uu) ** 2))
    c = np.linalg.lstsq(X(w), uu, rcond=None)[0]
    res = least_squares(lambda p: X(p[0]) @ p[1:] - uu, [w, *c], xtol=1e-15, ftol=1e-15)
    return res.x[0]

rng = np.random.default_rng(7)
for tag, dx, dt in (("coarse", 0.25, 0.04), ("fine", 0.16, 0.025)):
    ch = sorted([r for r in rows if abs(r["dx"] - dx) < 1e-9 and r["mode"] == "chiral"], key=lambda r: r["d"])
    ds = np.array([r["d"] for r in ch])
    y3 = np.array([r["negSumPhi_m"] for r in ch]); yb = np.array([r["negPhi_late"] for r in ch])
    yn = np.array([r["tau_late_net"] for r in ch]); P = np.array([r["P_E_tot"] for r in ch])
    w0 = float(np.mean([r["w0_live"] for r in ch])); kc = math.sqrt(9 * w0 * w0 - M2)
    ka, kg = kdisc(w0, dx, dt), kdisc(w0, dx, dt, True)
    print(f"\n===== {tag} (dx {dx}, dt {dt}), {len(ds)} sizes {ds[0]:.2f}..{ds[-1]:.2f}")
    print(f"[1] w0 {w0:.7f}, period {2*math.pi/w0:.5f}, 3w0 {3*w0:.5f} | k_cont {kc:.5f}, k_axis {ka:.5f}, k_diag {kg:.5f} | pi/k_axis {math.pi/ka:.5f}, 2pi/k_axis {2*math.pi/ka:.5f}")
    jz = jn_zeros(1, 200) / ka; jz = jz[(jz > ds[0]) & (jz < ds[-1])]
    for name, y in (("3w0", y3), ("broadband", yb), ("tau_net", yn)):
        z = zeros(ds, y)
        print(f"[2] sign changes {name:9s} {np.round(z, 3)}, gaps {np.round(np.diff(z), 3)}, minus J1(k_axis d) zeros {np.round(z - jz, 3)}")
    print(f"[2] J1(k_axis d) zeros {np.round(jz, 3)}")
    for name, y in (("3w0", y3), ("broadband", yb), ("tau_net", yn)):
        A1, p1 = law(ds, y, ka)
        dl = best(lambda x: np.sum((y - law(ds, y, ka, x)[1]) ** 2), 0.0, 0.8); A2, p2 = law(ds, y, ka, dl)
        kf = best(lambda x: np.sum((y - law(ds, y, x)[1]) ** 2), ka - 0.06, ka + 0.06); A3, p3 = law(ds, y, kf)
        A0, p0 = law(ds, y, kc)
        print(f"[3] fit to {name:9s}: A only R2 {r2(y,p1):.4f} | A,delta R2 {r2(y,p2):.5f} delta {dl:.4f} rad = {dl/ka:.4f} in d, A {A2:.4e} | A,k R2 {r2(y,p3):.5f} k {kf:.4f} | A only at k_cont R2 {r2(y,p0):.4f}")
        if name == "3w0":
            p3w = p2; A3w = A2; dl3 = dl; kf3 = kf
            print(f"[3] the 3w0-fitted (A,delta) curve scored on the broadband dots R2 {r2(yb, p2):.4f}, on tau_net {r2(yn, p2):.4f}")
    rt = y3 - p3w; bt = [best(lambda x: np.sum(((p3w + e) - law(ds, p3w + e, ka, x)[1]) ** 2), dl3 - 0.4, dl3 + 0.4)
                         for e in (rng.choice(rt, len(rt)) for _ in range(1000))]
    print(f"[3] delta bootstrap sd {np.std(bt):.4f}")
    rip = yb - y3
    print(f"[4] broadband minus 3w0: at {ds[0]:.2f} {rip[0]:+.2e}, mean {rip.mean():+.2e}, range {rip.min():+.2e}..{rip.max():+.2e}")
    i, j = int(np.argmax(y3)), int(np.argmin(y3)); print(f"[4] 3w0 max {y3[i]:+.3e} at {ds[i]:.2f}, min {y3[j]:+.3e} at {ds[j]:.2f}; broadband max {yb.max():+.3e} at {ds[np.argmax(yb)]:.2f}, min {yb.min():+.3e} at {ds[np.argmin(yb)]:.2f}")
    for thr in (1e-5,):
        m = np.abs(yb) > thr; bal = yn[m] / yb[m]
        print(f"[5] tau_net/(-Phi_L) where |-Phi_L| > {thr:.0e}: {bal.min():.4f}..{bal.max():.4f} over {m.sum()} sizes")
    # mean power predicts A
    print(f"[6] mean 3w0 power {P.mean():.4e}, range {P.min():.4e}..{P.max():.4e} (+-{(P.max()-P.min())/2/P.mean():.2%}); mean P/(3w0) {P.mean()/(3*w0):.4e} vs fitted A {A3w:.4e} (ratio {A3w/(P.mean()/(3*w0)):.4f})")
    d2 = best(lambda x: np.sum((P - wobble(ds, P, kg, x)[1]) ** 2), 0.0, 0.8); c, pp = wobble(ds, P, kg, d2)
    rp = P - pp; bp = [best(lambda x: np.sum(((pp + e) - wobble(ds, pp + e, kg, x)[1]) ** 2), d2 - 0.6, d2 + 0.6)
                      for e in (rng.choice(rp, len(rp)) for _ in range(1000))]
    print(f"[7] power wobble with k_diag: phase {d2:.4f} (bootstrap sd {np.std(bp):.4f}), b/a {c[1]/c[0]:.4f}, R2 {r2(P, pp):.5f}")
    for lab, fd in (("phase = torque delta", dl3), ("phase = sqrt2 * delta", math.sqrt(2) * dl3)):
        c, pp2 = wobble(ds, P, kg, fd); print(f"[7] {lab} ({fd:.4f}): R2 {r2(P, pp2):.4f}, b/a {c[1]/c[0]:.4f}")
    c, pp3 = wobble(ds, P, ka, 0.0); print(f"[7] (for contrast) k_axis, phase 0: R2 {r2(P, pp3):.4f}")
    for dd in (24.8, 25.4, 26.0, 26.5):
        tr = np.loadtxt(B / f"runs/{tag[0]}_chiral_{dd:.2f}_trace.csv", delimiter=",", skiprows=1)
        wa, wb = freq(tr[:, 0], tr[:, 3], 200, 395), freq(tr[:, 0], tr[:, 3], 400, 600)
        print(f"[8] corner-0 frequency at d {dd:.2f}: 200-395 {wa:.7f}, 400-600 {wb:.7f}, change {wb-wa:+.1e}")
    print(f"[8] rise in w0 that would move the zeros by delta: {(dl3/25.65)/(9*w0/kc):.5f}")
    # slow oscillation in the flux and the inside angular momentum
    for dd in (24.8, 25.4, 26.0):
        tr = np.loadtxt(B / f"runs/{tag[0]}_chiral_{dd:.2f}_trace.csv", delimiter=",", skiprows=1)
        t, L, ph = tr[:, 0], tr[:, 1], tr[:, 2]; m = (t >= 200) & (t <= 600); tt = t[m]
        nb = int(round((2 * math.pi / w0) / 0.8)); sm = lambda a: np.convolve(a[m], np.ones(nb) / nb, mode="same")
        ps, Ls = sm(ph), sm(L); Ls = Ls - np.polyval(np.polyfit(tt, Ls, 1), tt)
        def amp(sig, per):
            w = 2 * math.pi / per; X = np.vstack([np.cos(w*tt), np.sin(w*tt), np.ones_like(tt)]).T
            c = np.linalg.lstsq(X, sig, rcond=None)[0]; return math.hypot(c[0], c[1])
        pers = np.linspace(30, 150, 1201)
        pf = pers[np.argmax([amp(ps, p) for p in pers])]; pl = pers[np.argmax([amp(Ls, p) for p in pers])]
        print(f"[9] d {dd:.2f}: slow period in Phi_L(t) {pf:.1f} (amplitude {amp(ps, pf):.1e}), in L_disk(t) {pl:.1f}")
    # mode spectrum: four-point shape, hands, m = +-1, comb share and the mirror leak
    rs = []
    for r in ch:
        sp = np.loadtxt(B / f"runs/{tag[0]}_chiral_{r['d']:.2f}_spectrum.csv", delimiter=",", skiprows=1)
        mm = sp[:, 0].astype(int); ph = sp[:, 1]; mk = (mm % 4) == 3; mc = mm[mk]
        rs.append(np.corrcoef(ph[mk], mc * jv(mc, ka * r["d"] / math.sqrt(2)) ** 2)[0, 1])
    rs = np.array(rs); print(f"[10] r with m J_m(k_axis R)^2: {rs.min():.4f}..{rs.max():.4f}, mean {rs.mean():.4f}, at 25.40 {rs[np.argmin(abs(ds-25.4))]:.4f}")
    for dd in (25.4, 26.0):
        r = [x for x in ch if abs(x["d"] - dd) < 1e-9][0]
        sp = np.loadtxt(B / f"runs/{tag[0]}_chiral_{dd:.2f}_spectrum.csv", delimiter=",", skiprows=1)
        mm = sp[:, 0].astype(int); ph = sp[:, 1]; pe = sp[:, 2]; tot = np.abs(ph).sum()
        cw = abs(r["recoil_neg_m"]) / (abs(r["recoil_pos_m"]) + abs(r["recoil_neg_m"]))
        im1 = np.where(mm == -1)[0][0]; top = np.argmax(np.abs(ph))
        print(f"[11] d {dd:.2f}: CW modes {100*cw:.1f}% / CCW {100*(1-cw):.1f}% of |Phi_L(m)| | CW share of energy flux within m=+-1 {50*(1-r['m1_asym']):.5f}% "
              f"| comb share {100*np.abs(ph[(mm % 4) == 3]).sum()/tot:.5f}% | m=+-1 share of |Phi_L| {100*(abs(ph[im1])+abs(ph[mm==1][0]))/tot:.4f}% | largest m {mm[top]}, {abs(ph[top])/abs(ph[im1]):.0f}x m=-1")
    # controls
    for r in rows:
        if abs(r["dx"] - dx) < 1e-9 and r["mode"] != "chiral":
            ex = ""
            if r["mode"] == "mirror":
                p = [x for x in ch if abs(x["d"] - r["d"]) < 1e-9][0]
                ex = f" | mirror/chiral -Phi_L {r['negPhi_late']/p['negPhi_late']:+.8f}, 3w0 {r['negSumPhi_m']/p['negSumPhi_m']:+.8f}, tau_net {r['tau_late_net']/p['tau_late_net']:+.6f}"
            print(f"[12] {r['mode']:7s} d {r['d']:.2f}: -Phi_L {r['negPhi_late']:+.1e}{ex}")
    print(f"[12] corner-0 centroid drift by t=600: {min(r['drift_c0'] for r in ch):.4f}..{max(r['drift_c0'] for r in ch):.4f}")
    te = np.array([r["negPhi_early"] for r in ch])
    print(f"[13] mean over sizes: early (75-175) -Phi_L {te.mean():+.2e}; late (400-600) -Phi_L {yb.mean():+.2e}, 3w0 {y3.mean():+.2e}")
    r254 = [x for x in ch if abs(x["d"] - 25.4) < 1e-9][0]
    print(f"[13] d 25.40 early tau (OLS slope, 75-175) {r254['tau_early']:+.6e}")
    rp_ = max(ch, key=lambda r: r["negPhi_late"]); E = rp_["E0_bub"]; I = 2 * E * rp_["d"] ** 2
    print(f"[14] rigid square at largest broadband torque {rp_['negPhi_late']:.3e} (d {rp_['d']:.2f}): I {I:.4e}, turn by t=600 {math.degrees(0.5*rp_['negPhi_late']/I*600**2):.5f} deg, 1 deg takes t {math.sqrt(2*math.radians(1)*I/rp_['negPhi_late']):.0f}")
