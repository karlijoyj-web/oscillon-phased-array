#!/usr/bin/env python3
"""
Comprehensive audit of the unified 2D 4-oscillon phased-array double-grid sweep.
Uses the E = 259.8 oscillon on both dx=0.25 (368x368) and dx=0.16 (575x575),
evaluated over the post-transient window T in [400, 600].
"""
import csv
import math
import json
from pathlib import Path
import numpy as np
from scipy.special import jv

BASE = Path(__file__).resolve().parent
M2 = 3.24


def discrete_k3(w0, dx, dt):
    """Exact 2D 4th-order Laplacian + Velocity Verlet wavenumber along axis (and avg over angles)."""
    w3 = 3.0 * w0
    lhs = (2.0 / dt * math.sin(0.5 * w3 * dt)) ** 2 - M2
    # Axis dispersion: [30 - 32 cos(k dx) + 2 cos(2 k dx)] / (12 dx^2) = lhs
    # Solve by Newton/bisection
    lo, hi = 0.1, math.pi / dx - 1e-4
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        val = (30.0 - 32.0 * math.cos(mid * dx) + 2.0 * math.cos(2.0 * mid * dx)) / (12.0 * dx * dx)
        if val < lhs:
            lo = mid
        else:
            hi = mid
    k_axis = 0.5 * (lo + hi)
    # Diagonal (45 deg): kx = ky = k / sqrt(2)
    lo, hi = 0.1, math.sqrt(2.0) * math.pi / dx - 1e-4
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        q = mid / math.sqrt(2.0)
        val = 2.0 * (30.0 - 32.0 * math.cos(q * dx) + 2.0 * math.cos(2.0 * q * dx)) / (12.0 * dx * dx)
        if val < lhs:
            lo = mid
        else:
            hi = mid
    k_diag = 0.5 * (lo + hi)
    return k_axis, k_diag


def load_summary():
    rows = []
    with open(BASE / "sweep_summary.csv") as f:
        for r in csv.DictReader(f):
            row = {k: (float(v) if k not in ("tag", "mode") else v) for k, v in r.items()}
            rows.append(row)
    return rows


def graf_identity_check(k3, d):
    R = d / math.sqrt(2.0)
    ms = np.arange(-201, 202, 4)  # m == -1 (mod 4)
    lhs = np.sum(ms * (jv(ms, k3 * R) ** 2))
    rhs = -0.25 * (k3 * d) * jv(1, k3 * d)
    return lhs, rhs, abs(lhs - rhs) / (abs(rhs) + 1e-30)


def fit_kd_j1(ds, ys, k3):
    basis = (k3 * ds) * jv(1, k3 * ds)
    amp = np.dot(ys, basis) / np.dot(basis, basis)
    pred = amp * basis
    ss_res = np.sum((ys - pred) ** 2)
    ss_tot = np.sum((ys - np.mean(ys)) ** 2)
    r2 = 1.0 - ss_res / ss_tot
    rmse = math.sqrt(np.mean((ys - pred) ** 2))
    return amp, r2, rmse, pred


def check_spectrum(spec_path, d, k3):
    data = np.loadtxt(spec_path, delimiter=",", skiprows=1)
    ms = data[:, 0].astype(int)
    phi_m = data[:, 1]
    pe_m = data[:, 2]
    R = d / math.sqrt(2.0)
    mask = ((ms % 4) + 4) % 4 == 3  # m == -1 (mod 4)
    m_comb = ms[mask]
    y_pde = phi_m[mask]
    y_th = m_comb * (jv(m_comb, k3 * R) ** 2)
    r_corr = float(np.corrcoef(y_pde, y_th)[0, 1])
    # Top 5 modes by |Phi_L(m)|
    order = np.argsort(np.abs(y_pde))[::-1][:6]
    top_modes = [(int(m_comb[i]), float(y_pde[i])) for i in order]
    # m = +1 and m = -1
    idx_p1 = np.where(ms == 1)[0][0]
    idx_m1 = np.where(ms == -1)[0][0]
    ratio_dom_m1 = abs(y_pde[order[0]]) / (abs(phi_m[idx_m1]) + 1e-30)
    return r_corr, top_modes, float(phi_m[idx_m1]), float(phi_m[idx_p1]), float(ratio_dom_m1)


def main():
    rows = load_summary()
    out = {}

    for label, dx_val, tag in [("coarse_0.25", 0.25, "c"), ("fine_0.16", 0.16, "f")]:
        print(f"\n================ {label} (dx={dx_val}) ================")
        ch = sorted([r for r in rows if abs(r["dx"] - dx_val) < 1e-6 and r["mode"] == "chiral"], key=lambda x: x["d"])
        ch17 = [r for r in ch if r["d"] <= 26.401]
        ds = np.array([r["d"] for r in ch])
        ds17 = np.array([r["d"] for r in ch17])

        w0 = np.mean([r["w0_live"] for r in ch])
        dt = ch[0]["dt"]
        k3_cont = math.sqrt(9.0 * w0 * w0 - M2)
        k3_ax, k3_dg = discrete_k3(w0, dx_val, dt)
        print(f"Live 2D w0 = {w0:.6f}, T0 = {2*math.pi/w0:.6f}, E0 = {ch[0]['E0_bub']:.3f}, E1 = {np.mean([r['E1_bub'] for r in ch]):.3f}, max_drift = {max(r['drift_c0'] for r in ch):.5f}")
        print(f"k3_cont = {k3_cont:.6f} (lam3={2*math.pi/k3_cont:.5f}) | k3_axis = {k3_ax:.6f} (lam3={2*math.pi/k3_ax:.5f}) | k3_diag = {k3_dg:.6f}")

        # Early vs late mean offset over the first run's 17 spacings [24.8, 26.4]
        e_tau17 = np.array([r["tau_early"] for r in ch17])
        l_ols17 = np.array([r["tau_late_ols"] for r in ch17])
        l_net17 = np.array([r["tau_late_net"] for r in ch17])
        l_phi17 = np.array([r["negPhi_late"] for r in ch17])
        l_sum17 = np.array([r["negSumPhi_m"] for r in ch17])
        print(f"17-pt [24.8..26.4] mean offset:")
        print(f"  Early [75,175]  tau_ols = {e_tau17.mean():+.4e}  (min={e_tau17.min():+.3e}, max={e_tau17.max():+.3e})")
        print(f"  Late  [400,600] tau_ols = {l_ols17.mean():+.4e}  (min={l_ols17.min():+.3e}, max={l_ols17.max():+.3e})")
        print(f"  Late  [400,600] tau_net = {l_net17.mean():+.4e}  (min={l_net17.min():+.3e}, max={l_net17.max():+.3e})")
        print(f"  Late  [400,600] -Phi_L  = {l_phi17.mean():+.4e}  (min={l_phi17.min():+.3e}, max={l_phi17.max():+.3e})")
        print(f"  Late  [400,600] -Sum_m  = {l_sum17.mean():+.4e}  (min={l_sum17.min():+.3e}, max={l_sum17.max():+.3e})")

        # Graf kd*J1(kd) fits across all 18 spacings using ZERO-FREE-k3 (cont, axis, and best-fit k3 check)
        l_phi = np.array([r["negPhi_late"] for r in ch])
        l_net = np.array([r["tau_late_net"] for r in ch])
        l_ols = np.array([r["tau_late_ols"] for r in ch])
        l_sum = np.array([r["negSumPhi_m"] for r in ch])
        for kname, kval in [("k3_cont", k3_cont), ("k3_axis", k3_ax), ("k3_diag", k3_dg)]:
            amp_p, r2_p, rmse_p, _ = fit_kd_j1(ds, l_phi, kval)
            amp_n, r2_n, rmse_n, _ = fit_kd_j1(ds, l_net, kval)
            amp_o, r2_o, rmse_o, _ = fit_kd_j1(ds, l_ols, kval)
            print(f"  Graf 1-param fit ({kname}={kval:.5f}): R2(-Phi_L)={r2_p:.5f}, R2(tau_net)={r2_n:.5f}, R2(tau_ols)={r2_o:.5f} | A={amp_p:+.4e}")

        # Print per-d table
        print("\n  d     | tau_early   | tau_ols_late | tau_net_late | -Phi_L_late  | -Sum_m       | net/Phi | m1_asym   | m1_share | c4_frac  | r_64m")
        r_corrs = []
        for r in ch:
            sp = BASE / f"runs/{tag}_chiral_{r['d']:.2f}_spectrum.csv"
            rc, topm, fm1, fp1, dom_rat = check_spectrum(sp, r["d"], k3_ax)
            r_corrs.append(rc)
            bal = r["tau_late_net"] / r["negPhi_late"] if abs(r["negPhi_late"]) > 3e-6 else float("nan")
            print(f"  {r['d']:5.2f} | {r['tau_early']:+11.4e} | {r['tau_late_ols']:+12.4e} | {r['tau_late_net']:+12.4e} | {r['negPhi_late']:+12.4e} | {r['negSumPhi_m']:+12.4e} | {bal:7.3f} | {r['m1_asym']:+9.6f} | {r['m1_L_share']:8.6f} | {r['c4_frac']:.6f} | {rc:.4f}")

        # Find strongest positive and negative spacings
        pos_row = max(ch, key=lambda r: r["negPhi_late"])
        neg_row = min(ch, key=lambda r: r["negPhi_late"])
        print(f"\n  Strongest +recoil (CW beam):  d={pos_row['d']:.2f} -> -Phi_L={pos_row['negPhi_late']:+.4e}, tau_net={pos_row['tau_late_net']:+.4e}, tau_ols={pos_row['tau_late_ols']:+.4e}, net_hand={pos_row['net_hand']:.4f}")
        print(f"  Strongest -recoil (CCW beam): d={neg_row['d']:.2f} -> -Phi_L={neg_row['negPhi_late']:+.4e}, tau_net={neg_row['tau_late_net']:+.4e}, tau_ols={neg_row['tau_late_ols']:+.4e}, net_hand={neg_row['net_hand']:.4f}")
        for tag_ext, rr in [("POS_PEAK", pos_row), ("NEG_TROUGH", neg_row)]:
            sp = BASE / f"runs/{tag}_chiral_{rr['d']:.2f}_spectrum.csv"
            rc, topm, fm1, fp1, dom_rat = check_spectrum(sp, rr["d"], k3_ax)
            cw_pct = 100.0 * abs(rr["recoil_neg_m"]) / (abs(rr["recoil_pos_m"]) + abs(rr["recoil_neg_m"]))
            ccw_pct = 100.0 * abs(rr["recoil_pos_m"]) / (abs(rr["recoil_pos_m"]) + abs(rr["recoil_neg_m"]))
            print(f"    {tag_ext} d={rr['d']:.2f}: CW_beam={cw_pct:.1f}% ({-rr['recoil_neg_m']:+.3e}), CCW_beam={ccw_pct:.1f}% ({-rr['recoil_pos_m']:+.3e}), m1_asym={rr['m1_asym']:+.6f}, m1_share={100*rr['m1_L_share']:.4f}%, dom/m1={dom_rat:.1f}x, r_64={rc:.4f}, top3={topm[:3]}")

        # Controls & Mirror check
        print("\n  Controls & Mirror:")
        for r in rows:
            if abs(r["dx"] - dx_val) < 1e-6 and r["mode"] != "chiral":
                extra = ""
                if r["mode"] == "mirror":
                    partner = [x for x in ch if abs(x["d"] - r["d"]) < 1e-6][0]
                    rat_phi = r["negPhi_late"] / partner["negPhi_late"]
                    rat_tau = r["tau_late_net"] / partner["tau_late_net"]
                    extra = f" | mirror/chiral: -Phi_L={rat_phi:+.7f}, tau_net={rat_tau:+.7f}"
                print(f"    {r['mode']:8s} d={r['d']:.2f}: tau_net={r['tau_late_net']:+.3e}, -Phi_L={r['negPhi_late']:+.3e}, m1_asym={r['m1_asym']:+.6f}{extra}")

        # Zero crossings of -Phi_L vs J1(k3_ax * d)
        z_pde = []
        for a, b in zip(ch[:-1], ch[1:]):
            if a["negPhi_late"] * b["negPhi_late"] <= 0:
                dz = a["d"] - a["negPhi_late"] * (b["d"] - a["d"]) / (b["negPhi_late"] - a["negPhi_late"])
                z_pde.append(dz)
        # J1 zeros near [24.8, 26.5]
        z_j1 = []
        d_fine = np.linspace(24.8, 26.5, 17001)
        j_vals = jv(1, k3_ax * d_fine)
        for i in range(len(d_fine) - 1):
            if j_vals[i] * j_vals[i + 1] <= 0:
                z_j1.append(0.5 * (d_fine[i] + d_fine[i + 1]))
        print(f"  Zero crossings (-Phi_L): {[round(x, 3) for x in z_pde]}")
        print(f"  Zero crossings J1(k_ax*d): {[round(x, 3) for x in z_j1]}")

        # Rotation angle by T=600 at peak
        E_bub = pos_row["E0_bub"]
        I_sq = 4.0 * E_bub * (pos_row["d"] / math.sqrt(2.0)) ** 2  # 2 * E_bub * d^2
        # Wait: tau = dL/dt = I * alpha -> dtheta = 0.5 * (tau / I) * T^2
        tau_pk = abs(pos_row["negPhi_late"])
        deg_600 = math.degrees(0.5 * (tau_pk / I_sq) * (600.0 ** 2))
        t_1deg = math.sqrt(2.0 * math.radians(1.0) * I_sq / tau_pk)
        print(f"  Rigid-square moment of inertia I = {I_sq:.1f} -> turn by T=600: {deg_600:.5f} deg (1 deg takes T={t_1deg:.0f})")

        out[label] = {
            "dx": dx_val, "dt": dt, "w0": w0, "k3_cont": k3_cont, "k3_axis": k3_ax, "k3_diag": k3_dg,
            "pos_d": pos_row["d"], "neg_d": neg_row["d"],
            "pos_negPhi": pos_row["negPhi_late"], "neg_negPhi": neg_row["negPhi_late"],
            "mean_r_64": float(np.mean(r_corrs)), "z_pde": z_pde, "z_j1": z_j1,
        }

    # Check Graf identity numerically
    lhs, rhs, rel = graf_identity_check(out["fine_0.16"]["k3_axis"], out["fine_0.16"]["pos_d"])
    print(f"\nGraf's Addition Theorem check at fine peak: LHS={lhs:.12f}, RHS={rhs:.12f}, rel_err={rel:.2e}")

    with open(BASE / "audit_metrics.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
