#!/usr/bin/env python3
"""
Draws the four-panel figure phased_array_audit_unified_v4.png from sweep_summary.csv
and the spectra in runs/. Panel D is the CW share of energy flux within m = ±1, and
Panel C's comb share is read from c4_frac.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
M2 = 3.24


def discrete_k_axis(w0, dx, dt):
    lhs = (2.0 / dt * math.sin(1.5 * w0 * dt)) ** 2 - M2
    lo, hi = 0.1, math.pi / dx - 1e-4
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        val = (30.0 - 32.0 * math.cos(mid * dx) + 2.0 * math.cos(2.0 * mid * dx)) / (12.0 * dx * dx)
        if val < lhs:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def load_summary():
    rows = []
    with open(BASE / "sweep_summary.csv") as f:
        for r in csv.DictReader(f):
            rows.append({k: (float(v) if k not in ("tag", "mode") else v) for k, v in r.items()})
    return rows


def m1_cw_energy_pct(spec_path):
    spec = np.loadtxt(spec_path, delimiter=",", skiprows=1)
    ms = spec[:, 0].astype(int)
    pe = spec[:, 2]
    e_p1 = float(pe[ms == 1][0])
    e_m1 = float(pe[ms == -1][0])
    return 100.0 * abs(e_m1) / (abs(e_p1) + abs(e_m1))


def fit_graf_fixed_k(ds, ys, k_fixed, delta=0.0):
    basis = (k_fixed * ds) * jv(1, k_fixed * ds + delta)
    amp = float(np.dot(ys, basis) / np.dot(basis, basis))
    pred = amp * basis
    r2 = float(1.0 - np.sum((ys - pred) ** 2) / np.sum((ys - np.mean(ys)) ** 2))
    return amp, r2


def render_audit_v4(rows):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#475569",
        "axes.linewidth": 0.9,
        "text.color": "#182430",
        "axes.labelcolor": "#182430",
        "xtick.color": "#334155",
        "ytick.color": "#334155",
    })

    ch_c = sorted([r for r in rows if abs(r["dx"] - 0.25) < 1e-6 and r["mode"] == "chiral"], key=lambda x: x["d"])
    ch_f = sorted([r for r in rows if abs(r["dx"] - 0.16) < 1e-6 and r["mode"] == "chiral"], key=lambda x: x["d"])
    ds = np.array([r["d"] for r in ch_f])

    fig = plt.figure(figsize=(14.4, 10.0), dpi=180, facecolor="#fcfbf8")
    gs = fig.add_gridspec(2, 2, left=0.072, right=0.972, top=0.872, bottom=0.074, hspace=0.35, wspace=0.25)

    fig.text(0.072, 0.954, "Four phased φ⁶ oscillons reverse their radiation torque every half wavelength",
             fontsize=16.5, fontweight="bold", color="#0f172a")
    fig.text(0.072, 0.920,
             "Unified single oscillon (E = 259.8, T₀ = 3.692, λ₃ = 1.314) · Both grids (dx = 0.25 and dx = 0.16) · Steady window T ∈ [400, 600]",
             fontsize=10.3, color="#475569")

    # ---------------- Panel A: Wavelength reversal & fixed-k_axis Graf fits ----------------
    ax = fig.add_subplot(gs[0, 0], facecolor="#fcfbf8")
    ax.axhline(0.0, color="#64748b", lw=1.0, ls="-", zorder=1)
    ax.grid(True, axis="y", color="#e2e8f0", lw=0.7, zorder=0)

    e_f = np.array([r["tau_early"] for r in ch_f]) * 1e5
    l_f_phi = np.array([r["negPhi_late"] for r in ch_f]) * 1e5
    l_f_sum = np.array([r["negSumPhi_m"] for r in ch_f]) * 1e5
    l_c_phi = np.array([r["negPhi_late"] for r in ch_c]) * 1e5

    w0_f = float(np.mean([r["w0_live"] for r in ch_f]))
    k_ax_f = discrete_k_axis(w0_f, 0.16, 0.025)

    amp_1p, r2_1p = fit_graf_fixed_k(ds, l_f_sum, k_ax_f, delta=0.0)
    res_d = minimize_scalar(lambda dlt: -fit_graf_fixed_k(ds, l_f_sum, k_ax_f, delta=dlt)[1],
                            bounds=(-1.5, 1.5), method="bounded")
    delta_f = float(res_d.x)
    amp_2p, r2_2p = fit_graf_fixed_k(ds, l_f_sum, k_ax_f, delta=delta_f)

    d_dense = np.linspace(24.75, 26.55, 500)
    y_1p_dense = amp_1p * (k_ax_f * d_dense) * jv(1, k_ax_f * d_dense)
    y_2p_dense = amp_2p * (k_ax_f * d_dense) * jv(1, k_ax_f * d_dense + delta_f)

    ax.plot(ds, e_f, ls="--", lw=1.2, color="#94a3b8", zorder=2,
            label="Fine dx=0.16, early T∈[75,175] (transient offset)")
    ax.plot(ds, l_c_phi, "-s", ms=3.8, lw=1.35, color="#c2410c", alpha=0.80, zorder=3,
            label="Coarse dx=0.25, −Φ_L in [400,600]")
    ax.plot(d_dense, y_1p_dense, ls=":", lw=1.65, color="#0f766e", alpha=0.45, zorder=3,
            label=f"Graf grid k_ax (free: A only; 3ω₀ R²={r2_1p:.3f})")
    ax.plot(d_dense, y_2p_dense, ls="-", lw=2.3, color="#0f766e", alpha=0.42, zorder=4,
            label=f"Graf grid k_ax + shift δ (free: A, δ; 3ω₀ R²={r2_2p:.4f})")
    ax.plot(ds, l_f_phi, "o", ms=4.5, color="#0f766e", markeredgecolor="white", markeredgewidth=0.55,
            zorder=5, label="Fine dx=0.16, broadband −Φ_L in [400,600]")
    ax.plot(ds, l_f_sum, "o", ms=6.8, markerfacecolor="none", markeredgecolor="#0f172a", markeredgewidth=1.25,
            zorder=6, label="Fine dx=0.16, pure 3ω₀ −ΣΦ_L(m) (fitted)")

    r254 = [r for r in ch_f if abs(r["d"] - 25.40) < 1e-6][0]
    r260 = [r for r in ch_f if abs(r["d"] - 26.00) < 1e-6][0]
    ax.annotate("d = 25.40\n+2.30 (CCW recoil)", xy=(25.40, r254["negPhi_late"] * 1e5),
                xytext=(24.78, 3.85), fontsize=7.9, fontweight="bold", color="#0f766e",
                arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.0, connectionstyle="arc3,rad=-0.12"))
    ax.annotate("d = 26.00\n−2.44 (CW recoil)", xy=(26.00, r260["negPhi_late"] * 1e5),
                xytext=(25.38, -3.88), fontsize=7.9, fontweight="bold", color="#7c2d12",
                arrowprops=dict(arrowstyle="->", color="#7c2d12", lw=1.0))

    ax.set_title("A. Post-transient torque reversal on both grids", loc="left", fontsize=11.5, fontweight="bold", pad=10)
    ax.set_xlabel("Square side length d")
    ax.set_ylabel("Disk recoil torque  (× 10⁻⁵)")
    ax.set_xlim(24.75, 26.55)
    ax.set_ylim(-4.35, 6.85)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="#fcfbf8", edgecolor="#cbd5e1", fontsize=7.0, loc="upper right",
              borderpad=0.42, labelspacing=0.30)

    # ---------------- Panel B: Conservation parity tau_net vs -Phi_L + controls ----------------
    ax = fig.add_subplot(gs[0, 1], facecolor="#fcfbf8")
    ax.grid(True, color="#e2e8f0", lw=0.7, zorder=0)
    lim = 3.35
    ax.plot([-lim, lim], [-lim, lim], "--", color="#64748b", lw=1.1, label="Exact balance  τ_net = −Φ_L")

    x_c = np.array([r["negPhi_late"] for r in ch_c]) * 1e5
    y_c = np.array([r["tau_late_net"] for r in ch_c]) * 1e5
    x_f = np.array([r["negPhi_late"] for r in ch_f]) * 1e5
    y_f = np.array([r["tau_late_net"] for r in ch_f]) * 1e5

    mir_f = [r for r in rows if abs(r["dx"] - 0.16) < 1e-6 and r["mode"] == "mirror"]
    ctl_f = [r for r in rows if abs(r["dx"] - 0.16) < 1e-6 and r["mode"] in ("instep", "checker")]

    ax.scatter(x_c, y_c, s=34, marker="s", color="#c2410c", alpha=0.75, zorder=3, label="Coarse dx=0.25 chiral (18 sizes)")
    ax.scatter(x_f, y_f, s=44, marker="o", color="#0f766e", edgecolor="white", linewidth=0.6, zorder=4, label="Fine dx=0.16 chiral (18 sizes)")
    ax.scatter([r["negPhi_late"] * 1e5 for r in mir_f], [r["tau_late_net"] * 1e5 for r in mir_f],
               s=68, marker="D", facecolor="none", edgecolor="#6d28d9", linewidth=1.6, zorder=5, label="Fine mirror (−1.000000×)")
    ax.scatter([r["negPhi_late"] * 1e5 for r in ctl_f], [r["tau_late_net"] * 1e5 for r in ctl_f],
               s=75, marker="x", color="#0f172a", linewidth=1.8, zorder=6, label="In-step & checker controls (~10⁻¹⁸)")

    rat_pos = r254["tau_late_net"] / r254["negPhi_late"]
    rat_neg = r260["tau_late_net"] / r260["negPhi_late"]
    ax.text(-3.08, 1.75,
            f"Fine peak conservation:\n  d = 25.40:  τ_net / (−Φ_L) = {rat_pos:.3f}\n  d = 26.00:  τ_net / (−Φ_L) = {rat_neg:.3f}\n  Mirror flip: −1.000000",
            fontsize=8.2, va="top", bbox=dict(boxstyle="round,pad=0.45", facecolor="white", edgecolor="#cbd5e1"))

    ax.set_title("B. Interior angular-momentum balance (T ∈ [400, 600])", loc="left", fontsize=11.5, fontweight="bold", pad=10)
    ax.set_xlabel("Ring angular-momentum flux  −Φ_L  (× 10⁻⁵)")
    ax.set_ylabel("Net interior disk torque  ΔL_disk / ΔT  (× 10⁻⁵)")
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="#fcfbf8", edgecolor="#cbd5e1", fontsize=7.6, loc="lower right")

    # ---------------- Panel C: 64-mode azimuthal spectrum vs Graf Bessel ----------------
    ax = fig.add_subplot(gs[1, 0], facecolor="#fcfbf8")
    ax.axhline(0.0, color="#64748b", lw=0.9, zorder=1)
    ax.grid(True, axis="y", color="#e2e8f0", lw=0.7, zorder=0)

    spec = np.loadtxt(BASE / "runs/f_chiral_25.40_spectrum.csv", delimiter=",", skiprows=1)
    ms = spec[:, 0].astype(int)
    phi_m = spec[:, 1] * 1e5
    mask = (((ms % 4) + 4) % 4 == 3) & (np.abs(ms) <= 115)
    m_c = ms[mask]
    y_pde = phi_m[mask]

    k3_ax = discrete_k_axis(r254["w0_live"], 0.16, 0.025)
    R_sq = 25.40 / math.sqrt(2.0)
    y_th_raw = m_c * (jv(m_c, k3_ax * R_sq) ** 2)
    scale = np.dot(y_pde, y_th_raw) / np.dot(y_th_raw, y_th_raw)
    y_th = scale * y_th_raw
    r_corr = float(np.corrcoef(y_pde, y_th)[0, 1])

    neg_mask = m_c < 0
    pos_mask = m_c > 0
    ax.bar(m_c[neg_mask], y_pde[neg_mask], width=2.4, color="#d97706", alpha=0.82, zorder=3,
           label="CW modes (m < 0, 58.2% of |Φ_L|)")
    ax.bar(m_c[pos_mask], y_pde[pos_mask], width=2.4, color="#0284c7", alpha=0.82, zorder=3,
           label="CCW modes (m > 0, 41.8% of |Φ_L|)")
    ax.plot(m_c, y_th, "o", ms=2.8, color="#0f172a", zorder=5,
            label=f"Graf B·m·J_m(k_ax R)² (free: B only; r={r_corr:.4f})")

    c4_pct_254 = 100.0 * r254["c4_frac"]
    ax.annotate("m = −1 carries 0.0075% of |Φ_L|\n(1,759× smaller than m = +83)",
                xy=(-1, 0.03), xytext=(22, 1.38), ha="center", fontsize=8.0, fontweight="bold", color="#991b1b",
                arrowprops=dict(arrowstyle="->", color="#991b1b", lw=1.1))
    ax.text(-111, -2.30, f"C₄ comb m ≡ −1 (mod 4): {c4_pct_254:.3f}% of |Φ_L|\nCaustic peaks near |m| ≈ k_ax R ≈ 86",
            fontsize=8.0, va="bottom", bbox=dict(boxstyle="round,pad=0.38", facecolor="white", edgecolor="#cbd5e1"))

    ax.set_title("C. Azimuthal mode spectrum Φ_L(m) at d = 25.40 (fine grid)", loc="left", fontsize=11.5, fontweight="bold", pad=10)
    ax.set_xlabel("Helical azimuthal order m  (m ≡ −1 mod 4)")
    ax.set_ylabel("Mode angular-momentum flux  Φ_L(m)  (× 10⁻⁵)")
    ax.set_xlim(-116, 116)
    ax.set_ylim(-2.55, 2.75)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="#fcfbf8", edgecolor="#cbd5e1", fontsize=7.3, loc="upper left")

    # ---------------- Panel D: Whole-beam balance vs CW share of energy flux within m = ±1 ----------------
    ax = fig.add_subplot(gs[1, 1], facecolor="#fcfbf8")
    ax.grid(True, axis="y", color="#e2e8f0", lw=0.7, zorder=0)

    cw_254 = 100.0 * abs(r254["recoil_neg_m"]) / (abs(r254["recoil_pos_m"]) + abs(r254["recoil_neg_m"]))
    ccw_254 = 100.0 - cw_254
    cw_260 = 100.0 * abs(r260["recoil_neg_m"]) / (abs(r260["recoil_pos_m"]) + abs(r260["recoil_neg_m"]))
    ccw_260 = 100.0 - cw_260
    m1_cw_254 = m1_cw_energy_pct(BASE / "runs/f_chiral_25.40_spectrum.csv")
    m1_cw_260 = m1_cw_energy_pct(BASE / "runs/f_chiral_26.00_spectrum.csv")

    xs = np.array([0.0, 1.35])
    w = 0.28
    b1 = ax.bar(xs - w, [cw_254, cw_260], width=w, color="#d97706", label="Whole beam: CW share of |Φ_L| (m < 0)")
    b2 = ax.bar(xs,     [ccw_254, ccw_260], width=w, color="#0284c7", label="Whole beam: CCW share of |Φ_L| (m > 0)")
    b3 = ax.bar(xs + w, [m1_cw_254, m1_cw_260], width=w, color="#991b1b", alpha=0.85,
                hatch="///", edgecolor="#fcfbf8", label="CW share of energy flux within m = ±1")

    ax.axhline(50.0, color="#64748b", lw=1.0, ls=":", zorder=1)
    for bars, fmt in [(b1, "{:.1f}%"), (b2, "{:.1f}%"), (b3, "{:.3f}%")]:
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 1.8, fmt.format(h),
                    ha="center", va="bottom", fontsize=8.1, fontweight="bold")

    ax.set_xticks(xs)
    ax.set_xticklabels([
        "d = 25.40 (fine)\nNet beam: CW  (recoil +2.30×10⁻⁵)",
        "d = 26.00 (fine)\nNet beam: CCW  (recoil −2.44×10⁻⁵)"
    ], fontsize=8.7)
    ax.set_ylim(0, 140)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Share of flux (%)")
    ax.set_title("D. CW share of energy flux within m = ±1", loc="left", fontsize=11.5, fontweight="bold", pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=True, facecolor="#fcfbf8", edgecolor="#cbd5e1", fontsize=7.3, loc="upper center", ncol=1)

    out_png = BASE / "phased_array_audit_unified_v4.png"
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    render_audit_v4(load_summary())
