#!/usr/bin/env python3
"""
Renders phased_array_reversal_unified_v2.mp4, the fine-grid (dx = 0.16) film of
d = 25.40 and d = 26.00, from runs/mov_f_25.40_movie.bin and runs/mov_f_26.00_movie.bin
(not included; see README.md). Needs ffmpeg.
"""
import csv
import math
import subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, FancyArrowPatch

BASE = Path(__file__).resolve().parent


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


def load_movie_bin(path):
    with open(path, "rb") as f:
        hdr = np.fromfile(f, dtype=np.int32, count=2)
        N, nframes = int(hdr[0]), int(hdr[1])
        fhdr = np.fromfile(f, dtype=np.float32, count=3)
        L, d_side, dx = float(fhdr[0]), float(fhdr[1]), float(fhdr[2])
        data = np.fromfile(f, dtype=np.float32, count=nframes * N * N).reshape((nframes, N, N))
    return N, nframes, L, d_side, dx, data


def build_wave_composite(F, L, d_side):
    nf, N, _ = F.shape
    coords = -0.5 * L + (np.arange(N) + 0.5) * (L / N)
    XX, YY = np.meshgrid(coords, coords)
    h = 0.5 * d_side
    corners = [(+h, +h), (+h, -h), (-h, -h), (-h, +h)]

    rmin = np.full((N, N), 1e9, dtype=np.float32)
    for (cx, cy) in corners:
        rmin = np.minimum(rmin, np.hypot(XX - cx, YY - cy).astype(np.float32))
    s_core = np.clip((rmin - 5.2) / (9.2 - 5.2), 0.0, 1.0)
    w_rad = s_core * s_core * (3.0 - 2.0 * s_core)

    F_fft = np.fft.rfft(F, axis=0)
    F3_fft = np.zeros_like(F_fft)
    F3_fft[5:8] = F_fft[5:8]
    F3 = np.fft.irfft(F3_fft, n=nf, axis=0).astype(np.float32)

    corner_phases = []
    for (cx, cy) in corners:
        ic = int(round((cx + 0.5 * L) / (L / N) - 0.5))
        jc = int(round((cy + 0.5 * L) / (L / N) - 0.5))
        sig = F[:, jc, ic]
        c2 = np.fft.rfft(sig)[2]
        corner_phases.append(-math.atan2(c2.imag, c2.real))

    core_img = np.tanh(F / 1.55) * (1.0 - 0.88 * w_rad)
    r_org = np.hypot(XX, YY).astype(np.float32)
    r_boost = np.sqrt(np.maximum(1.0, r_org / 12.0))
    rad_scale = 0.00011
    rad_img = np.tanh(np.arcsinh((F3 * r_boost) / rad_scale) / 1.75) * w_rad
    comp = np.clip(core_img + 0.96 * rad_img, -1.0, 1.0)
    return comp, corner_phases


def render_reversal_movie_v2(rows):
    N1, nf1, L1, d1, dx1, F1 = load_movie_bin(BASE / "runs/mov_f_25.40_movie.bin")
    N2, nf2, L2, d2, dx2, F2 = load_movie_bin(BASE / "runs/mov_f_26.00_movie.bin")
    assert N1 == N2 and nf1 == nf2
    N, nf = N1, nf1

    C1, ph1 = build_wave_composite(F1, L1, d1)
    C2, ph2 = build_wave_composite(F2, L2, d2)

    ch_f = [r for r in rows if abs(r["dx"] - 0.16) < 1e-6 and r["mode"] == "chiral"]
    r1 = [r for r in ch_f if abs(r["d"] - 25.40) < 1e-6][0]
    r2 = [r for r in ch_f if abs(r["d"] - 26.00) < 1e-6][0]
    sp1 = np.loadtxt(BASE / "runs/f_chiral_25.40_spectrum.csv", delimiter=",", skiprows=1)
    sp2 = np.loadtxt(BASE / "runs/f_chiral_26.00_spectrum.csv", delimiter=",", skiprows=1)
    m1_1 = m1_cw_energy_pct(BASE / "runs/f_chiral_25.40_spectrum.csv")
    m1_2 = m1_cw_energy_pct(BASE / "runs/f_chiral_26.00_spectrum.csv")

    cmap = LinearSegmentedColormap.from_list(
        "wave_chiral",
        [(0.0, "#7dd3fc"), (0.24, "#0284c7"), (0.45, "#0f172a"), (0.50, "#090f1a"),
         (0.55, "#1c1917"), (0.76, "#d97706"), (1.0, "#fef08a")],
        N=256,
    )

    cw1 = 100.0 * abs(r1["recoil_neg_m"]) / (abs(r1["recoil_pos_m"]) + abs(r1["recoil_neg_m"]))
    cw2 = 100.0 * abs(r2["recoil_neg_m"]) / (abs(r2["recoil_pos_m"]) + abs(r2["recoil_neg_m"]))

    frames_dir = BASE / "runs/mov_frames_v2"
    frames_dir.mkdir(exist_ok=True)

    ext = [-0.5 * L1, 0.5 * L1, -0.5 * L1, 0.5 * L1]

    fig = plt.figure(figsize=(12.8, 7.6), dpi=120, facecolor="#090f1a")
    gs = fig.add_gridspec(2, 2, height_ratios=[4.3, 1.15], left=0.05, right=0.965, top=0.825, bottom=0.105,
                          wspace=0.14, hspace=0.16)

    fig.text(0.5, 0.955, "Four phased φ⁶ oscillons · Fine grid (dx = 0.16, 575 × 575) · T ∈ [480, 487.4]",
             ha="center", fontsize=14.0, fontweight="bold", color="#f8fafc")
    fig.text(0.5, 0.916,
             "Unified single oscillon (E = 259.8) · Cores show live 1ω₀ clocks; outer field shows live 3ω₀ caustic wavefield",
             ha="center", fontsize=9.7, color="#94a3b8")

    axes_img = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
    axes_sp  = [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]

    infos = [
        (C1, ph1, d1, sp1, f"d = 25.40  ·  Net beam CW ({cw1:.1f}% CW / {100-cw1:.1f}% CCW)",
         f"Disk recoil: +2.34×10⁻⁵ (CCW)  |  −Φ_L: +2.30×10⁻⁵  |  m=±1 energy: {m1_1:.3f}% CW", "#f59e0b"),
        (C2, ph2, d2, sp2, f"d = 26.00  ·  Net beam CCW ({cw2:.1f}% CW / {100-cw2:.1f}% CCW)",
         f"Disk recoil: −2.52×10⁻⁵ (CW)  |  −Φ_L: −2.44×10⁻⁵  |  m=±1 energy: {m1_2:.3f}% CW", "#38bdf8"),
    ]

    ims = []
    clock_lines = [[], []]

    for idx, (C, phs, d_s, sp, title, sub, col) in enumerate(infos):
        ax = axes_img[idx]
        ax.set_facecolor("#090f1a")
        im = ax.imshow(C[0], origin="lower", extent=ext, cmap=cmap, vmin=-1.0, vmax=1.0, interpolation="bilinear")
        ims.append(im)
        ax.add_patch(Circle((0, 0), 32.0, fill=False, edgecolor="#94a3b8", ls="--", lw=0.85, alpha=0.55))
        ax.text(0, 33.2, "R_det = 32", ha="center", va="bottom", fontsize=7.6, color="#cbd5e1")
        h = 0.5 * d_s
        corners = [(+h, +h), (+h, -h), (-h, -h), (-h, +h)]
        for (cx, cy) in corners:
            ax.add_patch(Circle((cx, cy), 3.0, fill=False, edgecolor="#f8fafc", lw=0.75, alpha=0.65))
            ln, = ax.plot([cx, cx], [cy, cy], color="#ffffff", lw=1.6, alpha=0.95)
            clock_lines[idx].append((cx, cy, ln))
        if idx == 0:
            arr = FancyArrowPatch((5.0, -1.8), (-1.8, 5.0), connectionstyle="arc3,rad=0.45",
                                  arrowstyle="-|>,head_length=6,head_width=3.5", color=col, lw=2.2)
            ax.text(0, -5.8, "CCW recoil", ha="center", va="top", fontsize=8.8, fontweight="bold", color=col,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="#090f1a", edgecolor="none", alpha=0.72))
        else:
            arr = FancyArrowPatch((-1.8, 5.0), (5.0, -1.8), connectionstyle="arc3,rad=-0.45",
                                  arrowstyle="-|>,head_length=6,head_width=3.5", color=col, lw=2.2)
            ax.text(0, -5.8, "CW recoil", ha="center", va="top", fontsize=8.8, fontweight="bold", color=col,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="#090f1a", edgecolor="none", alpha=0.72))
        ax.add_patch(arr)
        ax.set_xlim(-37.5, 37.5)
        ax.set_ylim(-37.5, 37.5)
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        for sname in ax.spines:
            ax.spines[sname].set_color("#334155")
        ax.set_title(title, fontsize=10.3, fontweight="bold", color=col, pad=20)
        ax.text(0.5, 1.012, sub, transform=ax.transAxes, ha="center", va="bottom", fontsize=7.9, color="#cbd5e1")

        axs = axes_sp[idx]
        axs.set_facecolor("#0f172a")
        ms = sp[:, 0].astype(int)
        pm = sp[:, 1] * 1e5
        mask = (((ms % 4) + 4) % 4 == 3) & (np.abs(ms) <= 112)
        mc, yc = ms[mask], pm[mask]
        axs.axhline(0, color="#475569", lw=0.7)
        axs.bar(mc[mc < 0], yc[mc < 0], width=2.5, color="#f59e0b", alpha=0.88)
        axs.bar(mc[mc > 0], yc[mc > 0], width=2.5, color="#38bdf8", alpha=0.88)
        axs.set_xlim(-114, 114)
        axs.set_ylim(-2.35, 2.35)
        axs.set_xlabel("Helical order m  (orange: CW m < 0,  cyan: CCW m > 0)", fontsize=7.8, color="#94a3b8")
        if idx == 0:
            axs.set_ylabel("Φ_L(m) ×10⁵", fontsize=7.8, color="#94a3b8")
        axs.tick_params(colors="#94a3b8", labelsize=7.5)
        for sname in ("top", "right"):
            axs.spines[sname].set_visible(False)
        for sname in ("bottom", "left"):
            axs.spines[sname].set_color("#334155")

    t_text = fig.text(0.5, 0.015, "", ha="center", fontsize=8.8, color="#94a3b8")
    T0_live = r1["T0_live"]

    for k in range(nf):
        ims[0].set_data(C1[k])
        ims[1].set_data(C2[k])
        phase = 2.0 * math.pi * (2.0 * k / nf)
        for idx, phs in enumerate([ph1, ph2]):
            for c_i, (cx, cy, ln) in enumerate(clock_lines[idx]):
                ang = phase + phs[c_i]
                ln.set_data([cx, cx + 2.6 * math.cos(ang)], [cy, cy + 2.6 * math.sin(ang)])
        t_cur = 480.0 + (2.0 * T0_live) * (k / nf)
        t_text.set_text(f"Simulation time  T = {t_cur:6.2f}   (2 live oscillon cycles · steady post-transient window)")
        fig.savefig(frames_dir / f"frame_{k:03d}.png", dpi=120)

    plt.close(fig)

    out_mp4 = BASE / "phased_array_reversal_unified_v2.mp4"
    cmd = [
        "ffmpeg", "-y", "-stream_loop", "1", "-framerate", "24",
        "-i", str(frames_dir / "frame_%03d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "17", "-movflags", "+faststart",
        str(out_mp4),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"Saved {out_mp4}")

    sheet_png = BASE / "runs/movie_check_sheet_v2.png"
    cmd_sheet = [
        "ffmpeg", "-y", "-i", str(out_mp4),
        "-vf", "select='eq(n,0)+eq(n,18)+eq(n,36)+eq(n,54)',scale=768:-1,tile=2x2",
        "-frames:v", "1", str(sheet_png),
    ]
    subprocess.run(cmd_sheet, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"Saved {sheet_png}")


if __name__ == "__main__":
    render_reversal_movie_v2(load_summary())
