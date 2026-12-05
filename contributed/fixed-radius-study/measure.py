"""Score the rectangle runs from the saved time series and mode tables."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from run_shapes import BASELINE, CASES, GRIDS, HERE


def sides(slide):
    angle = math.radians(slide)
    return BASELINE * (math.cos(angle) - math.sin(angle)), BASELINE * (math.cos(angle) + math.sin(angle))


def ideal(slide, k):
    """Angular quadrature for four equal free-space point emitters at one harmonic."""
    width, height = sides(slide)
    x = .5 * width * np.array([1, 1, -1, -1])
    y = .5 * height * np.array([1, -1, -1, 1])
    assert np.allclose(np.hypot(x,y), BASELINE / np.sqrt(2), atol=1e-13, rtol=0)
    theta = 2 * np.pi * np.arange(4096) / 4096
    c, s = np.cos(theta)[:, None], np.sin(theta)[:, None]
    source = np.array([1, 1j, -1, -1j])
    waves = source * np.exp(-1j * k * (c*x + s*y))
    field = np.sum(waves, axis=1)
    derivative = np.sum((-1j*k*(-s*x + c*y)) * waves, axis=1)
    # For comparison also calculate the two pair-distance sums analytically,
    # evaluating the cylindrical Bessel functions by their angular integrals.
    def j1(t):
        return np.mean(c * np.sin(t*c))
    diagonal = np.hypot(width, height)
    power = np.mean(np.abs(field)**2)
    np.testing.assert_allclose(power, 4*(1-np.cos(k*diagonal*c).mean()), atol=2e-12)
    recoil = -np.mean(np.imag(field.conj() * derivative))
    return float(power), float(recoil), float(height*j1(k*width) + width*j1(k*height))


def scalar_table(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def late_mean(power, begin, end, hann=True):
    inside = (power["t"] >= begin) & (power["t"] <= end)
    v = power["outward_power"][inside]
    return float(np.average(v, weights=np.hanning(len(v)))) if hann else float(v.mean())


def read_case(base, key):
    grid, slide, rotation = key
    label = f"{grid}-slide{slide:g}-rot{rotation}"
    traces = base / "runs"
    meta = json.loads((traces / (label + ".json")).read_text())
    assert [meta["grid"],meta["slide"],meta["rotation"]] == list(key)
    row = meta["row"]
    spec = scalar_table(traces / (label + "_spectrum.csv"))
    assert np.array_equal(spec["m"],np.arange(-128,129))
    harmonic = float(-np.sum(spec["Phi_L_m"]))
    power = float(np.sum(spec["P_E_m"]))
    assert np.isclose(harmonic,row["negSumPhi_m"],rtol=1e-6,atol=2e-13)
    assert np.isclose(power,row["P_E_tot"],rtol=5e-5,atol=0)
    trace = scalar_table(traces / (label + "_trace.csv"))
    t = trace["t"]
    np.testing.assert_allclose(t, np.arange(1,751)*.8, atol=1e-8, rtol=0)
    t0 = row["T0_live"]
    first = (t >= 400) & (t <= 400 + 2*t0)
    last = t >= 600 - 2*t0
    disk = float((trace["L_disk"][last].mean()-trace["L_disk"][first].mean()) /
                 (t[last].mean()-t[first].mean()))
    np.testing.assert_allclose(disk, row["tau_late_net"], rtol=1e-6, atol=1e-13)
    old_family = ((spec["m"].astype(int) % 4) == 3)
    unsigned = np.abs(spec["Phi_L_m"])
    other_fraction = float(unsigned[~old_family].sum() / unsigned.sum())
    np.testing.assert_allclose(1-other_fraction, row["c4_frac"], atol=1e-8, rtol=0)
    width, height = sides(slide)
    case = dict(grid=grid, slide=slide, rotation=rotation, width=width, height=height,
                radius=BASELINE/np.sqrt(2), disk_torque=disk, harmonic_torque=harmonic,
                broadband_torque=row["negPhi_late"], harmonic_power=power,
                fraction_outside_square_mode_family=other_fraction, endpoint_corner_drift=row["drift_c0"])
    if rotation == 0 and slide in (0,1.5,3):
        repeat = base / "power-runs"
        second = json.loads((repeat / (label + ".json")).read_text())["row"]
        assert row == second
        # The additional read-only detector should preserve the original evolution.
        for suffix in ("_trace.csv", "_spectrum.csv"):
            assert (traces/(label+suffix)).read_bytes() == (repeat/(label+suffix)).read_bytes()
        pp = scalar_table(repeat / (label + "_power.csv"))
        np.testing.assert_allclose(pp["t"],np.arange(2000,3001)*.2,rtol=0,atol=1e-8)
        case["outward_power"] = {
            "hann_400_600": late_mean(pp,400,600), "simple_400_600": late_mean(pp,400,600,False),
            "hann_400_500": late_mean(pp,400,500), "hann_500_600": late_mean(pp,500,600)}
    return case


def score(base):
    cases=[read_case(base, key) for key in CASES]
    with (base/"upstream"/"sweep_summary.csv").open() as f:
        published=list(csv.DictReader(f))
    checks={}
    predictions={}
    for g,(dx,dt) in GRIDS.items():
        rows = [r for r in cases if r["grid"] == g and r["rotation"] == 0]
        square = next(r for r in rows if r["slide"] == 0)
        original = next(r for r in published if r["mode"]=="chiral" and float(r["dx"])==dx and float(r["d"])==BASELINE)
        checks[g] = {m: square[m]/float(original[k])-1 for m,k in
                     (("disk_torque","tau_late_net"),("harmonic_power","P_E_tot"),("harmonic_torque","negSumPhi_m"))}
        assert all(abs(v)<5e-5 for v in checks[g].values())
        # Each grid's axial wavenumber, from the original paper's dispersion calculation.
        k = 4.8188 if g == "coarse" else 4.7828
        pref, tref, pair_ref = ideal(0,k)
        for r in rows:
            p, t, pair = ideal(r["slide"],k)
            np.testing.assert_allclose(t/tref,pair/pair_ref,atol=1e-11)
            np.testing.assert_allclose(p/pref,1,atol=1e-11)
            r["ideal_torque_relative_to_square"] = t/tref
            r["harmonic_torque_relative_to_square"] = r["harmonic_torque"]/square["harmonic_torque"]
            r["harmonic_power_change_pct"] = 100*(r["harmonic_power"]/square["harmonic_power"]-1)
            if "outward_power" in r:
                r["outward_power_change_pct"] = {k: 100*(v/square["outward_power"][k]-1)
                                                  for k,v in r["outward_power"].items()}
        values={r["slide"]: r for r in rows}
        predictions[g]={
            "disk_sign_sequence": [int(np.sign(values[a]["disk_torque"])) for a in (0,1.5,3)],
            "harmonic_sign_sequence": [int(np.sign(values[a]["harmonic_torque"])) for a in (0,1.5,3)],
            "strong_recoils_above_40_percent": all(abs(values[a]["harmonic_torque_relative_to_square"])>.4 for a in (1.5,3)),
            "weak_recoil_below_half": abs(values[.75]["harmonic_torque_relative_to_square"])<.5,
            "held_harmonic_power_within_5_percent": all(abs(r["harmonic_power_change_pct"])<5 for r in rows),
        }
    return dict(square_reproduction_relative_error=checks, predictions=predictions, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base",type=Path,default=HERE)
    parser.add_argument("--out",type=Path,default=HERE/"results.json")
    args = parser.parse_args()
    data = score(args.base)
    args.out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n", encoding="utf-8")
    for row in data["cases"]:
        print(row["grid"], row["rotation"],row["slide"], "disk x1e5",round(1e5*row["disk_torque"],4),
              "harmonic x1e5",round(1e5*row["harmonic_torque"],4), "power",
              row.get("harmonic_power_change_pct"),row.get("outward_power_change_pct",{}).get("hann_400_600"))
