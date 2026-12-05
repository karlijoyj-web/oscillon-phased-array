"""Recompute mirror controls and paired angular-mode powers from stored outputs."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from run import BASE, CASES, label


def load_table(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def disk_torque(trace, start, end, period):
    t = trace["t"]
    left = (t >= start) & (t <= start + 2*period)
    right = (t >= end - 2*period) & (t <= end)
    return float((trace["L_disk"][right].mean()-trace["L_disk"][left].mean())
                 / (t[right].mean()-t[left].mean()))


def inphase(base):
    results = []
    for case in CASES:
        prefix = label(case)
        def file(s):
            return base/"runs"/(prefix+s)
        meta = json.loads(file(".json").read_text())
        assert list(case) == meta["case"]
        row = meta["row"]
        t0 = row["T0_live"]
        trace = load_table(file("_trace.csv"))
        spec = load_table(file("_spectrum.csv"))
        core = load_table(file("_cores.csv"))
        init = load_table(file("_initial.csv"))
        np.testing.assert_allclose(trace["t"], .8*np.arange(1,751), rtol=0, atol=1e-9)
        np.testing.assert_allclose(spec["m"], np.arange(-128,129))
        np.testing.assert_allclose(core["t"], .2*np.arange(3001), rtol=0, atol=1e-9)
        torque = disk_torque(trace,400,600,t0)
        np.testing.assert_allclose(torque,row["tau_late_net"],rtol=3e-6,atol=2e-13)
        flux = spec["Phi_L_m"]
        harmonic = float(-flux.sum())
        np.testing.assert_allclose(harmonic,row["negSumPhi_m"],rtol=3e-6,atol=3e-13)
        xd,yd = init["inner_x"],init["inner_y"]
        xe,ye = init["outer_x"],init["outer_y"]
        distances = [2*math.hypot(xd,yd),2*math.hypot(xe,ye),
                     math.hypot(xd-xe,yd-ye),math.hypot(xd+xe,yd+ye)]
        assert min(distances) > 2*.46*25.3
        theta = np.arange(4096)*2*np.pi/4096
        ct,st = np.cos(theta), np.sin(theta)
        xy = np.array([[xd,yd],[xe,ye],[-xd,-yd],[-xe,-ye]])
        k = row["k3_cont"]
        f = np.exp(-1j*k*(ct[:,None]*xy[:,0]+st[:,None]*xy[:,1]))
        df = (-1j*k*(-st[:,None]*xy[:,0]+ct[:,None]*xy[:,1])*f).sum(axis=1)
        ideal = float(np.max(np.abs(np.imag(f.sum(axis=1).conj()*df))))
        assert ideal < 1e-10
        mask = core["t"] >= 400
        w = np.hanning(mask.sum())*np.exp(1j*row["w0_live"]*core["t"][mask])
        phase = float(np.angle((core["outer"][mask]@w)/(core["inner"][mask]@w),deg=True))
        results.append(dict(name=prefix, disk=torque, ring=row["negPhi_late"], harmonic=harmonic,
                            fraction_of_unsigned_harmonic=harmonic/float(abs(flux).sum()),
                            alt_disk_400_500=disk_torque(trace,400,500,t0),
                            alt_disk_500_600=disk_torque(trace,500,600,t0),
                            initial_disk_L=float(init["L_init"]), outer_minus_inner_phase_deg=phase,
                            largest_ideal_directional_twist=ideal))
    return results


def pairs(s):
    m=s["m"].astype(int)
    return {n:(float(s["P_E_m"][m==n][0]),float(s["P_E_m"][m==-n][0])) for n in range(1,128,2)}


def modes(base):
    records=[]
    for grid in ("coarse","fine"):
        square=load_table(base/"mode-test"/"square"/(grid+"-slide0-rot0_spectrum.csv"))
        if grid=="fine":
            leader=int(square["m"][abs(square["Phi_L_m"]).argmax()])
            assert leader == -81
        original=pairs(square)
        for name,angle in (("square",0),("half",45/81),("swap",90/81)):
            data = square if not angle else load_table(base/"mode-test"/"runs"/(grid+"_"+name+"_spectrum.csv"))
            paired=pairs(data)
            inspect={}
            errors=[]
            for n in original:
                plus,minus = paired[n]
                sq_tot=sum(original[n])
                total=plus+minus
                if sq_tot < .01*square["P_E_m"].sum():
                    continue
                # Positive n == 1 (mod 4) is square-forbidden; n == 3 is allowed.
                opposite=(plus if n%4==1 else minus)/total
                predicted=math.sin(n*math.radians(angle))**2
                errors.append(abs(opposite-predicted))
                if n in (81,83):
                    inspect[str(n)]=dict(opposite_fraction=opposite,ideal_opposite_fraction=predicted,
                                         pair_power_change_pct=100*(total/sq_tot-1),
                                         square_pair_fraction_of_full_power=sq_tot/float(square["P_E_m"].sum()))
            assert len(inspect)==2
            records.append(dict(grid=grid,shape=name,shift_deg=angle,modes=inspect,bright_pairs=len(errors),
                                mean_abs_direction_fraction_error=float(np.mean(errors)), max_error=max(errors)))
    return records


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base",type=Path,default=BASE)
    parser.add_argument("--out",type=Path,default=BASE/"results.json")
    args=parser.parse_args()
    result=dict(inphase=inphase(args.base),mode_transfer=modes(args.base))
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for row in result["inphase"]:
        print(row["name"],"disk",format(row["disk"],".3g"),"harmonic",format(row["harmonic"],".3g"),
              "halves",format(row["alt_disk_400_500"],".3g"),format(row["alt_disk_500_600"],".3g"))
    for row in result["mode_transfer"]:
        print(row["grid"],row["shape"],{n:round(m["opposite_fraction"]*100,3) for n,m in row["modes"].items()},
              "pair-power delta(%)",round(row["modes"]["81"]["pair_power_change_pct"],3))
