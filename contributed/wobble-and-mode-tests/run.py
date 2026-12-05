"""Run the preselected in-phase configurations; each output has its own prefix."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess

BASE = Path(__file__).resolve().parent
GRIDS = {"coarse": (.25,.04), "fine": (.16,.025), "finest": (.125,.02)}
# grid, inner-to-outer angle, rigid rotation, box side and detector radius
CASES = [(grid,a,0,92,32) for a in (80,-80,90) for grid in ("coarse","fine")]
CASES += [("fine",80,23,92,32), ("fine",90,23,92,32), ("fine",-80,-23,92,32),
          ("fine",80,0,116,32), ("fine",80,0,116,38)]


def label(case):
    g,angle,rot,box,det = case
    return f"{g}_a{angle:g}_r{rot:g}_box{box:g}_det{det:g}"


def run(case, output, binary):
    grid,angle,rotation,box,det = case
    dx,dt = GRIDS[grid]
    prefix = label(case)
    summary = output / (prefix + ".json")
    if summary.exists():
        return json.loads(summary.read_text())
    print("Starting",prefix,flush=True)
    command = [binary, BASE/"upstream/osc2d_eighth.bin", "25.30", str(dx), str(dt),
               "instep", "600", prefix, "0", str(angle), str(rotation), str(box), str(det)]
    proc = subprocess.run(command, cwd=output, check=True, capture_output=True, text=True,
                          creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS if os.name=="nt" else 0)
    header = (BASE/"upstream/sweep_summary.csv").read_text().splitlines()[0]
    row, = csv.DictReader([header,proc.stdout.strip()])
    assert row["tag"] == "ROW" and row["mode"] == "instep"
    data = dict(case=case, row={k:(v if k in ("tag","mode") else float(v)) for k,v in row.items()})
    with summary.open("x",encoding="utf-8") as file:
        json.dump(data,file,indent=2,allow_nan=False)
    print("Finished",prefix,"disk",row["tau_late_net"],"ring",row["negPhi_late"],
          "harmonic",row["negSumPhi_m"],"fraction",row["net_hand"],flush=True)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--out",type=Path,default=BASE/"runs")
    parser.add_argument("--exe",type=Path,default=BASE/("inphase.exe" if os.name=="nt" else "inphase"))
    parser.add_argument("--case", nargs=5, metavar=("GRID","ANGLE","ROT","BOX","R"), action="append")
    args = parser.parse_args()
    cases = CASES if args.case is None else [(g,*map(float,values)) for g,*values in args.case]
    args.out.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(lambda case: run(case,args.out.resolve(),args.exe.resolve()),cases))
