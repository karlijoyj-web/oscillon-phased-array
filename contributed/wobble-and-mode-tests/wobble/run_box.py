"""Run one published square on two grids in three boxes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess

HERE=Path(__file__).resolve().parent
GRIDS={"coarse":("0.25","0.04"),"fine":("0.16","0.025")}


def run(case,exe,out):
    grid,box=case
    tag=f"{grid}_{box}"
    result=out/(tag+"_row.csv")
    if result.exists():
        return
    dx,dt=GRIDS[grid]
    cmd=[exe,HERE.parent/"upstream/osc2d_eighth.bin","24.80",dx,dt,"chiral","1200",tag,"0",str(box)]
    proc=subprocess.run(cmd,cwd=out,capture_output=True,check=True,text=True,
                        creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS if os.name=="nt" else 0)
    header=(HERE.parent/"upstream/sweep_summary.csv").read_text().splitlines()[0]
    with result.open("x") as f:
        f.write(header+"\n"+proc.stdout.strip()+"\n")
    print("Finished",tag,flush=True)


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--exe",type=Path,default=HERE/("square_box.exe" if os.name=="nt" else "square_box"))
    arg.add_argument("--out",type=Path,default=HERE/"runs")
    arg.add_argument("--jobs",type=int,default=3)
    opt=arg.parse_args()
    opt.out.mkdir(parents=True,exist_ok=True)
    jobs=[(g,b) for b in (92,116,140) for g in ("fine","coarse")]
    with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        list(pool.map(lambda c:run(c,opt.exe.resolve(),opt.out.resolve()),jobs))
