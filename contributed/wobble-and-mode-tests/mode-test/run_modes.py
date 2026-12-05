"""Release the staggered-phase arrays at two mode-specific corner angles."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess

HERE = Path(__file__).resolve().parent
GRIDS = {"coarse": ("0.25","0.04"), "fine": ("0.16","0.025")}
CASES = [(grid, name, value) for name,value in (("swap",90/81),("half",45/81)) for grid in GRIDS]


def generate(case, exe, folder):
    grid,name,angle = case
    dx,dt = GRIDS[grid]
    tag = f"{grid}_{name}"
    done = folder / f"{tag}_row.csv"
    if done.exists():
        return
    cmd = [exe,HERE.parent/"upstream/osc2d_eighth.bin","25.30",dx,dt,"chiral","600",tag,"0",str(angle),"0"]
    result = subprocess.run(cmd,cwd=folder,capture_output=True,check=True,text=True,
                            creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS if os.name=="nt" else 0)
    header = (HERE.parent/"upstream/sweep_summary.csv").read_text().splitlines()[0]
    with done.open("x") as f:
        f.write(header+"\n"+result.stdout.strip()+"\n")
    print("Finished",tag,flush=True)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--exe",type=Path,default=HERE/("rectangle.exe" if os.name=="nt" else "rectangle"))
    cli.add_argument("--out",type=Path,default=HERE/"runs")
    cli.add_argument("--jobs",type=int,default=2)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(lambda c: generate(c,args.exe.resolve(),args.out.resolve()),CASES))
