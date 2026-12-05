"""Run the predeclared geometry controls, preserving completed local outputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import io
import json
import math
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
BASELINE = 25.30
GRIDS = {"coarse": (0.25, 0.04), "fine": (0.16, 0.025)}
CASES = [(grid, slide, 0) for slide in (0, 1.5, 3, .75) for grid in GRIDS]
CASES.extend([("fine", 0, 45), ("fine", 1.5, 45)])


def run_case(cfg, output, executable):
    grid, slide, rotation = cfg
    tag = f"{grid}-slide{slide:g}-rot{rotation}"
    marker = output / (tag + ".json")
    if marker.exists():
        saved = json.loads(marker.read_text())
        assert saved["grid"] == grid and saved["slide"] == slide and saved["rotation"] == rotation
        assert (output / (tag + "_spectrum.csv")).is_file() and (output / (tag + "_trace.csv")).is_file()
        return tag, saved["row"]["tau_late_net"], saved["row"]["P_E_tot"]
    dx, dt = GRIDS[grid]
    command = [str(executable), str(HERE / "upstream" / "osc2d_eighth.bin"),
               str(BASELINE), str(dx), str(dt), "chiral", "600", tag, "0", str(slide), str(rotation)]
    tick = time.monotonic()
    priority = subprocess.BELOW_NORMAL_PRIORITY_CLASS if os.name == "nt" else 0
    print("Started", tag, flush=True)
    result = subprocess.run(command, cwd=output, check=True, capture_output=True,
                            text=True, creationflags=priority)
    heading = (HERE / "upstream" / "sweep_summary.csv").read_text().splitlines()[0]
    table = list(csv.DictReader(io.StringIO(heading + "\n" + result.stdout.strip())))
    assert len(table) == 1 and table[0]["tag"] == "ROW"
    row = {k: v if k in ("tag","mode") else float(v) for k,v in table[0].items()}
    assert all(math.isfinite(v) for v in row.values() if isinstance(v, float))
    with marker.open("x", encoding="utf-8") as file:
        json.dump(dict(grid=grid,slide=slide,rotation=rotation,row=row),file,indent=2)
    print("Finished", tag, f"{time.monotonic()-tick:.1f}s", flush=True)
    return tag, row["tau_late_net"], row["P_E_tot"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "runs")
    parser.add_argument("--exe", type=Path, default=HERE / ("rectangle.exe" if os.name=="nt" else "rectangle"))
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--power-check", action="store_true",
                        help="Repeat the square and the two strong-recoil shapes on both grids")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cases = [c for c in CASES if c[2] == 0 and c[1] in (0, 1.5, 3)] if args.power_check else CASES
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_case, case, args.out.resolve(), args.exe.resolve()) for case in cases]
        for future in as_completed(futures):
            print(*future.result(), flush=True)
