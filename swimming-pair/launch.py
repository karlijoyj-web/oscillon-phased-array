"""Reproduce a labelled quiet-pair run from the table of primary measurements."""
import argparse
import csv
from pathlib import Path
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    with (here / 'primary-summaries.csv').open(newline='') as source:
        cases = {row['trace']: row for row in csv.DictReader(source)}
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case', choices=cases)
    cli.add_argument('output', type=Path, help='a new directory for the trace and force summary')
    cli.add_argument('--threads', type=int, default=4)
    cli.add_argument('--single', action='store_true',
                     help='place only the left core, with the same offset and phase')
    args = cli.parse_args()
    if not 1 <= args.threads <= 32:
        cli.error('the reference solver supports 1 to 32 threads')
    row = cases[args.case]
    reference = here / 'reference'
    with (reference / (args.case + '.csv')).open(newline='') as source:
        for sample in csv.DictReader(source):
            finish = sample['t']
    out = args.output.resolve()
    out.mkdir()
    with tempfile.TemporaryDirectory() as build:
        exe = Path(build) / 'pair'
        subprocess.run(['cc', '-O3', str(reference/'osc2d_pair.c'), '-pthread', '-lm',
                        '-o', str(exe)], check=True)
        step = '.025' if float(row['dx']) == .16 else '.04'
        process = subprocess.run([str(exe), str(reference/'osc2d_cycle.bin'), row['d'],
                                  row['ph'], row['L'], row['dx'], step, '400', finish,
                                  str(out/'trace.csv'), str(args.threads), str(int(args.single))], check=True,
                                 stdout=subprocess.PIPE, text=True)
    (out/'force.log').write_text(process.stdout)
    print(process.stdout, end='')


if __name__ == '__main__':
    main()
