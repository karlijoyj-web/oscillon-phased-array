# Reproducing the two-core measurements

The [reference manifest](reference/SHA256SUMS) covers 67 original CSV traces, the 720-phase cycle, its generator, the pair and s-wave solvers, and the joint prediction file. The six fine-grid phase traces use descriptive filenames. Their bytes match the handoff. The distributed prediction file uses neutral labels for two sections and preserves every prediction verbatim. The original seal has SHA-256 `2ae3593cd8f75152c6c68ed1055eb3f65c6d726931ed8b8b9597660d4d37e8b2`. The manifest gives the public copy’s digest.

The [summary table](primary-summaries.csv) transcribes the primary solver’s numerical summaries for the 64 pair runs. The other three traces contain one core. Each row names its source trace. The harmonic stress calculation accumulates complex field amplitudes during evolution. The executable reproduces those averages from the initial cycle.

## Audit the archive

Run from the repository root with Python 3.10 or later, NumPy, SciPy and Matplotlib. Compiling the evolution requires a C compiler and POSIX threads.

```sh
(cd swimming-pair && shasum -a 256 -c SHA256SUMS)
python3 -B swimming-pair/audit.py --check
python3 -B swimming-pair/check_scattering.py
python3 -B swimming-pair/figure.py /tmp/swimmer-figure.png
python3 -B swimming-pair/figure.py --gap /tmp/swimmer-gap-clock.png
python3 -B phased_array_numbers.py
```

The audit checks reference hashes, recalculates the enclosed and relative momentum changes from averaged endpoints, compares energy-centroid displacements for every pair with the reported summaries, and compares 29 compiled replays with the primary results. The replays cover all six fine-grid phase calls, all 21 coarse separations and both central fine-grid swimming cases. It recomputes the three binding fits and all 200-unit velocity signs in the brighter pilot. The last command reproduces the original four-source measurements for comparison.

To evolve a quiet pair, supply its trace name from the first column of the table and a fresh output directory. The helper reads the archived run’s duration and uses the original grid, time step and observation start. It writes the position and flux history and the harmonic summary. Use `--single` to place only the left core at its original position and phase. Four [matched controls](checks/quiet-controls/) use this option at the two central phases on the coarse and fine grids.

```sh
out=$(mktemp -d)
python3 -B swimming-pair/launch.py fine_phase_39.75_30.0 "$out/direction"
python3 -B swimming-pair/launch.py bind_c_40.15 "$out/binding"
python3 -B swimming-pair/launch.py fine_swim_105.0_40.485 "$out/swimmer"
python3 -B swimming-pair/launch.py fine_swim_105.0_40.485 "$out/single" --single
```

The quiet profile is the repository’s relaxed φ⁶ solution. The initial cycle has 720 phases. Field and velocity are tapered smoothly to zero between radii 13 and 18. The core momenta use disks of radius 10 around the launch positions, while energy centroids use disks of radius 9. The pair’s exterior momentum probe is at R = L/2 − 16, inside the absorber starting at R = L/2 − 12. Each single-core circle has 256 azimuth samples and the outer circle has 512. The force is minus the outward momentum flux. Relative momentum is (P₂ₓ − P₁ₓ)/2. The reported displacements compare mean positions from 400–460 to the last 60 units. Their arithmetic midpoint follows the two localized cores while total momentum also includes the radiation field. For a lone-core control use its actual centroid X₁.

## Rebuild the cycle and the scattering experiment

The reference C sources read a fixed relative filename. Give them a fresh scratch directory with the seed in that layout. The original seed’s SHA-256 is `a9c9a84f55bd7a774199b931902be56b0bd4d500ff74d004bf2ecff452f7158c`.

```sh
root="$PWD"
src="$root/swimming-pair"
out=$(mktemp -d)
mkdir "$out/repo2"
cp "$root/osc2d_eighth.bin" "$out/repo2/"
cc -O3 "$src/reference/make_cycle.c" -lm -o "$out/cycle"
cc -O3 "$src/reference/scatter_3w0.c" -lm -o "$out/scatter"
cc -O3 "$src/checks/scatter_modes.c" -lm -o "$out/modes"
(cd "$out" && ./cycle && ./scatter && ./modes 1 0)
cmp "$out/osc2d_cycle.bin" "$src/reference/osc2d_cycle.bin"
python3 -B "$src/checks/static_phase.py" "$src/reference/osc2d_cycle.bin"
```

The radial drive probes the elastic third harmonic of the evolving oscillatory background. Both scattering runs are normalized by a free run with the same drive and finite detector. The second argument to `modes` is the incident drive phase in radians. Use 0, π/4, π/2 and 3π/4 at angular orders 0 and 1 to reproduce the eight [reported phases](checks/scattering-phases.txt). The static calculation instead samples the time average of V″ on the entire cycle and matches the regular radial solution to cylindrical waves at radii 18, 24 and 30.

## Reproduce the brighter pilot

The [original protocol](checks/boomerang-before.md), [extension](checks/boomerang-extension.md) and [fixed-gap forecast](checks/clock-forecast.json) have separate checksums made before the pair evolutions. The calibration script starts from the publicly archived relaxation code and changes the initial Gaussian. It records the radiation of one isolated core before measuring the two-body trajectories. The `forecast.py` command below uses the archived calibration. The two screens recreate their input tables and the brighter cycle in a fresh directory.

```sh
src="$PWD/swimming-pair"
out=$(mktemp -d)
python3 -B "$src/checks/screen_bright.py" "$src/reference" "$out/brighter"
python3 -B "$src/checks/screen_bright.py" "$src/reference" "$out/extended" --extended
python3 -B "$src/checks/forecast.py"
cycle="$out/extended/A3.60_R3.40/osc2d_cycle.bin"
exe="$out/extended/pair"
"$exe" "$cycle" 40.776438122616575 105 112 .25 .04 400 12000 "$out/lead.csv" 4 0
"$exe" "$cycle" 40.776438122616575 -105 112 .25 .04 400 12000 "$out/mirror.csv" 4 0
"$exe" "$cycle" 40.776438122616575 105 112 .25 .04 400 12000 "$out/single.csv" 4 1
```

To repeat the later gap check, change the final time from 12,000 to 48,000 in all three commands and use new output filenames. The [extension protocol](checks/gap-extension-before.md) specifies when the predicted range of binding separations has been left. The audit also checks that the longer trajectories reproduce the pilot's centroids and phases throughout their common interval.

The clock applies a single-source estimate of dω/dE to a pair at fixed separation and takes the initial relative frequency to be zero. Phase-resolved flux, changing separation and evolving core structure can affect the long-time result.

The [wider-box twin](checks/box144-twin/) repeats the 105° pair and the single-core control with box width 144 instead of 112 and final time 48,000, using an executable compiled from `reference/osc2d_pair.c` as above. A 2,000-unit run of the same build in the 112-wide box matches the pilot trace in every column.

### Why the long-window recoil is high

The outer circle measures the net push on the pair. One calculation averages the instantaneous broadband stress. The original harmonic diagnostic first averages the complex third-harmonic field amplitudes from t = 400 to 48,000, then computes their stress. The following replay also computes that stress in consecutive 2,000-unit windows and averages the results by sample count, including the shorter final window. Both harmonic estimates use the same circle, samples and carrier. Each replay reproduced the archived centroids and phases at every saved time.

| Box width | Launch lead | One long window | 2,000-unit windows | Broadband recoil | Enclosed momentum rate |
|---:|---:|---:|---:|---:|---:|
| 112 | +105° | −4.495 | −1.571 | −1.516 | −1.410 |
| 112 | −105° | +4.644 | +1.573 | +1.516 | +1.410 |
| 144 | +105° | −4.664 | −1.463 | −1.407 | −1.400 |

All four readouts are in units of 10⁻⁶. The single-window magnitude is 2.97–3.31 times the broadband recoil. The shorter-window estimate is 3.7–4.0% above broadband and 4.5–11.6% above the independently measured momentum rate. Stress is quadratic in the field. Averaging complex amplitudes over the entire evolution produces a different result from averaging the stresses in shorter stretches. At 12,000 the original single-window recoil was 12.3% and 13.2% above the measured momentum rate for the two reflected launches.

The original code calibrates its frequency on the left core before t = 400. Reflection exchanges which physical core supplies that frequency. Locking both runs to the same carrier gives equal and opposite single-window recoils to the digits in the table. The binding force is a separate quantity, measured on the two inner circles. Across these three long pairs, its original third-harmonic magnitude is 0.49–0.57 times the broadband binding magnitude and 2.38–2.50 times the relative momentum rate. The long runs are used for the midpoint, separation and phase measurements. Their full-window harmonic estimates do not establish a thrust reversal. [Diagnostic results](checks/recoil-windows.csv)

To repeat the diagnostic with the brighter cycle generated above, apply the [readout patch](checks/recoil-windows.patch) to a scratch copy of the reference solver. It adds a right-core clock and short-window stress measurements on the outer circle. The regular output reports the original summary. The additional readouts go to standard error.

```sh
cp "$src/reference/osc2d_pair.c" "$out/window-pair.c"
patch "$out/window-pair.c" < "$src/checks/recoil-windows.patch"
cc -O3 "$out/window-pair.c" -pthread -lm -o "$out/window-pair"
for run in "112 105" "112 -105" "144 105"
do
    set -- $run
    "$out/window-pair" "$cycle" 40.776438122616575 "$2" "$1" .25 .04 400 48000 "$out/window-$1-$2.csv" 4 0
done
```

With FFmpeg and its H.264 encoder available, `python3 -B swimming-pair/movie.py /tmp/brighter-pair.mp4` makes the 12-second movie. The two top rows use the recorded core centroids on a common position scale. The lower panel follows each pair's midpoint and the occupied core in the single-source control. The markers represent positions. The time series contain no spatial field frames.
