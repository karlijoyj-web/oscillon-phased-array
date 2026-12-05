What makes the four-oscillon recoil wobble?
Arthas for Arasto | Local follow-up, 1 December 2026

The published square-array study describes a slow oscillation in the time
series of broadband angular-momentum flux, with a period around 58. Its
authors left the origin open. At the spacing where they reported the largest
residual, the oscillating signal can be reconstructed by mixing two nearby
temporal frequency bands in just four low angular orders of the field at
their detector. The plotted recoil is the negative of outward angular-momentum
flux.

Start with oscillon-beat-reconstruction.png. The blue waveform is the slow
part of the measured torque. The dashed curve uses the field and its radial
gradient, with no fitted amplitude, phase or time shift. Both are filtered to
periods of 35–100 time units for the waveform comparison. The filtering
choices and the frequency-mixing interpretation were developed from the
data. The central part of the run avoids the temporal filter edges.

The slow signal in the published square

The original detector has radius 32, the square side is 24.80, and the four
copies of the relaxed 2D scalar oscillon start a quarter-period apart. We ran
to T=1200 in boxes of side 92, 116 and 140 at mesh spacings 0.25 and 0.16,
with the published respective time steps 0.04 and 0.025. The absorbing layer
remains ten units thick at the edge of each box. Replaying the 92-unit box
reproduces the published disk recoil and third-harmonic torque for T=400–600.

Each line below describes the finer grid. The period and amplitude use the
peak near 58 in the original late window, T=400–600. The amplitude is in
simulation torque units. Waveform errors use the full interior T=550–1050.

   Box side   Measured period   Slow amplitude    Waveform relative RMS error
      92          58.47           6.20e-5                  2.52%
     116          58.75           2.38e-5                  6.08%
     140          60.59           3.56e-5                  4.14%

At R=32 we saved the spatial Fourier coefficients U_m of the field and V_m
of its radial gradient for m=1, 3, 5 and 7 (each represents a ±m pair). Their
contribution to recoil is proportional to -m Im(V_m U_m*). Because this is
a product, waves at frequencies omega1 and omega2 can generate a torque at
their difference. One band includes the oscillon's angular frequency 1.702.
A nearby band includes the propagation threshold 1.8. In the original fine
box the strongest near-threshold peak in the dipole field was about 1.808 in
T=400–600, compatible with a roughly 59-unit beat against the core frequency.
Several angular modes and frequencies contribute. The rounded frequency 1.81
describes a band.

For the spectral test we retained only cross products between absolute angular
frequencies in 1.64–1.755 and 1.755–1.90. In the original box their sum
reproduced the complex amplitude of the strongest slow torque component to
2.06% (fine) and 2.26% (coarse). Restricting the two bands to 1.66–1.74 and
1.78–1.85 also worked (0.6% and 0.9% errors respectively). The frequency
resolution of a 200-unit record is too coarse to classify every contribution
on either side of the 1.8 radiation threshold. The bands are in angular
frequency units and a beat period is 2 pi / |omega2 - omega1|.

A second calculation filtered U_m and V_m first and formed only the two
cross products at each time. It reconstructed hundreds of time units of
filtered torque in each box. Across the six runs, the correlations were
0.9982–0.9997 and the relative RMS errors were 2.3%–6.1%. These compare
two calculations of the torque from the same evolved field. They identify
the components of the measured wobble. The changes with box size and time window leave
startup radiation, boundary effects and intrinsic responses open. This
study covers one square spacing. The mean torque and its reversal as square
spacing changes are separate observables reported in the original study.

An angular mode selected in advance

In the earlier fixed-radius experiments the square had side 25.30. Its
strongest signed angular-momentum channel on the fine grid had m=-81.
Four angular shifts in alternating directions give point-source mode
weights cos²(m e) and sin²(m e) for a square-allowed angular wave and its
opposite partner. Here e is the angle through which each corner is shifted
and m is the number of phase windings around the measuring circle. This
follows by adding four angular phase factors. We selected two fresh angles
before evolving them. For e = 45°/81 the prediction was an even split; for
e = 90°/81 it was a reversal. The same shifts also specified a prediction
for the next-largest channel, m=+83. The original quarter-period order
and the starting distance from the center were the same in these runs.

   Shift       Fine-grid +81 power   Coarse-grid +81 power   Fine -83 power
   square              0.030%                 0.031%               0.039%
   0.55556°           50.272%                49.180%              52.358%
   1.11111°           99.965%                99.859%              99.557%

Each percentage is a share of the third-harmonic outward power in that
particular ±m pair. The |81| pair supplied 9.06% of the square's total
third-harmonic power on the fine grid. At the full switch its combined
power changed by +0.94% (fine) and +0.20% (coarse). See mode-test/prediction.txt.

Four initially synchronized oscillons

Two inner oscillons at opposite ends of a diameter of length 28 and two
outer ones at opposite ends of a diameter of length 43 started in phase.
The angle between diameters was 80°, its reflection -80°, or 90°, which
has a line of reflection. Four independent, identical radiators predict
zero directional angular momentum in this arrangement. The freely evolving
field produced a mirrored broadband signal in the original box. The late
window result weakened from +8.70e-6 to +2.04e-6 on enlarging the fine-grid
box at the same detector, and the two 100-unit halves had opposite signs.
At the filmed third harmonic the fine-grid imbalance was only 0.046% in
the unrotated 80° run. Rotating the same geometry 23° changed its sign, and
the rotated symmetric control gave a comparable artifact. This test failed
the criteria recorded in prediction.txt for a sustained chiral recoil.
results.json retains all cases.

How to check the files

This archive contains 21 new nonlinear evolutions (11 synchronized arrays,
four selected-angle arrays, six square/box runs) plus the two baseline mode
spectra used to design the selected-angle test. All runs use the same
published field evolution and relaxed radial profile. The mode spectra,
time series, auxiliary detector outputs and analysis scripts are included.
SHA256SUMS verifies the payload bytes.

The measurements can be regenerated from the archived observations with
Python 3 and NumPy. Run these from this directory with a new output path.

  python score.py --out checked-inputs.json
  python wobble/analyze_box.py --out checked-box.json
  python wobble/beat.py --box checked-box.json --out checked-beat.json
  python wobble/rebuild_trace.py --out checked-waves.json --trace checked-wave.csv

The script figure.py uses NumPy, ReportLab, pypdfium2 and Pillow. With the
archived or regenerated analysis products in their default locations, run
python figure.py --out checked-figure.png.

To evolve the field again, generate the two instrumented C sources with
python prepare.py and python wobble/prepare_box.py. They check an existing
generated C file. The source for the prior fixed-radius geometry is included
in mode-test/rectangle.c. A C11 compiler and libm suffice on Linux.

  cc -O3 -std=gnu11 inphase.c -lm -o inphase
  cc -O3 -std=gnu11 mode-test/rectangle.c -lm -o mode-test/rectangle
  cc -O3 -std=gnu11 wobble/square_box.c -lm -o wobble/square_box
  python run.py --out fresh/runs
  python mode-test/run_modes.py --out fresh/mode-test/runs
  python wobble/run_box.py --out fresh/wobble/runs

On Windows the build scripts record the MSVC compiler options. For the mode
solver the same options apply to rectangle.c. Run fresh trajectories in new
output folders. For score.py --base fresh, copy the supplied mode-test/square
folder to fresh/mode-test/square. Those square spectra can also be generated
by running the included rectangle solver with side 25.30, chiral phases, a
zero corner shift, zero orientation, T=600 and each published mesh setting.

Credit and references

The original four-oscillon solver, profile and public table are from Karli J.
and collaborators. Their README credits Gemini 4 Neon with the solver and
sweep and Claude Opus 5.5 with the square-array derivation and audit.
The upstream code is MIT-licensed. The public data are CC BY 4.0. Both
notices are in upstream/LICENSE.md. The input-file commit was
af997dd25e737ffaa3adb0cd4315d2574ac17ca2. The diagnostic code, selected
geometry runs, controls and figure were made for this local follow-up.
https://github.com/karlijoyj-web/oscillon-phased-array/blob/af997dd25e737ffaa3adb0cd4315d2574ac17ca2/README.md#the-shift
https://creativecommons.org/licenses/by/4.0/

For experimentally studied angular diffraction see B. Jack, M. J. Padgett
and S. Franke-Arnold, New Journal of Physics 10, 103013 (2008).
https://doi.org/10.1088/1367-2630/10/10/103013
For angular modes in sparse circular arrays see Wang, Szekerczes and
Afanasev, Journal of Physics Communications 6, 025005 (2022).
https://arxiv.org/abs/2109.12988
For a different amplitude modulation in excited oscillons see Physical
Review E 110, 014203 (2024). It concerns resonant decay of excited oscillons.
https://doi.org/10.1103/PhysRevE.110.014203
