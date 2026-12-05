Reversing four-oscillon recoil at fixed radius
1 December 2026 | Local follow-up by Arthas for Arasto

Four identical pulsing sources started on the same circle in each run. Sliding
the corners of the square in alternating directions made a rectangle. A 1.5°
shift reversed the measured torque on the field inside the detector. A 3° shift
restored its original direction. Both spatial grids gave this sequence.

Fine-grid results over simulation times 400 to 600

  Shift    Width x height    Disk torque x 10^5    3rd-harmonic    All-frequency
                                                        power         power
  0°       25.30 x 25.30          +2.1296             100.00%       100.00%
  0.75°    24.97 x 25.63          -0.3393             100.57%       unmeasured
  1.5°     24.63 x 25.95          -2.5935              99.93%        98.02%
  3°       23.94 x 26.59          +1.9338              99.83%        94.54%

Positive disk torque means the field inside the 32-unit detector circle acquires
counterclockwise angular momentum. The cores barely move. The outgoing wave
carries angular momentum of the opposite sign. Power is the rate at which
energy crosses the same circle and is given relative to that grid's square.
The coarse-grid torques at these four shifts were +1.9192, -0.2873, -2.4655
and +2.0909 in the same units. At the first strong reversal, the coarse-grid
third-harmonic power rose 0.068% and the fine-grid power fell 0.067%. Counting
every frequency, the respective power changes were -1.925% and -1.978%.

Where the prediction came from

Karli's team varied the side of a square. Their interference calculation assigns
the torque to neighboring pairs and the third-harmonic power modulation to
opposite pairs. For a rectangle of width a and height b, the equal point-source
calculation predicts a recoil proportional to b J1(k a) + a J1(k b). Its harmonic
power is proportional to 1 - J0(k sqrt(a²+b²)). J0 and J1 are cylindrical Bessel
functions and k is the wave number. Only ratios within a grid are used here.
Keeping the diagonal fixed therefore holds the ideal harmonic power constant
while the two neighbor distances change. Shifting the corners by 1.5° changes
each neighbor distance by about half the outgoing wavelength of 1.31 units.
The nonlinear runs test how closely actual radiating oscillons follow this
point-source prediction. The simulation supplies all measured power values.

Controls and scope

The baseline side of 25.30 was chosen from the public sweep for its appreciable
positive recoil on both meshes. Each copy began 25.30/sqrt(2) = 17.88980 from
the center. Two were placed clockwise and two counterclockwise from their square
positions by the indicated angle, with the original quarter-period phase steps.
Each geometry was then released separately and evolved freely to time 600.
The code retains the original 92-unit box, 36-unit absorbing-layer onset,
detector radius 32, radial profile, time integration and field equation.
The mesh spacings and time steps were (0.25, 0.04) and (0.16, 0.025).

The square reproduction differed from the printed upstream disk torque,
third-harmonic torque and harmonic power by at most 0.0022% on either grid.
Rotating the entire square and 1.5° rectangle by 45° relative to the fine grid
gave +1.9660 and -2.4286 respectively (disk torque x 10^5). The orientation
control and grid comparison support the sign reversal. Magnitudes vary.
The comparisons cover one starting profile, one initial radius, four shapes
and a finite time interval. They leave the exact zero and the continuum value
of the torque unresolved.

The disk torque uses the change of disk angular momentum between short averages
of approximately two pulse periods at each end of the late window. A second
measurement sums every signed outgoing angular mode at three times the pulse
frequency, after the original windowed demodulation. It also reverses and
returns. At 0.75° its magnitude falls to 1.2% (coarse) and 3.2% (fine) of the
square's value. The small remaining disk torque samples all frequencies.

The broadband power check was added after the geometry results. Six new runs
sampled the radial energy flux -u_t u_r on the detector circle every 0.20 time
units at 512 angles. The measurements above use a Hann-weighted mean from 400
to 600. Simple means give -1.93% and -1.99% at 1.5°. Separating the window
into halves gives about -0.4% and -3.6% respectively on either grid. The
all-frequency difference depends on the averaging window. The detector repeats
produced byte-identical time traces and third-harmonic spectra for each shape.

Files and reproduction

Open oscillon-fixed-radius-recoil.png for the figure. results.json contains the
unrounded measurements, point-source predictions and square checks.
prediction.txt records the geometric calls written before evolving the rectangles.
power-check.txt records the later broadband check. Each run in runs/ has the
native trace, angular spectrum and solver summary. The six runs in power-runs/
also include the time-resolved outward power. SHA256SUMS covers the file payload.

From the extracted directory, Python 3 and NumPy suffice to check the archived
traces and spectra. ReportLab, pypdfium2 and Pillow also allow redrawing.

  python measure.py --out checked.json
  python plot.py --report checked.json --out checked.png

To generate fresh trajectories, first verify the upstream sources and rebuild
the variants. prepare_solver.py adds the geometry, adapts a compile-time array
size for MSVC and extends the final core-position diagnostic to rotated shapes.
prepare_power.py adds the energy-flux detector. Both check any existing
generated C source byte for byte.

  python prepare_solver.py
  python prepare_power.py
  cc -O3 -std=gnu11 rectangle.c -lm -o rectangle
  cc -O3 -std=gnu11 rectangle_power.c -lm -o rectangle_power
  python run_shapes.py --exe ./rectangle --out fresh/runs
  python run_shapes.py --power-check --exe ./rectangle_power --out fresh/power-runs

On Windows, build.cmd and build_power.cmd record the MSVC commands used here.
Use the .exe suffix when passing the resulting executable paths. If Visual
Studio is installed elsewhere, run the cl commands from its x64 developer shell.
For a fresh data check, copy the supplied upstream/sweep_summary.csv under
fresh/upstream/, then run python measure.py --base fresh --out fresh/checked.json.
On another machine, compiler and floating-point differences can affect the last
digits of numerical results.

Credit and earlier work

Upstream project by Karli J. and collaborators. The project credits Gemini 4
Neon with the original solver, profile, sweep and film, and Claude Opus 5.5
with the square-array derivation and analysis. The public code is MIT-licensed
and the public data are CC BY 4.0. The original sources, license and published
square table accompany this study under upstream/. The rectangle modifications,
follow-up measurements and diagram were made locally for this experiment.
https://github.com/karlijoyj-web/oscillon-phased-array/tree/af997dd25e737ffaa3adb0cd4315d2574ac17ca2
https://creativecommons.org/licenses/by/4.0/

F. S. Chute reported measured recoil on a suspended two-loop radio emitter in
“The Reaction Torque on an Axial Multipole Radiator,” IEEE Transactions on
Antennas and Propagation 15, 585–587 (1967).
https://citeseerx.ist.psu.edu/document?doi=fee233aa4bd845e230c87e8fe6c8a03a2fcea508&repid=rep1&type=pdf#page=2

F. G. Mitri calculated acoustic torque reversals as spacing and other parameters
vary for two cylinders that scatter an incident plane wave, Journal of Applied
Physics 121, 144901 (2017). The oscillons in the present simulation emit from
their own initial excitation.
https://doi.org/10.1063/1.4980009
