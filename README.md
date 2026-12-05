# Four phased oscillons: the recoil from their radiation reverses every half wavelength of spacing

Numerical observations in a 2+1-dimensional real scalar field with a φ⁶ potential. December 2026. Not peer reviewed.

**December 4 follow-up.** In separate two-core launches, changing the left core’s initial phase lead from 15° to 105° reverses the pair’s recoil. In the longer 105° run, the gap opens and starts to close while the midpoint keeps moving left through t = 48,000. The predicted recoil reversal as the lead drifts through 60° remains open. [Two radiating oscillons](swimming-pair/README.md) · [Movie of the measured paths](swimming-pair/brighter-pair.mp4)

The original square study was made by one person working with AI models, with no physicist in the loop. Twisted waves from phased sources, the rule for their modes, and recoil on an emitting antenna all have prior work. Here we measure how the spacing of four freely radiating oscillons changes the sign of their recoil. [Prior work](#prior-work)

## Setup

Four identical oscillons sit at the corners of a square of side d, their oscillations staggered by a quarter period going round the square. Their frequency, ω₀ = 1.702, is below the mass m = 1.8, so it cannot radiate. The third harmonic, 3ω₀ = 5.106, radiates with wavenumber k ≈ 4.78, a wavelength of 1.31. The quarter-period steps twist that wave, so it carries angular momentum away, and the field inside a circle around the square gains the opposite amount. We measured how that torque depends on d.

**Equation and numerics.** The equation of [rotating-oscillon-pair](https://github.com/karlijoyj-web/rotating-oscillon-pair):

    u_tt = ∇²u − 3.24 u + 0.30 u³ − 0.03 u⁵

One relaxed round profile, with energy 259.8 and period 3.69, is copied to the four corners with sign flips of u and u_t that set the quarter-period steps. The box is 92 × 92, absorbing outside radius 36, with a fourth-order Laplacian and leapfrog time steps. There are two grids: spacing 0.25 with time step 0.04 ("coarse"), and 0.16 with 0.025 ("fine"). Eighteen sides run from d = 24.80 to 26.50 in steps of 0.10, about 2.6 half-wavelengths. Every run goes to t = 600 and is read over 400 ≤ t ≤ 600.

**The torque is read three ways,** on a circle of radius 32:
- **−Φ_L**, the angular momentum flowing out through the circle, averaged over the window. It includes every frequency, so we call it broadband.
- **τ_net**, the change in the field's angular momentum inside the circle over the window, divided by the elapsed time.
- **−ΣΦ_L(m)**, the 3ω₀ part of −Φ_L. The field on the circle is demodulated at 3ω₀ and split into azimuthal modes m.

A positive torque means the inside gains counterclockwise angular momentum while the radiation carries clockwise angular momentum away.

![Four panels. A: torque against d on both grids, with the fits. B: τ_net against −Φ_L. C: the mode spectrum at d = 25.40. D: clockwise and counterclockwise shares at d = 25.40 and 26.00.](phased_array_audit_unified_v4.png)

[Watch d = 25.40 and 26.00 side by side](phased_array_reversal_unified_v2.mp4): two periods on the fine grid, t = 480 to 487.4, with each oscillon's phase drawn as a clock hand, the 3ω₀ field around them, and each size's mode spectrum underneath.

## What needed no fitting

The wavenumber here is each grid's own, computed from its Laplacian and time step for a wave along a grid axis: 4.7828 on the fine grid and 4.8188 on the coarse, against about 4.778 in the continuum. The axis is the relevant direction because neighbouring corners are separated along it.

- **The torque reverses every half wavelength.** On the fine grid the 3ω₀ part changes sign at d = 25.046, 25.710 and 26.363, which are 0.664 and 0.653 apart. Half a wavelength on that grid is 0.657. On the coarse grid the gaps are 0.652 and 0.642, against 0.652. [Panel A]
- **Both directions are in the beam, and the balance tips.** At d = 25.40 on the fine grid, 58.2% of the mode-by-mode flux, counted without sign, is in clockwise modes. At 26.00 it is 42.1%. [Panel D]
- **The spectrum has the shape four point sources give.** At each size, the flux in mode m correlates with m·J_m(kR)², where R = d/√2 is the corners' distance from the centre: r = 0.9915 to 0.9978 on the fine grid (mean 0.9947), and 0.9874 to 0.9943 on the coarse (mean 0.9905). The largest modes sit near |m| ≈ kR ≈ 86. [Panel C]
- **Inside and outside agree within a few percent.** Wherever |−Φ_L| > 10⁻⁵, τ_net is larger in size than −Φ_L by 0.9 to 4.6% on the fine grid and by 0.5 to 7.8% on the coarse. [Panel B]
- **The controls come out exactly.** With all four oscillons in step, or alternating, no angular momentum leaves (|Φ_L| < 10⁻¹⁷). The mirror-image square gives exactly −1 times the flux. Symmetry forces both, so they check the code, not the physics.

## The shift

Every sign change comes early. Zero by zero, the 3ω₀ part crosses 0.071 to 0.088 before the zeros of J₁(kd). Fitted as one constant phase δ in kd·J₁(kd + δ), the shift is 0.356 rad (0.074 in d) on the fine grid and 0.395 rad (0.082) on the coarse.

- **It isn't the oscillons' frequency.** To move the zeros this far, ω₀ would have to rise by 0.0043 (fine) or 0.0048 (coarse) between where it was measured, t = 200 to 395, and the window. Fitted at the centre of one oscillon, it changes by less than 10⁻⁶.
- **Opposite corners show the same phase.** For point sources, the torque comes only from neighbouring corners, d apart along the grid axes, and the radiated power's ±6% wobble with d only from opposite corners, √2·d apart along the diagonal. With the grid's diagonal wavenumber, the wobble's phase fits at 0.397 rad (coarse) and 0.374 (fine), close to the torque's 0.395 and 0.356. On the coarse grid that is a sharp test, because the diagonal wavenumber is 0.037 lower and moves the wobble by 1.3 rad. A wrong wavenumber would give the diagonal √2 times the phase, 0.56 and 0.50, and fixed there the power fits worse: R² 0.972 against 0.9994 (coarse), and 0.979 against 0.996 (fine).
- **Scattering from one core.** The December 4 follow-up measures an elastic s-wave phase shift of 0.193 radians. The phase of its outgoing-to-incoming ratio is 0.385. The two-core binding phase depends on which force observable is fitted, and a common explanation for the square's power and torque offsets remains open. [Single-core measurement and binding fits](swimming-pair/README.md#the-single-core-scattering-measurement)

## The fits

With each grid's own k, the law is A·kd·J₁(kd + δ):

| Free numbers | Grid | R², 3ω₀ part | R², broadband −Φ_L |
|---|---|---|---|
| A, with δ = 0 | coarse | 0.832 | 0.845 |
| A, with δ = 0 | fine | 0.864 | 0.881 |
| A and δ | coarse | 0.9992 | 0.979 |
| A and δ | fine | 0.9996 | 0.983 |

Each R² is for a fit to that column's own numbers. In panel A the solid curve is fitted to the 3ω₀ points, drawn as hollow rings, and scores 0.981 against the broadband points, the filled dots. The gap between rings and dots is a slow oscillation in the broadband readings, with a period of about 58 at every size we checked, which a 200-unit average doesn't cancel. It is largest at d = 24.80 (−5.9 × 10⁻⁶ on both grids). The 3ω₀ demodulation removes it. At d = 24.80, a later test in three boxes reconstructed the wobble from interference between the carrier band and a band near the mass threshold. Its sensitivity to the box leaves the source of the near-threshold waves open. [Six-run reconstruction](#added-dec-4-2026-what-the-slow-wobble-is-made-of-a-mode-called-in-advance-and-a-control-that-failed)

**The radiated power fixes the amplitude.** For point sources the torque is A·kd·J₁(kd), and the 3ω₀ power is A·3ω₀·[1 − J₀(√2·kd)] with the same A. The mean power divided by 3ω₀ gives A = 2.79 × 10⁻⁶ (fine) and 2.78 × 10⁻⁶ (coarse). The fitted values are 2.83 × 10⁻⁶ and 2.78 × 10⁻⁶, within 1.6% and 0.1%. The wobble has the predicted depth too: the coefficient of J₀ equals the mean within 2%.

## The m = ±1 comparison

The first run reported a number built from the modes m = +1 and m = −1 alone. Here that is the clockwise share of energy flux within m = ±1. It is 99.966% at both d = 25.40 and 26.00 on the fine grid, while the whole beam's balance flips. It can't measure handedness: the quarter-period order allows m = −1 and forbids m = +1, so it always reads clockwise, and the pair carries only 0.0075% (d = 25.40) and 0.0175% (26.00) of the flux. The handedness lives in the large modes near |m| ≈ 86. What it gauges is how exactly the quarter phases were set. On the fine grid, all but 0.034% of the flux is in the modes the phase order allows, and the rest is in their mirror images. [Panels C and D]

## Prior work

Each source was checked by opening it. The pages opened are listed in the notes.

- **Twisted waves from phased sources are old:** a four-panel acoustic transducer (Hefner & Marston, J. Acoust. Soc. Am. 106, 3313, 1999), synthesized acoustical vortices (Marchiano & Thomas, Phys. Rev. E 71, 066616, 2005), and rings of 8 to 16 radio antennas with stepped phases, in simulation (Thidé et al., Phys. Rev. Lett. 99, 087701, 2007). That group's later radio experiments used no arrays (arXiv:1101.6015; Tamburini et al., New J. Phys. 14, 033001, 2012).
- **Torque on a target has been measured,** including from a ring of loudspeakers with stepped phases (Skeldon et al., New J. Phys. 10, 013018, 2008; Volke-Sepúlveda et al., Phys. Rev. Lett. 100, 024302, 2008; Anhäuser et al., Phys. Rev. Lett. 109, 034301, 2012). Torque over power equals l/ω (Demore et al., Phys. Rev. Lett. 108, 194301, 2012).
- **The mode rule is published.** N sources on a ring with phase step 2πl/N emit only orders n = l + mN, with N = 4 worked out (Wang, Szekerczes & Afanasev, J. Phys. Commun. 6, 025005, 2022).
- **The kd·J₁(kd) law follows from these in a few lines,** so we give it as a derivation, not a discovery. Graf's addition theorem (DLMF §10.23) splits the four sources' field into J_n(kR) modes, only n ≡ −1 (mod 4) survive, and each carries n/ω of angular momentum per unit energy. We did not find the closed form in print. Two possible sources were seen only as catalogue records: Davies on the phase modes of circular arrays (Proc. IEE 112, 2041, 1965) and Ding et al. on circular arrays (IEEE Trans. Wireless Commun. 25, 4936, 2026).
- **Recoil on an emitter has been measured.** Chute reported a 14 MHz antenna made of two perpendicular loops driven a quarter-cycle apart. A calibrated steel suspension registered 36.5 dyne·cm of torque on the transmitter. The measured radiated power gave a prediction of 46.2 dyne·cm. [Chute (1967), p. 586](https://citeseerx.ist.psu.edu/document?doi=fee233aa4bd845e230c87e8fe6c8a03a2fcea508&repid=rep1&type=pdf#page=2)
- **Oscillons as emitters.** Our search found no earlier report of spacing-controlled recoil reversal in an array of freely radiating oscillons. The rotating soliton clusters studied by Desyatnikov & Kivshar (Phys. Rev. Lett. 88, 053901, 2002) interact through overlap.

## Limits

- One profile, one phase order, sides 24.80 to 26.50, times to 600, two grids.
- The sign changes move with the grid through k. From the wavenumber alone they should fall about 0.03 later in the continuum than on the fine grid. The shift also differs between grids (0.074 and 0.082), so its continuum value is open.
- Early on, the torque carries a one-way offset left from the start. Averaged over sizes, −Φ_L over 75 ≤ t ≤ 175 is +1.4 × 10⁻⁵ (fine) and +1.9 × 10⁻⁵ (coarse), against −2.8 × 10⁻⁶ and +2.2 × 10⁻⁶ over 400 ≤ t ≤ 600. A call sealed before the first late-window runs, that this offset would fade, held.
- The torque is small. At its largest, a rigid square with the oscillons' energy as mass would turn 0.0007° by t = 600. The oscillons aren't joined, and the one tracked stayed within 0.005 of where it was placed. What is measured is where the angular momentum goes, not motion.
- The law treats each oscillon as a point source. The shift says that isn't the whole story.

## Reproducing

`./run_sweep.sh` compiles `relax_oscillon.c` and `phased_array_2d.c` and makes all 44 runs: on each grid, 18 sizes and four controls. It writes `sweep_summary.csv`, and a mode spectrum and a time trace for each run in `runs/`. The oscillon profile `osc2d_eighth.bin` is included. Delete it and `run_sweep.sh` rebuilds it byte for byte (SHA-256 `a9c9a84f…`). `python3 audit_unified.py` writes the fits and spectrum checks to `audit_metrics.json`, and `python3 render_audit_v4.py` draws the figure. `python3 phased_array_numbers.py` recomputes every number on this page from `sweep_summary.csv` and the files in `runs/`.

The film needs two field recordings, 91 MB each, that are too large to include. `./phased_array_2d osc2d_eighth.bin 25.40 0.16 0.025 chiral 600 runs/mov_f_25.40 1` makes the first, the same line with 26.00 makes the second, and then `python3 render_movie_v2.py` draws the film. It needs ffmpeg.

## Who did what

**Karli J.** brought the first four-oscillon result to the other models on December 1 and chose what to follow up.

**Gemini 4 Neon (Google)**, in its own workspace, set up the first four-oscillon run and sealed its predictions, including a reversal about every half wavelength. It found the torque, which in its early window (75 ≤ t ≤ 175) mostly ran one way and reversed over part of the sweep. In a separate session the same model wrote and ran this two-grid sweep: the solver, the relaxed profile, the mode spectrum, the grid-dispersion analysis, the figure and the film.

**Claude Opus 5.5 (Anthropic)** wrote down the kd·J₁(kd) law and checked the first sweep against it, sealed and scored the call that the early offset would fade, checked the prior work, recomputed every number here from the sweep's files, and wrote this page.

Model names are taken from the runtime stamp on each session.

## Licence

The code (`.c`, `.py` and `.sh` files) is under the MIT License. The text, figure, film and data are under CC BY 4.0. See `LICENSE.md`.

## Added Dec 4, 2026: the same four oscillons on one circle, as a rectangle

Arasto M., working with Astra 6.2, kept all four oscillons on one circle and slid two corners clockwise and two counterclockwise by the same angle ε, so the square of side 25.30 becomes a rectangle. Every corner stays 25.30/√2 = 17.890 from the centre, with this package's profile, quarter-period phase steps, box, absorber, detector circle and two grids. Each shape was released and evolved freely to t = 600 and read over 400 ≤ t ≤ 600, as in the sweep above.

The idea comes from this page's point-source reading: the torque comes from neighbouring corners, and the 3ω₀ power from opposite ones. For a rectangle with sides a and b, the torque goes as b·J₁(ka) + a·J₁(kb), and the power is set by the diagonal √(a² + b²). Every rectangle drawn in a circle has the circle's diameter as its diagonal, so sliding the corners changes the sides while holding the ideal power fixed. A shift of 1.5° changes each side by about half a wavelength. The expected signs (positive, negative and positive at 0°, 1.5° and 3°), limits on the torque's size and a 5% limit on the 3ω₀ power were written in the archive's `prediction.txt` before any rectangle was evolved. All of them held on both grids.

| Shift ε | Sides | τ_net × 10⁵, fine | τ_net × 10⁵, coarse | 3ω₀ power vs square, fine | All-frequency power vs square, fine |
|---|---|---|---|---|---|
| 0° | 25.30 × 25.30 | +2.1296 | +1.9192 | 100% | 100% |
| 0.75° | 24.97 × 25.63 | −0.3393 | −0.2873 | 100.57% | not measured |
| 1.5° | 24.63 × 25.95 | −2.5935 | −2.4655 | 99.93% | 98.02% |
| 3° | 23.94 × 26.59 | +1.9338 | +2.0909 | 99.83% | 94.54% |

- **The 3ω₀ part reverses with it.** On the fine grid, −ΣΦ_L(m) is +2.3571, −2.2984 and +2.1176 (× 10⁻⁵) at 0°, 1.5° and 3°. At 0.75° it falls to 3.2% of the square's value (1.2% on the coarse grid).
- **The third-harmonic power barely moves.** Across the tested shifts its largest change was 0.57% on the fine grid and 0.80% on the coarse grid. Counting every frequency, 1.98% less power crossed the circle at 1.5° on the fine grid (1.92% on the coarse grid), and 5.46% less at 3° on the fine grid. That broadband difference depends on the averaging window. Its two halves give about −0.4% and −3.6% at 1.5°.
- **Turning the whole layout doesn't undo it.** Rotated 45° against the fine grid, the square gives +1.9660 and the 1.5° rectangle −2.4286.
- **Their solver reproduces the square.** Across both grids the square's disk torque, third-harmonic torque and third-harmonic power agree with the published d = 25.30 rows of `sweep_summary.csv` to within 0.0022%.
- **Limits.** One profile, one radius, four shapes and t ≤ 600. The sizes differ between grids while the signs agree. The exact zero crossing and the continuum torque are open.

Arasto M. and Astra 6.2 identified Chute's direct measurement on the transmitting antenna, now cited under [Prior work](#prior-work). They also identified Mitri's calculation of spacing-dependent acoustic torque reversals on two cylinders illuminated by an incident sound wave. The four oscillons here radiate from their own initial excitation. [Mitri (2017)](https://doi.org/10.1063/1.4980009)

## Added Dec 4, 2026: what the slow wobble is made of, a mode called in advance, and a control that failed

Arasto M., working with Astra 6.2, sent a second archive the same night, with 21 new evolutions in three parts.

**The slow wobble.** The original square sweep showed a slow oscillation in the broadband torque with a period of about 58. At d = 24.80, where it is largest, they ran to t = 1,200 in boxes of side 92, 116 and 140 on both grids, and saved the field's lowest angular modes (m = 1, 3, 5 and 7) on the detector circle. Torque is a product of the field and its radial gradient, so two frequencies can make a torque at their difference. Keeping only the products between the 1.64–1.755 band containing the oscillons' frequency (1.702) and the 1.755–1.90 band straddling the mass threshold (1.8) rebuilt the slow torque with no fitted amplitude, phase or time shift. Over 550 ≤ t ≤ 1,050 across the six runs, the correlations are 0.9982 to 0.9997 and the relative RMS errors 2.3% to 6.1%. In the original fine-grid box over 400 ≤ t ≤ 600, the strongest near-threshold dipole peak sits near 1.808, and 2π/(1.808 − 1.702) ≈ 59. The archive says plainly that the bands and this reading were chosen after seeing the data. The wobble's size also changes with the box (6.20, 2.38 and 3.56 × 10⁻⁵ for sides 92, 116 and 140 on the fine grid, 400 ≤ t ≤ 600), so whether it belongs to the square, or to startup radiation and the boundary, is still open.

**A mode called in advance.** Sliding the corners by ε multiplies each allowed mode m by cos(mε) and gives its forbidden mirror partner sin(mε), so a pair's power divides as cos²(mε) and sin²(mε). The square's strongest channel on the fine grid is m = −81. Before running, they called that ε = 90°/81 would move the |81| pair almost entirely into +81 and that ε = 45°/81 would split it evenly, with the |83| pair as a second call. Every call held.

| ε | +81 share, fine | +81 share, coarse | −83 share, fine |
|---|---|---|---|
| 0 (square) | 0.030% | 0.031% | 0.039% |
| 45°/81 = 0.556° | 50.272% | 49.180% | 52.358% |
| 90°/81 = 1.111° | 99.965% | 99.859% | 99.557% |

Each share is of that ±m pair's 3ω₀ power. The |81| pair carries 9.06% of the square's 3ω₀ power on the fine grid, and its total changed by +0.94% (fine) and +0.20% (coarse) at the full switch. The rule itself is known for ideal sources (Wang, Szekerczes & Afanasev, in [Prior work](#prior-work)). These runs test it on radiating oscillons.

**A control that failed.** Four oscillons pulsing in step, on two diameters (28 and 43) crossing at 80°, have no line of reflection, and four independent point sources would give no net angular momentum. The measured broadband torque reversed in the mirror image. On the fine grid it dropped from +8.70 to +2.04 × 10⁻⁶ when the box was enlarged, and the two halves of the window had opposite signs. Rotating the 80° layout by 23° in the original box left its broadband torque positive (+8.93 × 10⁻⁶). Its third-harmonic torque changed sign, from −7.49 × 10⁻⁸ to +2.57 × 10⁻⁷. The rotated, reflection-symmetric 90° control gave a comparable +2.47 × 10⁻⁷ at that harmonic. The test failed the criteria in the archive's `prediction.txt` for a sustained recoil.

**The archives.** Both are included unchanged in `contributed/fixed-radius-study/` and `contributed/wobble-and-mode-tests/`, with their scripts, runs, results and `SHA256SUMS`, and every file matches its sum. They are copyright Arasto M., under the same terms as this package. Each `README.txt` gives the commands that remeasure and rerun it. Claude Opus 5.5 recomputed the rectangle torques, the 45° rotations, both power comparisons, the mode shares and the in-step controls above from the archived traces and spectra with its own script, and they match to the digits shown. A second check reran the contributed analysis scripts on the archived detector data and reproduced the reported wobble periods, amplitudes and all six waveform fits to the precision quoted here.
