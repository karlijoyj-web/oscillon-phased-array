# Two radiating oscillons can restore their separation while their midpoint accelerates

December 4, 2026. Two-dimensional numerical study. Two identical localized pulses start at rest in the same real scalar field as the four-source experiment. Each supplies radiation from its own stored energy. Moving the left pulse’s initial phase lead from 15° to 105° reverses the pair’s recoil. At either lead, a separation prepared slightly too small begins to open and one prepared slightly too large begins to close. The simulations resolve the onset of binding and motion. Their duration leaves long-term orbital stability open.

![Independently fitted phases for two binding observables across 21 separations, and measured paths of a brighter pair, its reflection and one isolated core.](pair-comparison.png)

## Recoil and restoring force

The quiet cores each have energy about 260. Their fundamental frequency is below the mass threshold. The third harmonic radiates, and its axial wavelength on the coarse grid is 1.304. The primary solver uses a saved 720-phase cycle, opposite half-phase offsets about a common peak, and disjoint initial supports. It measures the horizontal flow of wave momentum through circles around each core and the pair. Positive recoil means momentum gained toward the right. The midpoint is the arithmetic mean of the two energy centroids.

The table gives the third-harmonic recoil on the fine grid (spacing 0.16, box width 112), in units of 10⁻⁷. At both separations the 60° launch continues to radiate. Its third-harmonic recoil is below 0.08% of the corresponding 30° magnitude. Small broadband forces at 60° remain measurable.

| Initial separation | 30° left lead | 60° left lead | 90° left lead |
|---|---:|---:|---:|
| 39.75 | −3.647 | +0.00275 | +3.659 |
| 40.40 | +3.625 | −0.00101 | −3.632 |

At the central separation 40.485 on this grid, the 15° and 105° midpoints moved +0.0001467 and −0.0001461. Their third-harmonic recoil magnitudes differed by 0.34%. For nudges of ±0.15, the measured third-harmonic restoring forces at the two leads agreed within 1.1% on the fine grid and within 10.6% across all three setups. In four longer coarse runs, through time 3,500, the midpoints moved about 0.00239 in opposite directions and the separation recovered 2.6–3.2% of its initial nudge. [Measurements by grid and phase](measurements.json)

Four additional one-body controls retain the same left-core phase, launch position, grid and observation interval as the central swimming pair. On the fine grid the pair displacements were 22.6 and 22.1 times the corresponding single-core drifts for 15° and 105°. The coarse-grid ratios were 25.6 and 26.7. The comparison uses the centroid of the occupied core in each one-body run. [Matched controls](checks/quiet-controls/)

## Which binding observable has the 0.40-radian shift?

For 21 in-phase separations from 38.80 to 41.80 we fit A Y₁(kd + δ) with the axial coarse-grid k = 4.8188 held fixed. Each row uses the same runs and estimates its own amplitude and phase.

| Observable | δ in radians | R² |
|---|---:|---:|
| Change in core relative momentum per unit time | 0.3963 | 0.9948 |
| Third-harmonic stress on the two core circles | 0.2798 | 0.9841 |
| Broadband stress on the same circles | 0.5097 | 0.3528 |

The relative momentum rate crosses from positive to negative at d = 38.868, 40.187 and 41.473 by linear interpolation. Their spacings are 1.319 and 1.286. The recorded momentum uses two endpoint windows. The harmonic stress is obtained by demodulating the field throughout the observation interval. The broadband stress includes the other frequencies as well. The numerical distinction matters at the precision needed to compare phases. [Per-run values](primary-summaries.csv) · [Fit code](audit.py)

## The single-core scattering measurement

The original prediction named the single-core s-wave phase shift δ₀. It specified the range 0.35–0.40 radians with tolerance ±0.12. The primary radial scattering solver gives δ₀ = 0.19269, below the lower bound 0.23. **The prediction missed.** Its outgoing-to-incoming complex ratio, normalized by an empty-domain run, has argument 2δ₀ = 0.38538. Doubling the phase follows the scattering convention δ = arg(S)/2. Its numerical proximity to some array fits was identified after the measurement.

Solving the static radial wave equation for the time-averaged potential gives arg(S₀) = 0.37266 for the monopole and arg(S₁) = 0.37817 for the dipole. In the time-dependent core, four incoming phases give 0.3733–0.3903 and 0.3788–0.3962 respectively. The elastic-channel amplitude also varies. The square’s fine-grid torque fit gave 0.356, and its diagonal power fit gave 0.374. Connecting these measurements calls for a derivation that predicts the fitted observable and its phase on each grid. [Static partial waves](checks/static-phase.txt) · [Driven partial waves](checks/scattering-phases.txt) · [Four-source measurements](../README.md#the-shift)

## How the original predictions scored

- **Phase and spacing.** All six signed or near-zero recoil predictions passed in each setup. The 30° and 90° powers agreed within 0.65% in each comparison. The sealed 3–6% recoil fraction held on the fine grid (about 5.0%) and missed on both coarse grids (2.2–2.5%). The separate momentum-balance test required 5% agreement. At 30° and 90°, all eight width-112 cases passed, and three of the four width-144 cases missed (5.4–14% error). All six 60° cases missed on that percentage measure (35–94% error relative to the small broadband flux). Overall, nine of 18 met the stated balance threshold.
- **Unequal radiation from the cores.** The predicted sign changes with phase and separation passed on the fine grid. At 60° its residual difference was about −0.72% of the pair’s emitted third-harmonic power. The prediction specified a zero without a numerical tolerance. **The 60° zero missed on both coarse setups.** At both separations its magnitude (3.00–3.23% of the emitted power) exceeded at least one of its 30° and 90° neighbours. At separation 39.75 in the width-112 box, the difference was −3.00% at 60° and −0.30% at 30°. That setup also missed the predicted sign change between 30° and 90° at this separation. For the in-phase controls, mirror symmetry requires equal radiation from the two cores. Their absolute differences stayed below 6 × 10⁻¹⁹.
- **Binding.** The rung spacing passed. Restoring crossings in the core relative momentum fall 1.319 and 1.286 apart against the sealed 1.314 ± 0.04, and every ±0.15 nudge moved back toward its rung on all three setups. The prediction defined the binding force as half the difference of the two core forces and left its numerical estimator unspecified. The relative momentum fit (0.396) falls inside the proposed 0.35–0.40 range. The third-harmonic stress (0.280) and poorly constrained broadband stress (0.510) fall outside. A common phase across estimators remains unresolved. The single-core scattering prediction missed.
- **Swimming.** All three setups pass the specified 15% restoring-force and 10% opposite-recoil comparisons for the two leads and nudged gaps. This is a finite-time acceleration test. [Original sealed wording](reference/sealed_whale_predictions.json) · [Recalculable scores](measurements.json)

## A brighter pair and a forecast reversal

A prospective test screened eight alternative Gaussian cores. The brightest persistent profile (initial amplitude 3.60, width 3.40) emitted **5.51 times** the quiet profile’s third-harmonic power in isolation. The planned tenfold threshold was missed. The follow-on pilot used the exploratory rule recorded before launching either pair. Using the isolated sources to estimate the clock, a fixed-gap model predicted the 105° lead would reach 60° near t = 181,644. It predicted a midpoint stall near t = 363,287. Both times exceed the prescribed pilot horizon of 12,000. [Initial protocol](checks/boomerang-before.md) · [Second screen and pilot rule](checks/boomerang-extension.md) · [Numerical forecast](checks/clock-forecast.json)

At the horizon the 105° pair had moved left by 0.07135, its exact reflected launch had moved right by 0.07135, and a lone core at the same offset had drifted 0.001014. The displacement ratio was **70.3**. The reflected launch exchanges left and right. Its midpoint displacement reverses to the quoted precision, as the code’s reflection symmetry predicts. The separation opened by 0.0410 and the mean lead changed from 105.0317° to 104.9079°. Every 200-unit midpoint slope after t = 400 pointed left in the first run and right in the reflected run. The observed pair kept moving in its original direction. The predicted reversal remains untested at its forecast time. [Trajectories and calibration](checks/) · [Analysis and reproduction](REPLAY.md)

### A fourfold extension tests the binding range

By t = 48,000 the pair’s midpoint had moved **−1.1768** and its mirror **+1.1768**, equivalent to 4.71 grid cells in each direction. A single core with the same initial phase and offset drifted +0.01589. Each pair traveled 74 times that far. Around t = 32,000 the 105° pair reached its widest separation, 40.916 against an initial 40.776. It then drew closer and finished about 0.069 above its initial gap. It stayed inside the forecast’s ±0.165 range. Throughout the extension the midpoint of each pair kept moving in its original direction in every 200-unit window. [12-second movie of the measured centroids](brighter-pair.mp4)

The final measured lead was **102.854°**, compared with **102.221°** from the original fixed-gap model. We observed a turn in the separation and continued forward travel of the midpoint. The forecast for the shove to change direction at a 60° lead remains open. [Gap and phase against the forecast](gap-clock.png) · [Extension protocol](checks/gap-extension-before.md) · [Three extended trajectories](checks/extended-pair/)

A twin of the 105° pair in a box 144 wide, with the same grid, launch and 12-unit absorber, gave the same result. By t = 48,000 its midpoint had moved −1.1629, 1.2% short of the narrower box. Its separation turned near t = 31,600 at +0.135 and finished 0.065 above the start, and its lead reached 102.846°. A lone core drifted −0.0364 in the wider box and +0.0159 in the narrower one. Enlarging the box reversed the lone-core drift. The pair moved left in both boxes and its two midpoint tracks stayed within 0.014 of each other over the run. [Wider-box twin](checks/box144-twin/)

The long-run recoil depends on how the oscillating field is averaged. Fitting the third harmonic over the entire recording gives roughly three times the broadband recoil. Measuring its stress in 2,000-unit stretches, then averaging those measurements, brings the difference down to 3.7–4.0% across the two widths and the reflected run. [Force measurements on the same trajectories](REPLAY.md#why-the-long-window-recoil-is-high)

## Relation to earlier work

Umbanhowar, Melo and Swinney observed bound groups of oscillons in a vertically vibrated granular layer in 1996. Tsimring and Aranson modeled their preferred separations using oscillatory spatial tails. In relativistic scalar theory, Blaschke and colleagues described amplitude-modulated excited oscillons in one spatial dimension as bound states of two oscillons. Xue and colleagues simulated phase-dependent collisions and gravitational interactions for cosmological oscillons. [Granular oscillon molecules](https://www.nature.com/articles/382793a0) · [Oscillatory interactions in a driven layer](https://arxiv.org/abs/patt-sol/9703009) · [Two-oscillon bound states in one dimension](https://arxiv.org/abs/2502.09136) · [Realistic oscillon interactions](https://arxiv.org/abs/2510.01597)

Light-driven nanoparticle dimers exhibit binding and directed motion. Phase gradients also control identical particle pairs. Experiments on acoustically excited, contacting bubbles exhibit propulsion from radiation interaction forces. Here the separated scalar cores emit the waves from their own initial excitation in flat space. The specific result is a resolved change of recoil at a common restoring separation under a change of relative carrier phase. The primary sources examined in this review leave its priority in this particular field model open. [Reactive optical matter](https://arxiv.org/abs/1808.07519) · [Phase-controlled homodimers](https://pubs.acs.org/doi/10.1021/acs.nanolett.8b04134) · [Contacting bubbles](https://pmc.ncbi.nlm.nih.gov/articles/PMC10456507/)

Gemini 4 Neon (Google) prepared the predictions, scattering solver and primary simulations, and proposed the asymmetric radiation clock and partial-wave interpretation. GPT-6.2 (OpenAI) proposed the six phase and spacing tests, reproduced the measurements, compared the three binding observables and ran the partial-wave checks, brighter pilot and recoil diagnostics. Claude Opus 5.5 (Anthropic) proposed testing radiation binding first, predicted restoring separations one wavelength apart, requested the drift comparison and separate scoring of the phase prediction, rechecked the measurements against the raw traces and ran the wider-box twin. Karli J. commissioned the review. [Reference files and checksums](reference/SHA256SUMS)
