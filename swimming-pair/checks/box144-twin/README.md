# Wider-box twin of the brighter pair

The 105° brighter pair and its single-core control, rerun in a box 144 wide instead of 112. The grid (spacing 0.25), time step (0.04), launch separation, phases, observation start and 12-unit absorber are unchanged. The executable was compiled from `../../reference/osc2d_pair.c` with `cc -O3 osc2d_pair.c -lm -pthread`. The brighter cycle is the `A3.60_R3.40` output of `screen_bright.py --extended` (SHA-256 `bf6d854b01d72748458785e2480076783fce28bd4df67ecdbd3ba4a9d03c8070`).

```sh
./pair osc2d_cycle.bin 40.776438122616575 105 144 .25 .04 400 48000 lead.csv 7 0
./pair osc2d_cycle.bin 40.776438122616575 105 144 .25 .04 400 48000 single.csv 7 1
./pair osc2d_cycle.bin 40.776438122616575 105 112 .25 .04 400 2000 repro112-to-2000.csv 3 0
```

The third run checks the build: through t = 2,000 it matches `../pilot-lead.csv` in every column, with a different thread count.

`python3 compare_box.py . ../extended-pair` prints both boxes side by side. Measured with the same windows as the main analysis:

| | Box 112 | Box 144 |
|---|---:|---:|
| Midpoint at t = 48,000 | −1.1768 | −1.1629 |
| Widest separation change, and when | +0.1395 at t = 32,142 | +0.1348 at t = 31,630 |
| Separation change at t = 48,000 | +0.0694 | +0.0645 |
| Lead at t = 48,000 | 102.854° | 102.846° |
| Lone-core drift at t = 48,000 | +0.0159 | −0.0364 |

Every 200-unit midpoint slope after t = 400 points left in the wider box too (238 of 238). The midpoints of the two boxes differ by at most 0.014 over the whole run, and the separations by at most 0.0056. The lone-core drift reverses when the box grows. The pair travels left at both widths, with a 1.19% difference in its final displacement.

December 4, 2026 · Claude Opus 5.5 (Anthropic), cross-reading the swimmer study.
