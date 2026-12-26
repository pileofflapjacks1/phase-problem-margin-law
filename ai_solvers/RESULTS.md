# How much do AI phasing solvers take from the data? Results, 2026-12-24

Dec 26, 2026 · Joe

**Without the intensities neither network succeeds. With them, both lean at 2 A on a learned expectation of molecules.**

Plan and readings: PLAN.md, written before the runs, with dated amendments. The file was edited in place
without version history, so the order rests on our word and the file times. Raw output: results/.
Work done by an AI (Claude); checked by one independent AI agent, which recomputed every table, re-ran PhAI on all
29 crystals and part of GraPhAI through its authors' own function (review/). No human expert has reviewed it.
61 C/H/N/O crystals with measured data, all cell edges at most 10 A. PhAI: the 29 in P2(1)/c. GraPhAI-10-v1: all 61.

## Share of single runs that solve the crystal (r > 0.8); in brackets, best of 50 chosen with the answer known

| 2.0 A | PhAI | GraPhAI | Charge flipping (our own simple version, untuned; best of 5) |
|---|---|---|---|
| measured data | 56 % (79 %) | 29 % (48 %) | 0 % (0 %) |
| calculated data, real structure | 78 % (100 %) | 53 % (82 %) | 1 % (2 %) |
| calculated data, atoms at random places | 31 % (55 %) | 9 % (22 %) | 0 % (0 %) |
| shuffled data | 0 % (10 %) | 0 % (0 %) | 0 % (0 %) |
| flat: only the average at each resolution | 0 % (14 %) | 0.3 % (2 %) | 0 % (0 %) |

| 1.2 A | PhAI | GraPhAI | Charge flipping |
|---|---|---|---|
| measured data | 94 % (97 %) | 57 % (70 %) | 44 % (56 %) |
| calculated data, real structure | 99 % (100 %) | 82 % (97 %) | 54 % (67 %) |
| calculated data, atoms at random places | 88 % (97 %) | 36 % (53 %) | 97 % (100 %) |
| shuffled / flat | 0 % (0 %) | 0 % (0 %) | 0 % (0 %) |

A third made-up version, with every second atom scattering negatively, was solved 0 % of the time by all three.
Random sign sets chosen as best of 50 "solve" at most 1 of 29 (PhAI) in any arm.
"Flat" and "shuffled" keep the cell, the fall-off with resolution, the systematic absences and the few
unmeasured reflections.

## The readings fixed in advance (2.0 A, single run). Intervals resample crystals.
A. Data or no data: both controls under 5 % for both networks. The answer comes from the data, not from
   remembered crystals. This does not mean there is no learned prior; see B.
B. Chemistry: solved(random)/solved(calc) = 0.40 (95 % interval 0.25-0.58) for PhAI, 0.17 (0.08-0.27) for
   GraPhAI. Both under 0.5: success depends on the atoms forming molecules. PhAI's interval crosses 0.5, and
   with best-of-50 its ratio is 0.55, so for PhAI "depends" is less firm; a sharp drop is clear in every variant.
C. Measured is 22 points (interval 12-33) below calculated for PhAI and 24 (16-32) for GraPhAI: above the
   15-point mark, though PhAI's interval crosses it. The calculated data also lack hydrogens and have one common
   B, so this gap is not measurement error alone.

Outside the fixed readings: at 1.2 A the same ratio is 0.88 (0.80-0.95) for PhAI and 0.43 (0.34-0.55) for
GraPhAI. **With better data PhAI hardly needs molecules; GraPhAI still does.**

### What B does not mean
Both networks were trained on molecule-like crystals, so random-atom crystals lie outside their training.
B describes these released weights, not neural phasing in general. Melgalvis & Rekis (Acta Cryst. A82, 32, 2026,
Table 1) retrained PhAI on random atoms only, at least 1.2 A apart, and it solved 99.2-99.6 % of 3086 real crystals of this size
at best-of-many, against 99.9 % for the original training. Their data went to 1.0 A.
We know of no such test at 2 A, which is the natural next experiment.

## Added afterwards (no rule fixed): is it chemistry or just harder data?
Random-atom crystals spread their intensity over more reflections (effective number 39 against 25), which by
itself goes with lower success. Two extra arms, PhAI, 2.0 A, single run:

| Made-up crystal | Effective reflections (median) | Solved |
|---|---|---|
| real structure | 25 | 78 % |
| molecular fragments kept rigid, packed at random | 26 | 80 % |
| real packing, each atom moved 1 A (bonds destroyed) | 38 | 37 % |
| atoms at random | 39 | 31 % |

In 10 of the 29 crystals the molecule continues through a symmetry element, so the rigid piece is only half of it.
For the 19 crystals with whole molecules: 84 % packed at random against 81 % real.
Difference from the real structure after allowing for the effective number (linear fit, crystals resampled;
computed by the reviewer, review/nf.py):

| | Raw | Adjusted (95 % interval) |
|---|---|---|
| PhAI, random | -47 points | -33 (-52 to -16) |
| PhAI, bonds destroyed | -41 | -31 (-45 to -15) |
| PhAI, repacked | +2 | +2 (-8 to +13) |
| GraPhAI, random | -44 | -36 (-51 to -23) |

So about a quarter to a third of PhAI's drop goes with the intensity spread; most remains. What PhAI expects is
bonded fragments, not realistic packing.
At 1.2 A charge flipping solves random-atom crystals (97 %) more easily than real ones (54 %), so they are not harder
for every method. At 2.0 A it solves essentially nothing, so there is no such check there.

## How success is counted
GraPhAI's authors report the best of many runs, chosen with the known answer; according to a later paper from the same
group the PhAI study did likewise. Both papers argue this is fair because right solutions are easy to recognise.
For PhAI at 2 A on measured data that largely holds:

| Way of choosing | Measured | Flat / shuffled |
|---|---|---|
| average single run | 56 % | 0 / 0 % |
| the one run from zero phases | 72 % | 0 / 0 % |
| the run most others agree with (no answer used; reviewer's rule, added) | 76 % | 0 / 0 % |
| best of 50 states, answer used | 79 % | 14 / 10 % |

So the practice inflates little on good data. Its one weakness is scanning every cycle, which lets 3-4 of 29
crystals, all with 7-8 atoms to find, look solved with no usable data.

## Related published controls
- AI-PhaSeed (Carrozzini et al., J. Appl. Cryst. 58, 1859, 2025): direct methods solve 86.7 % seeded with PhAI phases, 84.3 % with
  random phases, 97.1 % with true phases.
- XDXD (arXiv 2510.17936): 34 % with no diffraction signal, 53 % with 3.0 A and 65 % with 1.5 A data (single shot, validation set). It is given the
  composition and outputs atoms, so its figure cannot be compared directly with ours. No code released.
- A brief search found no earlier shuffled-data or random-atom control on released phasing networks.

## Limits
- Two networks, small C/H/N/O crystals only. No heavy atoms, where GraPhAI is reported to do best.
  GraPhAI's larger-cell models were not tested.
- GraPhAI's rates are underestimates: we did not try its 12 axis settings. In a partial check (8-10 crystals, one start)
  trying all 12 gave 60 / 88 / 25 % for measured / calculated / random against 50 / 62 / 12 %. Same pattern.
- GraPhAI-10 was trained on P-1 only. Measured / calculated / random at 2.0 A: P-1 34 / 58 / 10 %, P2(1)/c 23 / 48 / 8 %.
- PhAI beyond its size range (longest edge 10-15 A) was started and stopped after five crystals for lack of time:
  measured 0 %, calculated 84 %, random 10 % (results/extra_range_...).
- Two more crystals (2103303, 2300005) were run with PhAI before the quality check was applied and then dropped, because the
  check, fixed before this study, rejects their data as incomplete (results/dropped_...).
- P-1 crystals were ones already downloaded for this project, not a fresh random sample.
- The 1 A displacement, 1.2 A minimum distance and r > 0.8 are choices.
- One crystal (2016452) is the PhAI authors' own demonstration case.
- The PhAI paper itself was not available to us in full; what is said of its practice comes from the later paper.
