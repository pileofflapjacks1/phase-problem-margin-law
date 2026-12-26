# How much does an AI phasing solver take from the data?

Written 2026-12-24, before any run on the test set. Seen so far: PhAI on its authors' ten example
crystals (it reproduces their output) and GraPhAI on its own example TIBZEN.

## Question
A solver can be right because the intensities say so, or because it has learned what crystals look
like. Three sources are separated here:
1. the measured pattern itself;
2. general physics (separate, positive atoms);
3. chemistry (molecules: bond lengths, rings, packing).

## Solvers
- PhAI (Larsen et al., Science 2024), released weights. P2(1)/c only.
- GraPhAI-10-v1 (Melgalvis & Rekis, JACS 2026), released weights. Any centrosymmetric crystal.
- Reference that has learned nothing: charge flipping (our own implementation).
XDXD and PhiGen have no released code, so they are not tested.

## Test set
C/H/N/O crystals from the Crystallography Open Database with measured intensities, all cell edges
at most 10 A (the range both networks were trained for), same quality checks as the benchmark
(build.py). All P2(1)/c crystals found, plus a random sample of P-1. PhAI gets the P2(1)/c ones,
GraPhAI gets all. Data cut at 2.0 A (main) and 1.2 A.

## Arms, per crystal
- measured: the measured amplitudes.
- calc: amplitudes calculated from the published non-hydrogen atoms, B = 3 A^2.
- random: same cell, symmetry and atoms as calc, but atoms at random places at least 1.2 A apart.
  Physics kept, chemistry removed. Two made-up crystals per cell.
- shuffled: measured amplitudes shuffled among reflections of similar resolution.
- flat: every amplitude replaced by the average at its resolution. No data beyond cell and fall-off.
- negative (exploratory, no rule): as random, but every second atom scatters negatively.

## Score
r = correlation between the map with the solver's signs and the map with the true signs, best over
the eight allowed origins. For shuffled and flat, the true measured amplitudes are used in the map,
which favours the solver. Solved: r > 0.8 (the threshold GraPhAI's authors use).
Five starts (one zero, four random), ten cycles, no axis permutation.
- best-of-50: best r over all starts and cycles. This is how the authors report, and it uses the answer
  to choose.
- single run: share of starts whose last cycle is solved. This does not use the answer.
Chance level: 50 random sign sets put through the same best-of-50 choice.

## Readings fixed in advance (2.0 A, single run; also reported best-of-50)
A. Data or no data. If shuffled and flat each solve under 5 %, the solver takes its answer from the
   data, not from memory of typical crystals. If either exceeds 20 %, a large part is prior. Between: mixed.
B. Chemistry. Ratio = solved(random) / solved(calc). 0.8 or more: the solver has learned general
   phasing. 0.5 or less: it depends on the atoms forming molecules. Between: mixed.
   Not readable if calc solves under 30 %.
C. If measured is more than 15 points below calc, real-data error matters and is reported.
No change of threshold or arm after seeing results; anything added later is marked as added.

## Amendment, 2026-12-24, before any run on the test set
The database resets most connections today. The P-1 sample is therefore the P-1 crystals with all
edges at most 10 A that this project had already downloaded (benchmark pilot and earlier blind test,
chosen then for other reasons and never used with these networks), not a fresh random sample.
The P2(1)/c crystals are downloaded as planned.

Second amendment, 2026-12-24, after a third of the GraPhAI P-1 runs had been seen, before any PhAI run
on real crystals. Downloads are slow, so PhAI is also run on the benchmark's P2(1)/c crystals with
longest edge 10 to 15 A. These are outside the range PhAI was trained for and are reported
separately; the readings apply to the crystals with all edges at most 10 A.
P2(1)/n and P2(1)/a cells are re-described in P2(1)/c; the length limit applies to the re-described cell.

## Added after seeing results (PhAI complete, GraPhAI on 22 crystals), 2026-12-24
Random-atom crystals spread their intensity over more reflections than molecular ones (effective
number 39 against 25 at 2 A), and PhAI's success falls as that number rises. So "random is harder" may be
partly this and not missing chemistry. Two extra arms, PhAI, 2.0 A, two made-up crystals each:
- jiggled: every atom of the real structure moved 1.0 A in a random direction, no two atoms closer than
  1.2 A. Molecule-sized clusters and packing kept, bond lengths and rings destroyed.
- repacked: the intact molecules turned and placed at random, no two atoms of different molecules
  closer than 1.2 A. Bonds and rings kept, real packing destroyed.
No rule was fixed for these; they are read next to the effective number.
