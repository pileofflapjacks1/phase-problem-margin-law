# Do the data pick the structure at low resolution?

> **Work in progress: this needs further review.** No crystallographer has checked it, and it has not been peer reviewed. The results are preliminary and may change. Corrections and criticism are welcome.

A cross-validation test, a margin curve from simulations and a benchmark, for solving crystal structures from diffraction intensities alone. (First titled "How much data does a crystal structure need?"; the repository was then named phase-problem-margin-law. See WRITEUP.md for what changed and why.)

The computations, literature checks and drafting were done by Claude, an AI model, at the author's direction. All review so far was by AI agents, in three rounds. No crystallographer has checked it.

X-ray diffraction records intensities and loses phases. This repository asks how many measured reflections
per unknown atomic coordinate (written rho) are needed before the data single out the right structure. It
measures the best fit that a *wrong* structure can achieve, which is the safety margin protecting the right
answer, and tests the resulting rule on real data.

The full write-up, including what failed, is in [WRITEUP.md](WRITEUP.md).

> **Reviewed and corrected, 22 December 2026.** Three AI reviewer agents checked the numbers, the
> science and the code. A scaling error in the two benchmark tests was fixed and the tests re-run, some
> claims were withdrawn, and missing prior work was added. `WRITEUP.md` has the details in its section
> "Review and corrections"; `benchmark/README.md` has the corrected tables.

> **Second study, 24 December 2026: [phasing from several crystal forms](multi_form/REPORT.md).** With the molecule's outline and placement
> given, measured lysozyme data from three to six crystal forms gave phases from random starts, up to a choice of sign. Finding the placement
> from the data failed, so this does not solve an unknown structure. One protein, reviewed only by AI.

## Findings in brief

- For structures wrong in most of their atoms, the best achievable misfit depends on rho and hardly on
  structure size (8 to 20 atoms). Between rho = 1.5 and 4 it follows roughly `0.54 * exp(-3.57 / rho)`.
- The typical wrong local minimum has misfit about `0.36 * (1 - 1/rho)`, independent of size.
- With about 10% model error the threshold is near rho = 2, about 1.7 A for small organic crystals.
- Blind test on 55 new structures (predictions written first): below rho = 1.6 the solver succeeded in 2% of
  cases, as predicted. Above rho = 3 it succeeded in 47%, short of the predicted majority. One prediction
  was not confirmed. See `blind_test/PREDICTIONS.txt` and `results/blind_test_summary.txt`.

This is an empirical law with a partial explanation. It is not a theorem and not a solution to the phase problem.

## Layout

| Folder | Contents |
| --- | --- |
| `simulation/` | Margin measurements on random point-atom structures, and the mechanism checks |
| `real_data/` | Ambiguity check on the first five real structures |
| `blind_test/` | Pre-registered predictions, test scripts and analysis for 55 new structures |
| `solver/` | Karle-Hauptman rank-projection solver and CIF/HKL readers used by the tests |
| `data/` | Structures and measured intensities from the Crystallography Open Database |
| `results/` | Raw outputs behind every table in the write-up |
| `multi_form/` | Second study: phasing lysozyme from several crystal forms, with report, plans, code, data and outputs. See `multi_form/README.md` |
| `ai_solvers/` | Third study: how much two released neural phasing networks (PhAI, GraPhAI) take from the data and how much from what they learned. See `ai_solvers/RESULTS.md` |
| `benchmark/` | Pilot benchmark for low-resolution phasing: 468 structures with measured data, an information budget per case, a scorer, a no-data control and a baseline. See `benchmark/README.md` |

## Running

Python 3 with NumPy; `multi_form/` also needs SciPy and gemmi; `ai_solvers/` needs PyTorch and the networks' own files (see its README); the `benchmark/` folder also needs gemmi, and its built-shape test needs RDKit (see `requirements.txt`).

```
python3 simulation/margin.py 6 300                 # first margin curve: N atoms, random starts
python3 simulation/margin_hopping.py 12 1000 3 0   # basin hopping: N, hops, chains, min-spacing flag
python3 simulation/margin_seeded.py 12 0           # search seeded at the true structure: N, seed
python3 simulation/ambiguity_profile.py 12 0       # margin by distance from the truth: N, seed
python3 simulation/minima_stats.py 12              # statistics of wrong local minima
python3 simulation/tail.py 8 3.0 12000 0           # best wrong fit vs search effort: N, rho, starts, seed
python3 simulation/theory.py                       # counting argument

python3 real_data/uniqueness_check.py 2216310 2.0 4     # COD id, resolution in A, annealing starts
python3 blind_test/blind_test.py 2201391 pred           # rho and prediction per resolution
python3 blind_test/blind_test.py 2201391                # run the solver
python3 blind_test/annealing_check.py 2201391 2.0 2     # ambiguity check
python3 blind_test/analyze.py results/blind_test_raw     # rebuild the blind-test tables from the raw outputs
```

Set `OMP_NUM_THREADS=1` when running several jobs in parallel.

## Data and prior work

Structure and intensity files in `data/` come from the Crystallography Open Database
(https://www.crystallography.net), which releases its data to the public domain. File names are COD identifiers.

The solver is an implementation of the matrix method of van der Plas, de Graaff and Schenk (Acta Cryst. A54,
1998). The question studied here follows Shkel, Lee and Tsodikov (2011), Al-Asadi, Leggas and Tsodikov (2014),
Leggas and Tsodikov (2015) and Fischer, Kirfel and Zimmermann (2005). Full references are in the write-up.

The nine lysozyme entries in `multi_form/data/` come from the Protein Data Bank, whose data are released under CC0.

## How this was made

The computations, literature checks and drafting were carried out with Claude, an AI model made by Anthropic,
at the author's direction.

## Licence

MIT; see `LICENSE`.
