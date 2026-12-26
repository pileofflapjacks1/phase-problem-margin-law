# How much do AI phasing solvers take from the data?

- `RESULTS.md` the write-up. `PLAN.md` the plan and readings, written first, with dated amendments.
- `run.py` all planned arms; `phai.py` loads PhAI; `extra.py` the two arms added afterwards.
- `summarise.py` tables; `pair.py` ratios with bootstrap intervals; `ex.py`, `neff.py` the comparison at equal intensity spread.
- `review/` the independent agent's scripts and outputs.
- `qc.py`, `qc2.py` selection checks; `mono.txt` (29 P2(1)/c), `p1.txt` and `tri2.txt` (32 P-1) the crystals used.
- `data/` published structures and measured intensities from the Crystallography Open Database; `results/` raw output, one line per crystal, resolution and arm.

Network weights are not included: PhAI from https://github.com/AndersOMadsen/PhAI (notebook links),
code https://github.com/aslarsen/PhAI; GraPhAI from https://github.com/Project-Lonsdale/GraPhAI-v1 (release v1,
.pt files go in `inference/`). Point PHAI_CODE, PHAI_WEIGHTS and GRAPHAI at them.
Needs torch, einops, numba, torch-geometric, lightning, lmdb, gemmi and numpy; run from this folder.

The scripts in `review/` are the reviewing agent's own, with only paths changed. They expect the result files of
each solver joined into `phai.j`, `gra.j` and `extra.j`, and `run.py` and the crystal lists beside them.

    python3 run.py phai data out.jsonl $(cat mono.txt)
    python3 summarise.py results/phaiM_*.jsonl     # tables from the stored output
    python3 pair.py results/phaiM_*.jsonl          # ratios and intervals
    python3 ex.py                                  # the added arms
