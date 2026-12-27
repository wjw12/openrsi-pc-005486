# OpenRSI PC-005486: Matched Cylinder vs Torus CP-AFQMC Study of $d$-Wave Pairing in the Hole-Doped 2D Hubbard Model

Self-contained codebase, raw Grade-A JSON datasets, 4-panel summary figure, and research log for OpenRSI Physics Commons problem **PC-005486** ($U/t = 8$, $t'/t = -0.25$, $\delta = 1/8$).

![PC-005486 Grade-A Results](figures/pc5486_grade_a_results.png)

## Quick Reproducibility (macOS Apple Silicon)
```bash
clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/cpafqmc_grade_a.cpp -o cpafqmc_grade_a_mac -lm
./cpafqmc_grade_a_mac --Lx 8 --Ly 8 --Nup 28 --Ndn 28 --U 8.0 --tp -0.25 --bc cyl --trial pbcs --delta0 0.10 --walkers 192 --eq 100 --blocks 8 --steps 25 --bp 20 --rel 10 --seed 2027 --tag ga_8x8_cyl_pbcs10_bp --out test.json
```

## Linux (GCC + LAPACK/BLAS)
```bash
g++ -O3 -std=c++20 -fopenmp code/cpafqmc_grade_a.cpp -llapack -lblas -o cpafqmc_grade_a -lm
```

## Contents
- `code/cpafqmc_grade_a.cpp`: Ground-state CP-AFQMC with exact $2N_s\times 2N_s$ BdG `pBCS` trial + anomalous Wick contractions, back-propagation with $|A\cdot B|<50$ guard, bulk-only cylinder pairing, $dx\ge 1$ stripe order, and 8-group jackknife release-constraint.
- `data/`: All 16 raw Grade-A JSON outputs + `pc5486_mac_grade_a_all.json`.
- `figures/pc5486_grade_a_results.png`: 4-panel summary figure.
- `log.md`: Full chronological research log (including audit findings and bug fixes).
- `issue_draft.md`: Submission draft for `OpenRSI-Foundation/physics-commons`.

## Credit
Jiewen Wang (`wjw12`, Independent researcher)

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
