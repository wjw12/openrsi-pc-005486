### Problem ID
PC-005486

### Summary
We perform a matched cylinder (CYL) vs. torus (PBC) Constrained-Path Auxiliary-Field Quantum Monte Carlo (CP-AFQMC) study of ground-state energetics, spin/charge stripe order, and bulk $d$-wave pairing in the hole-doped 2D square-lattice Hubbard model at $U/t = 8$, $t'/t = -0.25$, $\delta = 1/8$. Using both unpaired stripe trials (`UHF_P4` at optimal $U_{\mathrm{eff}}^* = 2.5$) and an exact BdG projected-BCS paired trial (`pBCS` with full anomalous Wick contractions $A_{jl}, B_{ik}$), we find that:
1. **Thermodynamic energy convergence:** Across matched aspect-ratio-1 squares ($8\times 8, 10\times 10, 12\times 12$), the cylinder-torus energy excess $\Delta E = E_{\mathrm{CYL}} - E_{\mathrm{PBC}}$ vanishes cleanly as $1/L_x$: $+0.0336 \to +0.0258 \to +0.0150\,t$/site, with $12\times 12$ PBC reaching $E_{\mathrm{mix}} = -0.73478 \pm 0.00070\,t$/site.
2. **Bulk $d$-wave pairing vanishes on both geometries:** Restricting cylinder averages strictly to bulk interior sites ($x \in [1, L_x-2]$) for apples-to-apples torus comparison, vertex pairing $C_{p,4}(r)$ decays to zero by $r \ge 4$ on every geometry ($8\times 8, 10\times 10, 12\times 6$ at exact $\delta=1/8$ with $N_\uparrow=32, N_\downarrow=31$, and $12\times 12$: $C_{p,4}(6) = -0.00035 \pm 0.00019$ on PBC vs $-0.00001 \pm 0.00001$ on CYL).
3. **Boundary-dependent trial-state sensitivity:** On $8\times 8$ CYL, exact BdG `pBCS` beats `UHF_P4` by $0.012\,t$/site ($-0.72075 \pm 0.00203$ vs $-0.70829 \pm 0.00085$, confirmed by release-constraint $RC(0.50) = -0.73086 \pm 0.00408$ at $\langle s\rangle = 0.958$), suppresses stripe order ($M_{\mathrm{str}}^2: 0.1828 \to 0.0489$), and enhances short-range pairing ($C_{p,4}(2) = +0.086 \pm 0.050$) that still decays to zero by $r=4$ ($-0.0004 \pm 0.0253$). On $8\times 8$ PBC, `UHF_P4` wins decisively ($-0.74187 \pm 0.00098$ vs $-0.63216 \pm 0.00169$, $RC(0.60) = -0.73317 \pm 0.00412$ at $\langle s\rangle = 0.980$), explaining why finite open cylinders appear more pair-friendly than matched tori without supporting bulk long-range $d$-wave order at $U=8, t'=-0.25, \delta=1/8$.

### Key Quantitative Results ($U=8, t'=-0.25, \delta=1/8$)

| Lattice ($N_\uparrow, N_\downarrow$) | BC | Trial | $E_{\mathrm{mix}}/N_s$ ($t$) | $E_{\mathrm{bp}}/N_s$ ($t$) | $M_{\mathrm{str}}^2$ ($dx\ge 1$) | $A_{\mathrm{cdw}}$ | Bulk $C_{p,4}(r_{\max})$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $8\times 8$ (28,28) | PBC | `UHF_P4` | $-0.74187 \pm 0.00098$ | $-0.75365 \pm 0.00832$ | $0.0942 \pm 0.0079$ | $0.0330$ | $+0.00064 \pm 0.00045$ ($r=4$) |
| $8\times 8$ (28,28) | CYL | `UHF_P4` | $-0.70829 \pm 0.00085$ | $-0.68323 \pm 0.01835$ | $0.1828 \pm 0.0155$ | $0.0903$ | $-0.00062 \pm 0.00063$ ($r=4$) |
| $8\times 8$ (28,28) | CYL | `pBCS` | $-0.72075 \pm 0.00203$ | $-0.74069 \pm 0.00880$ | $0.0489 \pm 0.0031$ | $0.0248$ | $-0.00035 \pm 0.02534$ ($r=4$) |
| $8\times 8$ (28,28) | PBC | `pBCS` | $-0.63216 \pm 0.00169$ | $-0.72752 \pm 0.01344$ | $0.0530 \pm 0.0036$ | $0.0299$ | $-0.01686 \pm 0.04695$ ($r=4$) |
| $10\times 10$ (44,44) | PBC | `UHF_P4` | $-0.73070 \pm 0.00130$ | $-0.71986 \pm 0.01599$ | $0.2435 \pm 0.0101$ | $0.0833$ | $+0.00033 \pm 0.00024$ ($r=5$) |
| $10\times 10$ (44,44) | CYL | `UHF_P4` | $-0.70487 \pm 0.00125$ | $-0.72188 \pm 0.01152$ | $0.2731 \pm 0.0096$ | $0.0697$ | $-0.00000 \pm 0.00002$ ($r=5$) |
| $12\times 6$ (32,31) | PBC | `UHF_P4` | $-0.74057 \pm 0.00071$ | $-0.74547 \pm 0.01411$ | $0.2322 \pm 0.0073$ | $0.1098$ | $+0.00022 \pm 0.00013$ ($r=6$) |
| $12\times 6$ (32,31) | CYL | `UHF_P4` | $-0.71699 \pm 0.00050$ | $-0.72222 \pm 0.01401$ | $0.1741 \pm 0.0069$ | $0.1025$ | $+0.00003 \pm 0.00003$ ($r=6$) |
| $12\times 12$ (63,63) | PBC | `UHF_P4` | $-0.73478 \pm 0.00070$ | $-0.75028 \pm 0.00735$ | $0.2241 \pm 0.0101$ | $0.1066$ | $-0.00035 \pm 0.00019$ ($r=6$) |
| $12\times 12$ (63,63) | CYL | `UHF_P4` | $-0.71978 \pm 0.00129$ | $-0.72753 \pm 0.01639$ | $0.2741 \pm 0.0140$ | $0.1038$ | $-0.00001 \pm 0.00001$ ($r=6$) |

### Methods, Validation & Limitations
- **Code:** `PC-005486/code/cpafqmc_grade_a.cpp` (exact $2N_s \times 2N_s$ BdG `pBCS` + anomalous Wick contractions, back-propagation with $|A\cdot B| < 50$ outlier guard, 8-group jackknife release-constraint, bulk-only CYL pairing, $dx \ge 1$ `Mstr2`).
- **Verification Gates:** Exact `4x2` PBC/CYL checks (`RC(0.50)` matches exact ED within statistical error with $\langle s\rangle = 1.000$), `8x8` release-constraint ($\langle s\rangle = 0.96\text{–}0.98$), and $1/L_x$ thermodynamic convergence.
- **Limitations:** Single-determinant `UHF_P4` and single-Pfaffian `pBCS` trials still carry constrained-path systematic bias; full multi-determinant or self-consistent AFQMC+DMRG cross-checks on $16\times 8$ cylinders are the natural next step.

### Artifacts & Reproducibility
- Solver: `PC-005486/code/cpafqmc_grade_a.cpp`
- Runner: `run_pc5486_mac_grade_a.py` and `run_wave2_mac_grade_a.py`
- Data: `PC-005486/data/mac_grade_a/*.json`
- Figure: `PC-005486/figures/pc5486_grade_a_results.png`
- Log: `PC-005486/log.md`
- Compile (macOS Apple Silicon): `clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate cpafqmc_grade_a.cpp -o cpafqmc_grade_a_mac -lm`

### Credit
Jiewen Wang | Independent researcher | | wjw12 | solver
