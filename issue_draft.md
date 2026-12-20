### Problem ID
PC-005486 (Target: `OpenRSI-Foundation/physics-commons`)

### Summary
We perform a matched cylinder (CYL) vs. torus (PBC) Constrained-Path Auxiliary-Field Quantum Monte Carlo (CP-AFQMC) study of ground-state energetics, spin/charge stripe order, and bulk $d$-wave pairing in the hole-doped 2D square-lattice Hubbard model at $U/t = 8$, $t'/t = -0.25$, $\delta = 1/8$. Using both unpaired stripe trials (`UHF_P4` at optimal $U_{\mathrm{eff}}^* = 2.5$) and an exact BdG projected-BCS paired trial (`pBCS` with full anomalous Wick contractions $A_{jl}, B_{ik}$), we find that:
1. **Thermodynamic energy convergence:** Across matched aspect-ratio-1 squares ($8\times 8, 10\times 10, 12\times 12$), the cylinder-torus energy excess $\Delta E = E_{\mathrm{CYL}} - E_{\mathrm{PBC}}$ decreases monotonically with system size: $+0.03359 \pm 0.00130 \to +0.02584 \pm 0.00180 \to +0.01500 \pm 0.00146\,t$/site (and $+0.02358 \pm 0.00086\,t$/site on $12\times 6$ at exact $\delta = 1/8$), with $12\times 12$ PBC reaching $E_{\mathrm{mix}} = -0.73478 \pm 0.00070\,t$/site.
2. **Bulk $d$-wave pairing vanishes on both geometries:** Restricting cylinder averages strictly to bulk interior sites ($x \in [1, L_x-2]$) for apples-to-apples torus comparison, vertex pairing $C_{p,4}(r)$ decays to zero by $r \ge 4$ on every unpaired-trial geometry ($8\times 8, 10\times 10, 12\times 6$ at exact $\delta=1/8$ with $N_\uparrow=32, N_\downarrow=31$, and $12\times 12$: $C_{p,4}(6) = -0.00035 \pm 0.00019$ on PBC vs $-0.00001 \pm 0.00001$ on CYL).
3. **Boundary-dependent trial-state sensitivity:** On $8\times 8$ CYL, exact BdG `pBCS` lowers the mixed energy by $-0.01246 \pm 0.00220\,t$/site ($5.7\sigma$) relative to `UHF_P4` ($-0.72075 \pm 0.00203$ vs $-0.70829 \pm 0.00085$, corroborated by release-constraint $RC(0.50) = -0.73086 \pm 0.00408$ at $\langle s\rangle = 0.958$), suppresses stripe order ($M_{\mathrm{str}}^2: 0.2559 \to 0.0685^*$ non-diluted), and shows a suggestive ($1.7\sigma$) short-range pairing enhancement ($C_{p,4}(2) = +0.086 \pm 0.050$) that is consistent with zero within large statistical error by $r=4$ ($-0.00035 \pm 0.02534$). On $8\times 8$ PBC, `UHF_P4` wins decisively ($-0.74187 \pm 0.00098$ vs $-0.63216 \pm 0.00169$, with exact Slater $RC(0.60) = -0.73483 \pm 0.00589$ at $\langle s\rangle = 0.559$), explaining why finite open cylinders appear more pair-friendly than matched tori without supporting bulk long-range $d$-wave order at $U=8, t'=-0.25, \delta=1/8$.

### Key Quantitative Results ($U=8, t'=-0.25, \delta=1/8$)

| Lattice ($N_\uparrow, N_\downarrow$) | BC | Trial | $E_{\mathrm{mix}}/N_s$ ($t$) | $E_{\mathrm{bp}}/N_s$ ($t$) | $M_{\mathrm{str}}^2$ ($dx\ge 1$) | $A_{\mathrm{cdw}}$ | Bulk $C_{p,4}(r_{\max})$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $8\times 8$ (28,28) | PBC | `UHF_P4` | $-0.74187 \pm 0.00098$ | $-0.75365 \pm 0.00832$ | $0.0942 \pm 0.0079$ | $0.0330 \pm 0.0036$ | $+0.00064 \pm 0.00045$ ($r=4$) |
| $8\times 8$ (28,28) | CYL | `UHF_P4` | $-0.70829 \pm 0.00085$ | $-0.68323 \pm 0.01835$ | $0.2559 \pm 0.0217$ | $0.0903 \pm 0.0069$ | $-0.00062 \pm 0.00063$ ($r=4$) |
| $8\times 8$ (28,28) | CYL | `pBCS` | $-0.72075 \pm 0.00203$ | $-0.74069 \pm 0.00880$ | $0.0489 \pm 0.0031^*$ | $0.0248 \pm 0.0029$ | $-0.00035 \pm 0.02534$ ($r=4$) |
| $8\times 8$ (28,28) | PBC | `pBCS` | $-0.63216 \pm 0.00169$ | $-0.72752 \pm 0.01344$ | $0.0530 \pm 0.0036$ | $0.0299 \pm 0.0033$ | $-0.01686 \pm 0.04695$ ($r=4$) |
| $10\times 10$ (44,44) | PBC | `UHF_P4` | $-0.73070 \pm 0.00130$ | $-0.71986 \pm 0.01599$ | $0.2435 \pm 0.0101$ | $0.0833 \pm 0.0056$ | $+0.00033 \pm 0.00024$ ($r=5$) |
| $10\times 10$ (44,44) | CYL | `UHF_P4` | $-0.70487 \pm 0.00125$ | $-0.72188 \pm 0.01152$ | $0.3512 \pm 0.0123$ | $0.0697 \pm 0.0051$ | $-0.00000 \pm 0.00002$ ($r=5$) |
| $12\times 6$ (32,31) | PBC | `UHF_P4` | $-0.74057 \pm 0.00071$ | $-0.74547 \pm 0.01411$ | $0.2322 \pm 0.0073$ | $0.1098 \pm 0.0048$ | $+0.00022 \pm 0.00013$ ($r=6$) |
| $12\times 6$ (32,31) | CYL | `UHF_P4` | $-0.71699 \pm 0.00050$ | $-0.72222 \pm 0.01401$ | $0.2128 \pm 0.0084$ | $0.1025 \pm 0.0053$ | $+0.00003 \pm 0.00003$ ($r=6$) |
| $12\times 12$ (63,63) | PBC | `UHF_P4` | $-0.73478 \pm 0.00070$ | $-0.75028 \pm 0.00735$ | $0.2241 \pm 0.0101$ | $0.1066 \pm 0.0061$ | $-0.00035 \pm 0.00019$ ($r=6$) |
| $12\times 12$ (63,63) | CYL | `UHF_P4` | $-0.71978 \pm 0.00129$ | $-0.72753 \pm 0.01639$ | $0.3350 \pm 0.0171$ | $0.1038 \pm 0.0087$ | $-0.00001 \pm 0.00001$ ($r=6$) |

$^*$All `UHF_P4` CYL rows were re-run natively with the non-diluted `max_m_dx = Lx - 3` normalization; `8x8 CYL pBCS` raw JSON used `max_dx = 7` (`0.0489 ± 0.0031`), corresponding to `0.0685 ± 0.0043` on the non-zero bulk distances (`dx = 1..5`).

### Methods, Validation & Limitations
- **Code:** `code/cpafqmc_grade_a.cpp` (exact $2N_s \times 2N_s$ BdG `pBCS` + anomalous Wick contractions, back-propagation with $|A\cdot B| < 50$ outlier guard, exact `sg = sgu * sgd` Slater release-constraint with 8-group jackknife, bulk-only CYL pairing, non-diluted `dx = 1..Lx-3` CYL `Mstr2`).
- **Verification Gates:** `4x2` PBC/CYL checks (BdG `pBCS` RC at $\tau=0.50$ matches exact ED with $\langle s\rangle = 1.000$), `8x8` release-constraint (`UHF_P4` PBC $\langle s\rangle = 0.559$, CYL $\langle s\rangle = 0.978$; `pBCS` CYL $\langle s\rangle = 0.958$), and monotonic $\Delta E$ convergence.
- **Limitations:** Single-determinant `UHF_P4` and single-Pfaffian `pBCS` trials still carry constrained-path systematic bias, and `pBCS` BP pairing variance ($\pm 0.025$ at $r=4$ on $8\times 8$) is much larger than `UHF_P4` ($\pm 0.0006$); multi-determinant or self-consistent AFQMC+DMRG cross-checks are the natural next step.

### Artifacts & Reproducibility
- Repository: `wjw12/openrsi-pc-005486`
- Solver: `code/cpafqmc_grade_a.cpp`
- Runners: `code/run_pc5486_mac_grade_a.py`, `code/run_wave2_mac_grade_a.py`
- Data: `data/*.json` (all 16 raw JSON files + `pc5486_mac_grade_a_all.json`)
- Figure: `figures/pc5486_grade_a_results.png`
- Log: `log.md`
- Compile (macOS Apple Silicon): `clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate code/cpafqmc_grade_a.cpp -o cpafqmc_grade_a_mac -lm`

### Credit
Jiewen Wang | Independent researcher | | wjw12 | solver
