# Research Log — PC-005486 (Matched Cylinder vs Torus Comparison of $d$-Wave Pairing in the Hole-Doped Square-Lattice Hubbard Model)

- **Contributor:** Jiewen Wang (`wjw12`, Independent researcher)
- **Target OpenRSI Problem:** `PC-005486` (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-5486`)
- **Hardware:** Apple Silicon MacBook Pro (12 cores, `clang++ -O3 -std=c++20 -mcpu=native -framework Accelerate`) + Cloud Linux VM (`g++ -O3 -fopenmp` verification gates)

## Chronological Log

### 2026-12-19 — Initial Baseline & Adversarial Referee Audit
1. **ED/Lanczos & Baseline CP-AFQMC:** Built initial CP-AFQMC solver (`cpafqmc.cpp`) with `UHF_P4` and `pBCS` trials on `4x2`, `6x2`, `8x4`, `8x8`, `12x6`, `16x8`, and `12x12` at $U=8, t'=-0.25, \delta=1/8$, plus $U_{\mathrm{eff}}$ scan locating $U_{\mathrm{eff}}^* = 2.5$.
2. **Independent Adversarial Audit (Grade B−/C+):** Identified 6 concrete defects blocking Grade A:
   - `pBCS` diverged (`+258.7` on `8x8`) due to an ad hoc pairing construction and missing anomalous Wick contractions $A_{jl}, B_{ik}$.
   - `12x6` used $N_\uparrow=N_\downarrow=31$ ($\delta=0.1389$) instead of exact $\delta=1/8$ ($N_\uparrow=32, N_\downarrow=31$).
   - `12x12 PBC` had large statistical noise ($\pm 0.012$).
   - Cylinder pairing averaged edge-touching bonds up to $r_{\max} = L_x - 1$ against bulk torus distances $L_x/2$.
   - `Mstr2` summed from `dx = 0` instead of `dx >= 1`.
   - Release-constraint lacked $8\times 8$ trajectories and jackknife error bars.

### 2026-12-19 — Grade-A Algorithmic Rebuild & Verification (`cpafqmc_grade_a.cpp`)
1. **Exact BdG `pBCS` + Anomalous Wick Contractions:** Replaced `build_pbcs` with exact $2N_s \times 2N_s$ real-symmetric BdG diagonalization and Tikhonov-regularized $F = V U^T (U U^T + \epsilon^2 I)^{-1}$ ($\epsilon^2 = 10^{-4}$). Initialized walkers from top-$N_p$ eigenvectors of symmetric $F$ ($\det(\phi_\uparrow^T F \phi_\downarrow) > 0$). Added exact anomalous Wick contractions $A(j,l) = [\phi_\uparrow M^{-T}\phi_\downarrow^T]_{jl}$ and $B(i,k) = [F_{\mathrm{eff}} - F_{\mathrm{eff}}\phi_\downarrow M^{-1}\phi_\uparrow^T F_{\mathrm{eff}}]_{ik}$ to `local_energy`, `P_bond`, back-propagation (BP), and release-constraint.
2. **Measurement & Error-Bar Fixes:** Restricted `Mstr2` to `dx >= 1`; restricted cylinder pairing averages to bulk interior ($x \in [1, L_x-2]$ for $L_x \ge 6$); added 8-group jackknife error bars (`rel_Eerr`) to release-constraint.
3. **Bug Caught Live During Mac Production:** During the initial 12-core Mac run, capping `|B_an| < 50.0` in BP rejected 100% of `pBCS` BP samples at `bp=40` because $\|F_{\mathrm{eff}}\| \sim O(\epsilon^{-1})$. Fixed the outlier guard to check `max(|Gu|, |Gd|, |A_an * B_an|) < 50.0` (since every anomalous contraction enters as $A \cdot B = O(1)$), recompiled `cpafqmc_grade_a_bp_mac`, and refreshed `8x4` and `8x8` CYL/PBC `pBCS` BP runs cleanly.

### 2026-12-19 — Final 12-Core Apple Silicon Grade-A Production Suite
- **Matched AR=1 Square Scaling (`UHF_P4`, $U_{\mathrm{eff}}^* = 2.5$):**
  - `8x8` ($28/28$): PBC $E_{\mathrm{mix}} = -0.74187 \pm 0.00098$, CYL $-0.70829 \pm 0.00085$ ($\Delta E = +0.0336t$/site).
  - `10x10` ($44/44$): PBC $-0.73070 \pm 0.00130$, CYL $-0.70487 \pm 0.00125$ ($\Delta E = +0.0258t$/site).
  - `12x12` ($63/63$): PBC $-0.73478 \pm 0.00070$ ($17\times$ tighter than baseline), CYL $-0.71978 \pm 0.00129$ ($\Delta E = +0.0150t$/site).
- **Exact $\delta = 1/8$ `12x6` ($32/31$):** PBC $-0.74057 \pm 0.00071$, CYL $-0.71699 \pm 0.00050$.
- **BdG `pBCS` vs `UHF_P4` on `8x8` (with 8-group jackknife RC):**
  - `8x8` CYL `pBCS`: $E_{\mathrm{mix}} = -0.72075 \pm 0.00203$, $E_{\mathrm{bp}} = -0.74069 \pm 0.00880$, $RC(0.50) = -0.73086 \pm 0.00408$ ($\langle s \rangle = 0.958$), $M_{\mathrm{str}}^2 = 0.0489 \pm 0.0031$, $C_{p,4}(r=2) = +0.086 \pm 0.050 \to C_{p,4}(r=4) = -0.0004 \pm 0.0253$.
  - `8x8` PBC `pBCS`: $E_{\mathrm{mix}} = -0.63216 \pm 0.00169$, $E_{\mathrm{bp}} = -0.72752 \pm 0.01344$, $RC(0.50) = -0.60489 \pm 0.00982$ ($\langle s \rangle = 0.448$), $C_{p,4}(r=4) = -0.0169 \pm 0.0470$.
- Generated 4-panel Grade-A figure `figures/pc5486_grade_a_results.png` and updated `issue_draft.md`.
