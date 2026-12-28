# GFM-SLP: Peer-Review Principle Verification Repository

[![Status](https://img.shields.io/badge/Status-Under%20Peer%20Review-2B5B84.svg)](#code-availability-policy)
[![Scope](https://img.shields.io/badge/Release-Principle%20Verification%20Only-9E2F18.svg)](#code-availability-policy)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](#quick-start)
[![License](https://img.shields.io/badge/License-MIT-4F5D6B.svg)](LICENSE)

> **Manuscript Title (EN):** *Mechanism and Saddle-Point Local Projection Screening Method for Endpoint-Check Misses of Cycle Slips in Grid-Forming Energy Storage Under Line-to-Line Faults*
>
> **论文题名（中文）：**《构网型储能两相短路失步端点漏判机理与鞍点局部投影筛查方法》

---

## Code Availability Policy | 审稿期代码开放说明

This repository is prepared specifically for **peer review** and provides **lightweight, self-contained principle verification** of the core analytical derivations and geometric screening method (**SLP**, Saddle-Point Local Projection) presented in the manuscript:

- **Included in this peer-review release（本审稿版提供）**：
  1. Exact numerical solver for the post-fault current-limited steady-state power-angle curve $P_s(\theta)$, negative-slope saddle root $\theta_u$, local slope $K_s$, discrete vs. continuous SLP weights $(\kappa_s, \kappa_c)$, and SLP screening index $\Psi = \min(\xi_e, -\xi_i)$ — **Eqs. (15)–(19) & Sec. 5.2**.
  2. Exact verification of the discrete-time frequency/angle recurrence, closed-form angular-gain weighting kernel $W_\ell$, and tight conditional residual bound — **Eqs. (8)–(11) & Eq. (18)**.
  3. Exact implementation and feasibility/monotonicity proof of the dual-sequence current-reference limiting rules (**Table 1**: A, B, C, D, N), decoupled Policy J, and convex interpolation $s_\pm(\lambda)$ — **Eq. (12)**.
  4. High-resolution key result figures illustrating the main empirical paradox, staged transitions, 3-D saddle-barrier energy surface, $\Psi$-contour phase evolution, and 3-D state–parameter manifold piercing mechanism.

- **Withheld until formal publication（待录用后开放）**：
  - The complete three-phase electromagnetic transient (EMT) matrix-exponential simulator (`100 μs / 10 μs`), Simscape cross-validation models, and large-scale batch replay pipelines (`529,344` deduplicated trajectories and `1,920` cross-parameter out-of-sample trials) are withheld during peer review and will be released upon paper acceptance.

---

## Key Results Showcase | 核心结果图览

### 1. Endpoint-Check Miss Paradox & Staged Bidirectional Transitions（周跳与端点漏判反转格局及双向迁移实测）

Under per-rule sampled current-zero clearing on the 440-case main charging grid ($R_{\max}=0.80$), switching from proportional limiting (Rule A) to positive-sequence-priority limiting (Rule C) sharply reduces total cycle-slip groups from **314 to 136**, yet increases endpoint-check misses from **70 to 88** because opposing **miss-entry** (endpoint recovers first) and **miss-exit** (last slipping interior point recovers) channels compete.

| Main Grid Cycle Slips & Misses (Fig. 3) | Staged Trajectory Entry vs. Exit (Fig. 4) |
| :---: | :---: |
| <img src="assets/fig_cycle_slips_misses.png" width="430" alt="Cycle slips and endpoint misses"/> | <img src="assets/fig_staged_trajectories.png" width="430" alt="Staged limiting trajectories"/> |

---

### 2. 3-D Saddle-Barrier Energy Surface & Exact SLP Phase-Space Contours（三维鞍点势垒面与 SLP 等值线演变）

From Eqs. (4) and (15), the post-fault current-limited system forms an exact 3-D energy surface $V(\theta, \Delta f)$ with a recovery well at $(0,0)$ and a hyperbolic saddle pass at $(\theta_u, 0, V_u) = (-53.39^\circ, 0, V_u)$. The SLP screening index $\Psi = \min(\xi_e, -\xi_i)$ creates folded orthogonal contours around the L-shaped critical boundary $\Psi = 0$, with the conservative verification corridor $|\Psi| \le 1^\circ$ capturing both near-boundary transition states ($\mathrm{A}\!\to\!\mathrm{C}$ at $+0.46^\circ$ and $\mathrm{C}\!\to\!\mathrm{A}$ at $+0.92^\circ$).

<p align="center">
  <img src="assets/fig_slp_energy_surface.png" width="840" alt="3-D saddle-barrier energy surface"/>
</p>

<p align="center">
  <img src="assets/fig_slp_phase_contours.png" width="520" alt="SLP index contours and boundary corridor"/>
</p>

---

### 3. 3-D State–Parameter Manifold Piercing Mechanism（三维状态–参数空间穿刺与脱出分化机理）

In the 3-D state–resistance space $(R, \theta, \Delta f)$, the SLP critical condition extrudes along $R \in [0, R_{\max}]$ into an inclined saddle hyperplane $\mathcal{S}: (\theta - \theta_u) + \kappa_s \Delta f = 0$. Endpoint-check miss ($\Psi > 0$) is strictly equivalent to the 3-D parametric locus $\mathcal{C}(R)$ keeping both endpoints above $\mathcal{S}$ while its intermediate-resistance belly pierces below $\mathcal{S}$. Switching post-fault limiting from Rule A to Rule C lifts $\mathcal{C}(R)$ along $\Delta_{\mathrm{s}}\xi \ge 0$, inducing **miss entry** under deep initial lag (a) and **miss exit** under shallow initial lag (b).

<p align="center">
  <img src="assets/fig_slp_3d_piercing.png" width="840" alt="3-D state-parameter manifold piercing mechanism"/>
</p>

---

## Out-of-Sample Benchmark Summary | 跨参数新网格验证摘要

Across **1,920** independent out-of-sample charging trials (`SCR ∈ {5, 10}`, `M ∈ {3, 6} s`, `D_s ∈ {10, 20}`, `τ_f ∈ {2.5, 10, 15} ms`), **160** trials under strong-grid low-damping large-lag conditions (`SCR=10, D_s=10, τ_f=15 ms`) exhibit sustained oscillations over the observation window and are routed directly to extended-horizon verification. On the remaining **1,760** resolved trials (**880** complete `A→C` recovery pairs), 100 ms SLP performance is summarized below:

### Single-Group Miss Detection (1,760 Resolved Trials, 362 True Misses)

| Frequency-Deviation Weight | Detected | Missed | False Alarms | Other Correct |
| :--- | :---: | :---: | :---: | :---: |
| `0` (angle only) | 3 | 359 | 192 | 1,206 |
| `36 °/Hz` (fixed) | 198 | 164 | 144 | 1,254 |
| `45 °/Hz` (fixed) | 236 | 126 | 119 | 1,279 |
| Continuous linearization $\kappa_c$ | **355** | **7** | **9** | **1,389** |
| **Discrete SLP $\kappa_s$, Eq. (17)** | **355** | **7** | **9** | **1,389** |

### Paired Transition-Direction Prediction via SLP Index $\Psi$ (880 Complete Pairs)

| Actual Outcome | Predicted Entry | Predicted Exit | Predicted Unchanged | Total |
| :--- | :---: | :---: | :---: | :---: |
| **Entry（转入）** | **46** | 0 | 5 | 51 |
| **Exit（退出）** | 0 | **41** | 2 | 43 |
| **Unchanged（不变）** | 6 | 3 | **777** | 786 |

---

## Quick Start | 快速运行原理验证

### Requirements
- Python 3.10+
- `numpy`, `scipy`

```bash
pip install -r requirements.txt
python run_all_verifications.py
```

Or run each verification module individually:

```bash
python src/verify_slp_theory.py          # Eqs. (15)-(19) & out-of-sample kappa_s vs kappa_c check
python src/verify_discrete_recurrence.py # Eqs. (8)-(11) exact kernel & Eq. (18) tight residual bound
python src/verify_limiter_allocation.py  # Table 1 rules A-N, Policy J & Eq. (12) convex feasibility
```

### Verified Console Output Excerpt

```text
[1] Benchmark Case (Fig. 4 / Fig. 6: P=-0.90, Q=0.05, SCR=4, X/R=15, M=4s, Ds=15)
  Current-limiting onset theta_lim : -8.873 deg  (paper: -8.873 deg)
  Negative-slope root    theta_u   : -53.386 deg  (paper: -53.386 deg)
  Local slope magnitude  Ks        : 0.006984 deg^-1 (paper: 0.006984 deg^-1)
  Discrete SLP weight    kappa_s   : 46.229 deg/Hz (paper: 46.229 deg/Hz)
  Continuous weight      kappa_c   : 46.235 deg/Hz (|diff| = 0.00614 deg/Hz)

[2] Exact 100 ms Metallic-Endpoint SLP Projection (Fig. 6b / Fig. 7)
  A->A (-36.995 deg, -0.4385 Hz)  => xi_e = -3.88 deg  (paper: -3.88 deg, slip side)
  A->C (-35.281 deg, -0.3817 Hz)  => xi_e = +0.46 deg  (paper: +0.46 deg, recovery side)

[4] Out-of-Sample Parameter Grid Weight Check (Sec. 5.2, 16 (P,SCR,M,Ds) combinations)
  kappa_s range          : [33.22, 66.19] deg/Hz (paper: [33.22, 66.19] deg/Hz)
  max |kappa_s - kappa_c|: 0.00745 deg/Hz (paper: ~0.00745 deg/Hz)
```

---

## Repository Structure | 仓库结构

```text
GFM-SLP-Review-Repo/
├── README.md                           # Peer-review overview, result showcase & usage guide
├── LICENSE                             # MIT license for proof-of-concept scripts
├── requirements.txt                    # Minimal dependencies (numpy, scipy)
├── run_all_verifications.py            # One-command runner for all analytical checks
├── assets/                             # Curated key simulation & analytical result figures
│   ├── fig_cycle_slips_misses.png      # Main-grid cycle slips & endpoint misses (Fig. 3)
│   ├── fig_staged_trajectories.png     # Staged bidirectional transition trajectories (Fig. 4)
│   ├── fig_slp_energy_surface.png      # Exact Ps(theta) & 3-D saddle energy surface (Fig. 6)
│   ├── fig_slp_phase_contours.png      # Exact Psi contours & |Psi|<=1 deg corridor (Fig. 7)
│   └── fig_slp_3d_piercing.png         # 3-D state-parameter manifold piercing (Fig. 8)
└── src/                                # Standalone principle-verification scripts only
    ├── verify_slp_theory.py            # Eqs. (15)-(19) & Sec. 5.2 weight verification
    ├── verify_discrete_recurrence.py   # Eqs. (8)-(11) kernel & Eq. (18) residual bound
    └── verify_limiter_allocation.py    # Table 1 rules A/B/C/D/N, Policy J & Eq. (12)
```

---

## Peer-Review Anonymity Notice | 匿名审稿声明

Author identities and institutional affiliations have been omitted from this repository during peer review. Full simulation source code and BibTeX citation details will be updated upon formal publication.
