# -*- coding: utf-8 -*-
"""
Principle Verification Script 3: Dual-Sequence Current-Reference Limiting & Decoupled Allocation
================================================================================================
Verifies Table 1 and Eq. (12) of the manuscript:
  1. Per-phase peak constraint max_{k in {0,1,2}} |s_+ J_+ + a^k s_- J_-| <= L (Rules A, C, N)
  2. Conservative magnitude-sum constraint s_+ |J_+| + s_- |J_-| <= L (Rules B, D)
  3. Monotonicity proof: max_k Re(a^{-k} J_+ conj(J_-)) >= 0 ensures max phase magnitude is
     monotonically non-decreasing in (s_+, s_-), proving strict feasibility of Policy J
     and convex interpolation s_pm(lambda) (Eq. 12)
  4. Illustrates why Rule C reallocates freed negative-sequence headroom to positive-sequence current
     whereas Policy J suppresses negative sequence without boosting positive sequence
"""

import numpy as np
from scipy.optimize import brentq

A_OP = np.exp(1j * 2.0 * np.pi / 3.0)
L_LIMIT = 1.20


def max_phase_mag(Jp, Jn, sp, sn):
    """Exact per-phase peak magnitude max_{k=0,1,2} |sp*Jp + a^k * sn*Jn|."""
    return max(abs(sp * Jp + (A_OP ** k) * sn * Jn) for k in (0, 1, 2))


def allocate_rules(Jp, Jn, L=L_LIMIT):
    """Compute exact (s_+, s_-) under Rules A, B, C, D, N and Policy J (Table 1 & Eq. 12)."""
    mp, mn = abs(Jp), abs(Jn)

    # Rule A: per-phase proportional (s_+ = s_- = s_A)
    peak1 = max_phase_mag(Jp, Jn, 1.0, 1.0)
    sA = min(1.0, L / peak1) if peak1 > 0 else 1.0

    # Rule B: magnitude-sum proportional
    sB = min(1.0, L / (mp + mn)) if (mp + mn) > 0 else 1.0

    # Rule C: per-phase positive-sequence priority
    sp_C = min(1.0, L / mp) if mp > 0 else 1.0
    if mn == 0 or max_phase_mag(Jp, Jn, sp_C, 1.0) <= L:
        sn_C = 1.0
    elif max_phase_mag(Jp, Jn, sp_C, 0.0) >= L - 1e-14:
        sn_C = 0.0
    else:
        sn_C = brentq(lambda sn: max_phase_mag(Jp, Jn, sp_C, sn) - L, 0.0, 1.0, xtol=1e-13)

    # Rule D: magnitude-sum positive-sequence priority
    sp_D = min(1.0, L / mp) if mp > 0 else 1.0
    sn_D = min(1.0, max(0.0, L - sp_D * mp) / mn) if mn > 0 else 1.0

    # Rule N: per-phase negative-sequence priority
    sn_N = min(1.0, L / mn) if mn > 0 else 1.0
    if mp == 0 or max_phase_mag(Jp, Jn, 1.0, sn_N) <= L:
        sp_N = 1.0
    elif max_phase_mag(Jp, Jn, 0.0, sn_N) >= L - 1e-14:
        sp_N = 0.0
    else:
        sp_N = brentq(lambda sp: max_phase_mag(Jp, Jn, sp, sn_N) - L, 0.0, 1.0, xtol=1e-13)

    # Policy J (Eq. 12): suppress negative sequence per Rule C, freeze positive sequence at sA
    sp_J, sn_J = sA, sn_C

    return {
        'A (per-phase prop.)': (sA, sA),
        'B (sum prop.)':       (sB, sB),
        'C (per-phase pos.)':  (sp_C, sn_C),
        'D (sum pos.)':        (sp_D, sn_D),
        'N (per-phase neg.)':  (sp_N, sn_N),
        'J (decoupled neg.)':  (sp_J, sn_J),
    }


def main():
    print('=' * 74)
    print('Dual-Sequence Limiter Allocation & Feasibility Verification (Tab. 1 & Eq. 12)')
    print('=' * 74)

    # 1. Verify monotonicity theorem across 10,000 random (J_+, J_-) complex pairs
    rng = np.random.default_rng(42)
    Jp_rand = rng.uniform(0.1, 2.0, 10000) * np.exp(1j * rng.uniform(-np.pi, np.pi, 10000))
    Jn_rand = rng.uniform(0.1, 1.5, 10000) * np.exp(1j * rng.uniform(-np.pi, np.pi, 10000))
    max_cross = np.maximum.reduce([np.real((A_OP ** (-k)) * Jp_rand * np.conj(Jn_rand)) for k in (0, 1, 2)])
    assert np.all(max_cross >= -1e-15), 'Cross-term maximum must be non-negative!'
    print(f'[1] Monotonicity check over 10,000 random phasor pairs: min(max_k Re(a^-k J+ J-*)) = {max_cross.min():.3e} >= 0 (verified)')

    # 2. Representative first-post-fault-cycle demand (strong positive + residual negative sequence)
    Jp = 1.12 * np.exp(1j * np.radians(155.0))
    Jn = 0.48 * np.exp(1j * np.radians(-40.0))
    alloc = allocate_rules(Jp, Jn)

    print(f'\n[2] Illustrative Post-Fault Demand: |J_+| = {abs(Jp):.3f} p.u., |J_-| = {abs(Jn):.3f} p.u., L = {L_LIMIT:.2f} p.u.')
    print(f"  {'Rule':22s} | {'s_+':>6s} | {'s_-':>6s} | {'|I_+ref|':>8s} | {'|I_-ref|':>8s} | {'Peak Phase':>10s}")
    print('  ' + '-' * 72)
    for name, (sp, sn) in alloc.items():
        pk = max_phase_mag(Jp, Jn, sp, sn)
        assert pk <= L_LIMIT + 1e-11, f'Infeasible allocation for {name}!'
        print(f'  {name:22s} | {sp:6.4f} | {sn:6.4f} | {sp*abs(Jp):8.4f} | {sn*abs(Jn):8.4f} | {pk:10.4f}')

    # 3. Verify strict feasibility of convex interpolation s_pm(lambda) (Eq. 12)
    sA, _ = alloc['A (per-phase prop.)']
    spC, snC = alloc['C (per-phase pos.)']
    print('\n[3] Convex Interpolation s_pm(lambda) = (1-lambda)s_A + lambda*s_pm,C (Eq. 12)')
    for lam in (0.0, 0.25, 0.50, 0.75, 1.0):
        sp = (1.0 - lam) * sA + lam * spC
        sn = (1.0 - lam) * sA + lam * snC
        pk = max_phase_mag(Jp, Jn, sp, sn)
        assert pk <= L_LIMIT + 1e-11
        print(f'  lambda = {lam:.2f} => s_+ = {sp:.4f}, s_- = {sn:.4f} | |I_+ref| = {sp*abs(Jp):.4f}, peak = {pk:.4f} <= {L_LIMIT:.2f} (feasible)')

    print('\nAll dual-sequence limiting rules, Policy J, and convex interpolations verified.')


if __name__ == '__main__':
    main()
