# -*- coding: utf-8 -*-
"""
Principle Verification Script 2: Exact Discrete Recurrence, Weighting Kernel & Conditional Bound
================================================================================================
Verifies Eqs. (8)-(11) and Eq. (18) of the manuscript:
  1. Exact algebraic equivalence between step-by-step recurrence (Eqs. 8-9) and the closed-form
     angular-gain kernel eta_n(R) with cancellation of (1 - b) (Eq. 10)
  2. Strict positivity and monotonic decay of weights W_l = 2 - (1 + b) * b^(n - 1 - l)
  3. Exact decomposition Gamma = Gamma_1 + Gamma_2 across the 20 ms first-cycle boundary (Eq. 11)
  4. Exact linear SLP error recurrence xi' = gamma * xi - (gamma - 1) * e_p / Ks and tight
     conditional residual bound |gamma^(-n) * xi_n - xi_0| <= (1 - gamma^(-n)) * eps / Ks (Eq. 18)
"""

import numpy as np


def verify_angular_gain_identity():
    M, Ds, T = 4.0, 15.0, 100e-6
    n = 1000   # 100 ms observation window
    m = 200    # 20 ms first-cycle boundary
    b = np.exp(-Ds * T / M)
    P_ref = -0.90

    rng = np.random.default_rng(2026)
    # Synthetic post-clearing filtered active-power trajectories p_fA, p_fC with identical left-limit at l=0
    pf_A = -0.70 - 0.15 * (1.0 - np.exp(-np.arange(n) / 180.0)) + 0.02 * rng.standard_normal(n)
    delta_pf = -0.16 * np.exp(-np.arange(n) / 220.0)
    delta_pf[0] = 0.0  # left-limit continuity at clearing step k => Delta_s p_f[k] = 0
    pf_C = pf_A + delta_pf

    def step_recurrence(pf_seq, df0=-0.84, th0=-28.5):
        df = np.zeros(n + 1)
        th = np.zeros(n + 1)
        df[0], th[0] = df0, th0
        cf = 50.0 * (1.0 - b) / Ds
        for l in range(n):
            df[l + 1] = b * df[l] + cf * (P_ref - pf_seq[l])
            th[l + 1] = th[l] + 180.0 * T * (df[l] + df[l + 1])
        return df, th

    _, th_A = step_recurrence(pf_A)
    _, th_C = step_recurrence(pf_C)
    eta_direct = th_C[n] - th_A[n]

    # Closed-form weighted sum (Eq. 10)
    ell = np.arange(n)
    W_ell = 2.0 - (1.0 + b) * (b ** (n - 1 - ell))
    eta_closed = -(9000.0 / Ds) * T * np.sum(W_ell * delta_pf)
    eta_seg1 = -(9000.0 / Ds) * T * np.sum(W_ell[:m] * delta_pf[:m])
    eta_seg2 = -(9000.0 / Ds) * T * np.sum(W_ell[m:] * delta_pf[m:])

    err = abs(eta_direct - eta_closed)
    assert np.all(W_ell > 0.0), 'Weights W_l must be strictly positive.'
    assert np.all(np.diff(W_ell) < 0.0), 'Weights W_l must decrease monotonically with l.'
    assert err < 1e-12, f'Unexpected mismatch: {err}'

    print('[1] Discrete Recurrence vs. Closed-Form Kernel (Eqs. 8-11)')
    print(f'  b = exp(-Ds*T/M) = {b:.10f},  prefactor = -9000*T/Ds = {-9000.0 * T / Ds:.6f} deg/p.u.')
    print(f'  W_0 = {W_ell[0]:.6f} > W_{m-1} = {W_ell[m-1]:.6f} > W_{n-1} = {W_ell[-1]:.6f} > 0 (monotone verified)')
    print(f'  eta_n direct     = {eta_direct:+.12f} deg')
    print(f'  eta_n Eq. (10)   = {eta_closed:+.12f} deg  (seg1 0-20 ms: {eta_seg1:+.4f}, seg2 20-100 ms: {eta_seg2:+.4f})')
    print(f'  |direct - Eq.10| = {err:.3e} deg  (< 1e-12 verified)')


def verify_conditional_residual_bound():
    M, Ds, T = 4.0, 15.0, 100e-6
    Ks = 0.006984  # benchmark Fig. 4 slope magnitude (deg^-1)
    b = np.exp(-Ds * T / M)
    q = -np.expm1(-Ds * T / M)  # 1 - b without catastrophic cancellation
    cf = 50.0 * q / Ds
    h = 180.0 * T
    # Shifted quadratic for d = gamma - 1 > 0: d^2 + (q - h*cf*Ks)*d - 2*h*cf*Ks = 0
    alpha = h * cf * Ks
    d_g = 0.5 * (-(q - alpha) + np.sqrt((q - alpha)**2 + 8.0 * alpha))
    gamma = 1.0 + d_g
    kappa_s = h * (1.0 + b) / (d_g + q)

    n = 1000
    eps_bound = 0.025
    rng = np.random.default_rng(7)
    e_rand = rng.uniform(-eps_bound, eps_bound, size=n)
    e_worst = np.full(n, eps_bound)

    def propagate(x0, df0, ep_seq):
        x, df = x0, df0
        xi0 = x + kappa_s * df
        xi_direct = xi0
        for ep in ep_seq:
            df_next = b * df + cf * (Ks * x - ep)
            x_next = x + h * (df + df_next)
            x, df = x_next, df_next
            xi_direct = gamma * xi_direct - d_g * ep / Ks
        xi_from_state = x + kappa_s * df
        return xi0, xi_from_state, xi_direct

    xi0_r, xi_n_r, xi_rec_r = propagate(16.0, -0.35, e_rand)
    xi0_w, xi_n_w, xi_rec_w = propagate(16.0, -0.35, e_worst)

    lhs_rand = abs((gamma ** (-n)) * xi_n_r - xi0_r)
    lhs_worst = abs((gamma ** (-n)) * xi_n_w - xi0_w)
    rhs_bound = (1.0 - gamma ** (-n)) * eps_bound / Ks

    assert abs(xi_n_r - xi_rec_r) < 1e-11
    assert lhs_rand <= rhs_bound + 1e-12
    assert abs(lhs_worst - rhs_bound) < 1e-11

    print('\n[2] Linear SLP Projection Recurrence & Conditional Residual Bound (Eqs. 16-18)')
    print(f'  State vs. 1D xi-recurrence error : {abs(xi_n_r - xi_rec_r):.3e} deg')
    print(f'  Theoretical bound (eps={eps_bound:.3f})  : {rhs_bound:.6f} deg')
    print(f'  Random bounded residual LHS      : {lhs_rand:.6f} deg  (<= bound verified)')
    print(f'  Worst-case e_p == +eps LHS       : {lhs_worst:.6f} deg  (exact tightness: diff = {abs(lhs_worst - rhs_bound):.2e})')


def main():
    print('=' * 72)
    print('Discrete Recurrence & Conditional Residual Bound Verification')
    print('=' * 72)
    verify_angular_gain_identity()
    verify_conditional_residual_bound()
    print('\nAll discrete recurrence & residual bound checks passed.')


if __name__ == '__main__':
    main()
