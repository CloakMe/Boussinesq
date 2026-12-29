"""Port of IC_2Waves.m: the two-soliton u = 2 (log F)_xx and its time derivative.

    F = C + a1 e^eta1 + a2 e^eta2 + a12 e^(eta1 + eta2),   eta_i = k_i x + w_i t + b_i,
    w_i = sqrt(k_i^2 (1 - k_i^2)),
    C = a1 a2 (4k1^4 + 4k2^4 - 3k1^2 - 3k2^2 - 2k1^2 k2^2 + 6 w1 w2) / (a12 (k1+k2)^2 (4k1^2 + 4k1k2 + 4k2^2 - 3)).

The MATLAB file writes the same function expanded; here it is built from F and its
derivatives (u = 2 (F_xx/F - F_x^2/F^2), u_t by the quotient rule).
"""
import numpy as np


def _w(k):
    return np.sqrt(k**2 * (1.0 - k**2))


def default_parameters():
    """The values used in TEST_BE1D.m (and in GetInitialCondition2w without arguments)."""
    k1, k2 = 1.0 / 3.0, -0.5
    return dict(k1=k1, k2=k2, b1=-_w(k1) * 20, b2=-_w(k2) * 20, a1=1.0, a2=1.0, a12=1.0)


def two_waves(x, t, k1, k2, b1, b2, a1, a2, a12):
    """[u, du/dt] at time t (GetInitialCondition2w)."""
    x = np.asarray(x, dtype=float)
    w1, w2 = _w(k1), _w(k2)
    C = (a1 * a2 * (4 * k1**4 + 4 * k2**4 - 3 * k1**2 - 3 * k2**2 - 2 * k1**2 * k2**2 + 6 * w1 * w2)
         / a12 / (k1 + k2)**2 / (4 * k1**2 + 4 * k1 * k2 + 4 * k2**2 - 3))
    # terms c_j * exp(kappa_j x + omega_j t + beta_j)
    terms = [(a1, k1, w1, b1), (a2, k2, w2, b2), (a12, k1 + k2, w1 + w2, b1 + b2)]
    F, Fx, Fxx, Ft, Fxt, Fxxt = C, 0.0, 0.0, 0.0, 0.0, 0.0
    for c, kap, om, b in terms:
        e = c * np.exp(kap * x + om * t + b)
        F = F + e
        Fx = Fx + kap * e
        Fxx = Fxx + kap**2 * e
        Ft = Ft + om * e
        Fxt = Fxt + kap * om * e
        Fxxt = Fxxt + kap**2 * om * e
    u = 2.0 * (Fxx / F - Fx**2 / F**2)
    dudt = 2.0 * (Fxxt / F - Fxx * Ft / F**2 - 2 * Fx * Fxt / F**2 + 2 * Fx**2 * Ft / F**3)
    return u, dudt


def single_wave(x, t, c, alpha, beta1, beta2):
    """Port of u_ex.m and dudt_ex.m: the soliton of the full BPE
        (I - d2/dx2) u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ],   beta = beta1/beta2
    (the equation of Taylor v2 and of the conservative scheme),
        u = 3 (c^2 - 1) / (2 alpha) sech^2( s (x - c sqrt(beta) t) / 2 ),  s = sqrt(beta1 (c^2-1)/(beta1 c^2 - beta2)),
    moving with speed c sqrt(beta). Returns [u, du/dt]. TEST_BE1D.m (ic_new = false) uses
    x + shift in place of x, c = 3, shift = 30."""
    x = np.asarray(x, dtype=float)
    s = np.sqrt(beta1 * (c * c - 1) / (beta1 * c * c - beta2))
    speed = c * np.sqrt(beta1 / beta2)
    z = s * (x - speed * t) / 2
    A = 3 * (c * c - 1) / (2 * alpha)
    u = A / np.cosh(z) ** 2
    dudt = A / np.cosh(z) ** 2 * np.tanh(z) * s * speed      # d/dt sech^2(z) = 2 sech^2 tanh * s speed / 2
    return u, dudt


def two_waves_bpe(x, t, c, shift, alpha, beta1, beta2):
    """Sum of two solitons of the full BPE (single_wave) that move towards each other: the right-moving
    one centred at x = -shift + speed t, the left-moving one its mirror image, speed = c sqrt(beta).
    Each wave alone is an exact solution; the sum is one only while the waves are apart (their tails
    overlap by about exp(-s shift) of the amplitude at t = 0). After the collision the true solution
    differs from this formula by the phase shift and the radiation. Not in the MATLAB code.
    Returns [u, du/dt]."""
    x = np.asarray(x, dtype=float)
    if (c * c - 1) * (beta1 * c * c - beta2) <= 0:
        raise ValueError(f"no soliton of the full BPE for c = {c}, beta1 = {beta1}, beta2 = {beta2}: "
                         "c^2 - 1 and beta1 c^2 - beta2 must have the same sign")
    ur, vr = single_wave(x + shift, t, c, alpha, beta1, beta2)
    ul, vl = single_wave(-x + shift, t, c, alpha, beta1, beta2)
    return ur + ul, vr + vl


def single_wave_good(x, t, c, alpha, beta1, beta2):
    """Soliton of the equation WITHOUT u_xxtt (Taylor v3; Vesi for beta = 1),
        u_tt = d2/dx2 [ beta u - u_xx + alpha beta u^2 ],   beta = beta1/beta2:
        u = 3 (c^2 - beta) / (2 alpha beta) sech^2( sqrt(beta - c^2) (x - c t) / 2 ),   needs c^2 < beta.
    (From c^2 u = beta u - u'' + alpha beta u^2 for u(x - c t).) For beta = 1 and c = sqrt(1 - k^2) it is
    the one-wave limit of the IC_2Waves two-soliton, (k^2/2) sech^2(k (x - c t)/2). Not in the MATLAB code.
    Returns [u, du/dt]."""
    x = np.asarray(x, dtype=float)
    beta = beta1 / beta2
    if c * c >= beta:
        raise ValueError(f"this soliton needs c^2 < beta (c = {c}, beta = {beta})")
    s = np.sqrt(beta - c * c)
    z = s * (x - c * t) / 2
    A = 3 * (c * c - beta) / (2 * alpha * beta)
    u = A / np.cosh(z) ** 2
    dudt = u * np.tanh(z) * s * c          # d/dt sech^2(z) = 2 sech^2 tanh * (-s c/2) * (-1)
    return u, dudt
