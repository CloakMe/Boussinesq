"""Finite-difference operators used by the two-wave Newton solver.

Python counterparts of the MATLAB helpers in the parent folder:

* GetFiniteDifferenceCoeff        -> finite_difference_coeff
* GenerateBandDiagMatrix(...,
      'dudxZero', 'dudxZero')     -> even_band_matrix
* X/YDerivativeEvenFunctions2D    -> x_derivative_even / t_derivative_even
* GetResidual('xte', ...)         -> residual_xte

Arrays follow the MATLAB layout: U has shape (len(x), len(t)), so axis 0 is x and
axis 1 is t. "Even" means mirror reflection about the first and the last node
(zero first derivative there), exactly as the MATLAB *EvenFunctions2D helpers do.
"""
from math import factorial

import numpy as np
import scipy.sparse as sp


def finite_difference_coeff(nodes, derivative_order):
    """Coefficients c with  u^(m)(0) ~ sum_j c_j u(nodes_j)  (unit grid step).

    Example: finite_difference_coeff([-1, 0, 1], 2) -> [1, -2, 1].
    Divide by h**m for grid step h.
    """
    nodes = np.asarray(nodes, dtype=float)
    n = nodes.size
    # Taylor table: sum_j c_j nodes_j^p / p! = delta_{p,m},  p = 0..n-1
    table = np.array([[x ** p / factorial(p) for x in nodes] for p in range(n)])
    rhs = np.zeros(n)
    rhs[derivative_order] = 1.0
    c = np.linalg.solve(table, rhs)
    c[np.abs(c) < 1e-10] = 0.0
    return c


def even_band_matrix(band, n):
    """Sparse n x n matrix of the centred stencil `band` with mirror (even)
    reflection at both ends; equals GenerateBandDiagMatrix(band, n, 'dudxZero', 'dudxZero').
    """
    band = np.asarray(band, dtype=float).ravel()
    s = band.size // 2
    if n < band.size:
        raise ValueError(f"need at least {band.size} grid nodes, got {n}")
    rows, cols, vals = [], [], []
    for i in range(n):
        for k in range(-s, s + 1):
            j = i + k
            if j < 0:
                j = -j
            elif j > n - 1:
                j = 2 * (n - 1) - j
            rows.append(i)
            cols.append(j)
            vals.append(band[k + s])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, n))  # duplicates are summed


def _apply_even(U, band, axis):
    """Apply a centred stencil along `axis` using mirror padding (independent of
    even_band_matrix, used to cross-check it)."""
    band = np.asarray(band, dtype=float).ravel()
    s = band.size // 2
    pad = [(0, 0), (0, 0)]
    pad[axis] = (s, s)
    Up = np.pad(U, pad, mode="reflect")  # 'reflect' = mirror about the edge node
    n = U.shape[axis]
    out = np.zeros_like(U, dtype=float)
    for k, ck in enumerate(band):
        if ck:
            out += ck * np.take(Up, range(k, k + n), axis=axis)
    return out


def x_derivative_even(U, band):
    return _apply_even(U, band, axis=0)


def t_derivative_even(U, band):
    return _apply_even(U, band, axis=1)


def residual_xte(U, bt, bt_ext, coef_u_square, d2x, d2t):
    """Port of GetResidual('xte', bt, btExt, c, U, coefPhiSquare, ...):

        -bt*Uxx + bt*Utt - (coef*bt*U^2)xx + Uxxxx - btExt*bt*Uxxtt
    """
    Uxx = x_derivative_even(U, d2x)
    Utt = t_derivative_even(U, d2t)
    return (-bt * Uxx + bt * Utt
            - x_derivative_even(coef_u_square * bt * U ** 2, d2x)
            + x_derivative_even(Uxx, d2x)
            - bt_ext * bt * x_derivative_even(Utt, d2x))
