"""Helpers shared by the 2D solvers: grid, difference matrices, the fast Laplace solver, integrals.

Arrays are indexed [ix, iy] as in MATLAB. The matrices are h^2 times the second difference
(BEUtilities.GetFinDiffMat / GetFinDiffMatZeroBnd); the discrete Laplacian of M is
    Delta_h M = (Dx M + M Dy^T) / h^2          (BEDomainUtils.DeltaH / DeltaHZeroBnd).
`Laplace2D` diagonalises Dx and Dy once and then solves (shift I - Delta_h) Z = F with four dense
matrix products.
It replaces the MATLAB solvers: eig + PentSolv/TridiagSolv/SevenSolv row by row (BEEngine), and
eig in both directions (BEEngineTaylorZeroBnd).
"""
import warnings

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

# central second-difference stencils, BEUtilities.GetFinDiffCoeff(-p/2:p/2, 2)
STENCIL = {2: [1.0, -2.0, 1.0],
           4: [-1 / 12, 4 / 3, -5 / 2, 4 / 3, -1 / 12],
           6: [1 / 90, -3 / 20, 3 / 2, -49 / 18, 3 / 2, -3 / 20, 1 / 90]}

# first rows of BEUtilities.GetFinDiffMatZeroBnd (the last rows are their mirror images)
ZERO_BND_ROWS = {2: [],
                 4: [[-38 / 15, 29 / 20, -2 / 15, 1 / 120]],
                 6: [[-327 / 140, 191 / 168, 167 / 1134, -1 / 7, 19 / 420, -77 / 13331],
                     [54 / 35, -235 / 84, 884 / 567, -5 / 28, 2 / 105, -11 / 11340]]}

# one-sided first rows of BEUtilities.GetFinDiffMat1DerZeroBnd; MATLAB fills the last rows with their
# mirror images (same signs)
FIRST_DER_ROWS = {2: [],
                  4: [[4, -3, 4 / 3, -1 / 4], [-5 / 6, 3 / 2, -1 / 2, 1 / 12]],
                  6: [[6, -15 / 2, 20 / 3, -15 / 4, 6 / 5, -1 / 6],
                      [-77 / 60, 5 / 2, -5 / 3, 5 / 6, -1 / 4, 1 / 30]]}
FIRST_DER_STENCIL = {2: [-1 / 2, 0, 1 / 2],
                     4: [1 / 12, -2 / 3, 0, 2 / 3, -1 / 12],
                     6: [-1 / 60, 3 / 20, -3 / 4, 0, 3 / 4, -3 / 20, 1 / 60]}


def grid(start, end, h):
    """start : h : end."""
    return start + h * np.arange(int(round((end - start) / h)) + 1)


def default_estep(tau):
    """BEEliptHyperbConnector.m: estep = max(floor((1/tau)/10), 1)."""
    return max(int(np.floor((1.0 / tau) / 10.0 + 1e-9)), 1)


def _check(n, order):
    if order not in STENCIL:
        raise ValueError("order must be 2, 4 or 6")
    if n < 2 * order:
        raise ValueError(f"grid of {n} nodes is too small for order {order}")


def _banded(n, stencil):
    half = len(stencil) // 2
    D = np.zeros((n, n))
    for k, c in zip(range(-half, half + 1), stencil):
        D += c * np.eye(n, k=k)
    return D


def fin_diff_matrix(n, order):
    """BEUtilities.GetFinDiffMat: central stencil in every row, u = 0 at the ghost nodes (symmetric)."""
    _check(n, order)
    return _banded(n, STENCIL[order])


def fin_diff_matrix_zero_bnd(n, order):
    """BEUtilities.GetFinDiffMatZeroBnd: central stencil inside; the first and last order/2 - 1 rows
    are one-sided formulas (not symmetric for order 4 and 6). For order 2 it is `fin_diff_matrix`."""
    _check(n, order)
    D = _banded(n, STENCIL[order])
    rows = ZERO_BND_ROWS[order]
    # MATLAB writes rows 1..order/2: the one-sided ones, then the central stencil cut at the edge
    for i in range(order // 2):
        D[i, :] = 0.0
        if i < len(rows):
            D[i, :len(rows[i])] = rows[i]
        else:
            st = STENCIL[order]
            cut = st[order // 2 - i:]
            D[i, :len(cut)] = cut
        D[n - 1 - i, :] = D[i, ::-1]
    return D


def first_derivative_matrix_zero_bnd(n, order):
    """BEUtilities.GetFinDiffMat1DerZeroBnd: h times the first difference. Ported as it is: for order
    4 and 6 the one-sided rows at the far end are the mirror images of the near ones without the
    change of sign a first derivative needs (it touches only the 2 edge rows, where u ~ 0)."""
    _check(n, order)
    D = _banded(n, FIRST_DER_STENCIL[order])
    for i, row in enumerate(FIRST_DER_ROWS[order]):
        D[i, :] = 0.0
        D[i, :len(row)] = row
        D[n - 1 - i, :] = D[i, ::-1]
    return D


def _eig(D):
    """D = P diag(lam) P^-1. Returns (lam, P, P^-1), real when the spectrum is real."""
    if np.allclose(D, D.T, rtol=0, atol=1e-14):
        lam, P = sla.eigh(D)
        return lam, P, P.T.copy()
    lam, P = sla.eig(D)
    if np.abs(lam.imag).max() < 1e-12 * np.abs(lam).max():
        order = np.argsort(lam.real)
        lam, P = lam.real[order], P[:, order]
        if np.abs(P.imag).max() < 1e-12:
            P = P.real
    return lam, P, sla.inv(P)


class Laplace2D:
    """Discrete Laplacian on an nx x ny grid with step h, and the solver of (shift I - Delta_h) Z = F.

    boundary="zero":  GetFinDiffMatZeroBnd (BEEngineTaylorZeroBnd, BEDomainUtils.DeltaHZeroBnd)
    boundary="ghost": GetFinDiffMat, zero ghost values (BEEngine, BEDomainUtils.DeltaH with zero
                      augmented points). For order 2 the two are the same matrix."""

    def __init__(self, nx, ny, h, order=2, boundary="zero"):
        if boundary not in ("zero", "ghost"):
            raise ValueError("boundary must be 'zero' or 'ghost'")
        make = fin_diff_matrix_zero_bnd if boundary == "zero" else fin_diff_matrix
        self.h, self.order, self.boundary = h, order, boundary
        Dx = make(nx, order)
        Dy = Dx if ny == nx else make(ny, order)
        self.Dx, self.Dy = sp.csr_matrix(Dx), sp.csr_matrix(Dy)
        lx, self.Px, self.Pxi = _eig(Dx)
        ly, Py, Pyi = (lx, self.Px, self.Pxi) if ny == nx else _eig(Dy)
        self.Py = Py
        self.PyT, self.PyiT = Py.T.copy(), Pyi.T.copy()
        self.complex = any(np.iscomplexobj(a) for a in (lx, ly, self.Px, Py))
        self.lam = (lx[:, None] + ly[None, :]) / h**2          # eigenvalues of Delta_h

    def apply(self, M):
        """Delta_h M."""
        return (self.Dx @ M + (self.Dy @ M.T).T) / self.h**2

    def solve(self, F, shift=1.0):
        """Z with (shift I - Delta_h) Z = F  (shift = 1: I - Delta_h; shift = 0: -Delta_h)."""
        Z = self.Px @ ((self.Pxi @ F @ self.PyiT) / (shift - self.lam)) @ self.PyT
        return Z.real if self.complex else Z


_warned = set()


def integral(term, h, order):
    """BEEngine.GetIntegralOf: trapezoid (order 2), Simpson (4) or Boole (6) rule in both directions.
    Simpson needs an even number of intervals and Boole a multiple of 4 (MATLAB stops with an error
    otherwise); here such a grid falls back to the trapezoid rule, with one warning."""
    def weights(n):
        w = np.ones(n)
        if order == 4 and (n - 1) % 2 == 0:
            w[1:-1:2], w[2:-1:2] = 4.0, 2.0
            return w * h / 3.0
        if order == 6 and (n - 1) % 4 == 0:
            w[0] = w[-1] = 7.0
            w[1:-1:2], w[2:-1:4], w[4:-1:4] = 32.0, 12.0, 14.0
            return w * 2.0 * h / 45.0
        if order != 2 and (order, n) not in _warned:
            _warned.add((order, n))
            warnings.warn(f"integral: {n - 1} intervals do not fit the order-{order} rule "
                          f"(need a multiple of {order - 2 if order == 4 else 4}); trapezoid rule used",
                          stacklevel=3)
        w[0] = w[-1] = 0.5
        return w * h
    return float(weights(term.shape[0]) @ term @ weights(term.shape[1]))


def picard(update, start, tol, max_iter, where=""):
    """Fixed-point iteration: x1 = update(start), x2 = update(x1), ... until
    max|x_k - x_{k-1}| <= tol * max|x_{k-1}|. Returns (x, number of updates)."""
    prev = update(start)
    cur = update(prev)
    cnt = 2
    while np.abs(cur - prev).max() > tol * np.abs(prev).max():
        if cnt >= max_iter:
            raise RuntimeError(f"too many Picard iterations{where}")
        prev, cur = cur, update(cur)
        cnt += 1
    return cur, cnt
