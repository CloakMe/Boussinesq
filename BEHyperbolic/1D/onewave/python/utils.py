"""Helpers shared by the onewave solvers: grid, difference matrices, Picard iteration.

Matrices follow the MATLAB helpers: Delta = h^2 * second difference with u = 0 at the ghost nodes
(deltah.m: [1 -2 1]; deltaOh4.m: [-1 16 -30 16 -1]/12, first row [-29 16 -1]/12). The banded MATLAB
solvers (pentsolv, diag3solv, BMM) are replaced by sparse LU factorisations (`factorize`).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def grid(start_x, end_x, h):
    """x = start_x : h : end_x."""
    n = int(round((end_x - start_x) / h)) + 1
    return start_x + h * np.arange(n)


def default_estep(tau):
    """TEST_BE1D.m: estep = max(floor((1/tau)/200), 1) (save every estep-th layer)."""
    return max(int(np.floor((1.0 / tau) / 200.0)), 1)


def delta2(n):
    """deltah.m: tridiag(1, -2, 1) (h^2 times the second difference, u = 0 outside)."""
    return sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1], format="csc")


def delta4(n, corner=-29.0):
    """deltaOh4.m: [-1 16 -30 16 -1]/12 with first/last diagonal entry -29/12 (corner=-30: zero
    ghost values, as BE1D_tv3.m uses it through BMM with m11 = dh(3,3))."""
    d0 = -30.0 * np.ones(n)
    d0[0] = d0[-1] = corner
    D = sp.diags([-np.ones(n - 2), 16 * np.ones(n - 1), d0, 16 * np.ones(n - 1), -np.ones(n - 2)],
                 [-2, -1, 0, 1, 2], format="csc")
    return D / 12.0


def delta2_zero_ends(n, h):
    """vesi_deltah.m as a matrix: 3-point second difference / h^2, first and last rows zero."""
    D = sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1], format="lil") / h**2
    D[0, :] = 0.0
    D[n - 1, :] = 0.0
    return D.tocsr()


def factorize(A):
    """Sparse LU of A, returned as a solve function b -> A^{-1} b."""
    return spla.factorized(sp.csc_matrix(A))


def picard(update, start, tol, max_iter, where=""):
    """Fixed-point iteration as in SIT_v3.m / SIT_v4_vesi.m: x1 = update(start), x2 = update(x1), ...
    until max|x_k - x_{k-1}| <= tol * max|x_{k-1}|. Returns (x, number of updates)."""
    prev = update(start)
    cur = update(prev)
    cnt = 2
    while np.abs(cur - prev).max() > tol * np.abs(prev).max():
        if cnt > max_iter:
            raise RuntimeError(f"too many Picard iterations{where}")
        prev, cur = cur, update(cur)
        cnt += 1
    return cur, cnt
