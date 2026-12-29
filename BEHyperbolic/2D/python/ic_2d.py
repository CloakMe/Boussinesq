"""Initial conditions of the 2D solvers.

best_fit            port of u_ex2d_mat_vc.m + dudt2d_mat3_vc_v2.m (WaveFactory2 / BestFitIC.m, vc = 1):
                    Christov's best-fit formula for the 2D soliton that moves along y with phase speed c,
                    and its time derivative. An approximation, not an exact solution. The two expressions
                    are a mechanical translation of the MATLAB ones (.^ -> **, .* -> *, ./ -> /).
load_elliptic_mat   port of WaveFactory1: the soliton computed by the elliptic solver
                    (BEEliptic/Boussinesq2D), read from its saved workspace; u_t = -c du/dy.

Arrays are indexed [ix, iy], as in MATLAB (X = x' * ones, Y = ones' * y).
"""
import numpy as np

from utils import first_derivative_matrix_zero_bnd


def mesh(x, y):
    """X[ix, iy] = x[ix], Y[ix, iy] = y[iy] (BEDomainUtils.GetNet)."""
    return np.meshgrid(x, y, indexing="ij")


def u_best_fit(X, Y, c, beta1):
    """u_ex2d_mat_vc.m (beta2 = alpha = 1 in the formula)."""
    x = X * np.sqrt(beta1)
    y = Y * np.sqrt(beta1)
    mv = (0.24e1 * (0.1e1 + 0.24e0 * x ** 2 + 0.24e0 * y ** 2) / np.cosh(np.sqrt(x ** 2 + y ** 2)) * (0.1e1 + 0.95e-1 * x **
        2 + 0.95e-1 * y ** 2) ** (-0.15e1) + c ** 2 * (-0.12e1 * (1 - beta1) * (0.1e1 - 0.177e0 * (x ** 2 + y ** 2)
        ** 0.1200000000e1) / np.cosh(np.sqrt(x ** 2 + y ** 2)) / (0.1e1 + 0.11e0 * (x ** 2 + y ** 2) ** 0.1050000000e1) -
        0.12e1 * beta1 * (0.1e1 + 0.22e0 * x ** 2 + 0.22e0 * y ** 2) / np.cosh(np.sqrt(x ** 2 + y ** 2)) / (0.1e1 + 0.11e0
        * (x ** 2 + y ** 2) ** 0.1200000000e1)) + c ** 2 * ((1 - beta1) * (0.312172e2 * x ** 2 + 0.312172e2 * y ** 2
        - 0.100834e2 * (x ** 2 + y ** 2) ** (0.3e1 / 0.2e1) + 0.397869e1 * (x ** 2 + y ** 2) ** 2 - 0.290619e-1 * (x
        ** 2 + y ** 2) ** 3) / (0.1e1 + 0.779734e2 * np.sqrt(x ** 2 + y ** 2) - 0.769199e2 * x ** 2 - 0.769199e2 * y **
        2 + 0.554646e2 * (x ** 2 + y ** 2) ** (0.3e1 / 0.2e1) - 0.129335e2 * (x ** 2 + y ** 2) ** 2 + 0.10351e1 * (x
        ** 2 + y ** 2) ** (0.5e1 / 0.2e1) + 0.628801e0 * (x ** 2 + y ** 2) ** 3 - 0.573272e-2 * (x ** 2 + y ** 2) **
        4) + beta1 * (0.312172e2 * x ** 2 + 0.312172e2 * y ** 2 - 0.100834e2 * (x ** 2 + y ** 2) ** (0.3e1 / 0.2e1)
        + 0.397869e1 * (x ** 2 + y ** 2) ** 2 - 0.290619e-1 * (x ** 2 + y ** 2) ** 3) / (0.1e1 + 0.779734e2 * np.sqrt(x
        ** 2 + y ** 2) - 0.769199e2 * x ** 2 - 0.769199e2 * y ** 2 + 0.554646e2 * (x ** 2 + y ** 2) ** (0.3e1 /
        0.2e1) - 0.129335e2 * (x ** 2 + y ** 2) ** 2 + 0.10351e1 * (x ** 2 + y ** 2) ** (0.5e1 / 0.2e1) + 0.628801e0
        * (x ** 2 + y ** 2) ** 3 - 0.573272e-2 * (x ** 2 + y ** 2) ** 4)) * (x**2 - y**2)/(x**2 + y**2 + 0.1e-8))
    return mv


def dudt_best_fit(X, Y, c, beta1, beta2=1.0):
    """dudt2d_mat3_vc_v2.m. NaN at the origin (0/0), as in MATLAB; `best_fit` sets it to 0 there."""
    x = X * np.sqrt(beta1)
    y = Y * np.sqrt(beta1)
    R2 = x**2 + y**2
    R = np.sqrt(R2)
    R212 = R2**1.2
    R2105 = R2**1.05
    CSR2 = np.cosh(R)
    SNR2 = np.sinh(R)
    o1R2 = 0.095 * R2
    o2R2 = 0.24 * R2
    o3R2 = 0.22 * R2
    o4R2 = 0.769199e2 * R2
    o5R2 = 0.312172e2 * R2
    X_Y = x**2 - y**2
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        cg0 = (-0.1152e1 * y * c / CSR2 * (0.1e1 + o1R2) ** (-0.15e1) + 0.24e1 * (0.1e1 + o2R2) / CSR2 ** 2 * (0.1e1 +
            o1R2) ** (-0.15e1) * SNR2 * R2 ** (-0.1e1 / 0.2e1) * y * c + 0.68400e0 * (0.1e1 + o2R2) / CSR2 * (0.1e1 +
            o1R2) ** (-0.25e1) * y * c + c ** 2 * (-0.5097600000e0 * (1 - beta1) * R2 ** 0.200000000e0 * y * c / CSR2 /
            (0.1e1 + 0.11e0 * R2105) - 0.12e1 * (1 - beta1) * (0.1e1 - 0.177e0 * R212) / CSR2 ** 2 / (0.1e1 + 0.11e0 *
            R2105) * SNR2 * R2 ** (-0.1e1 / 0.2e1) * y * c - 0.2772000000e0 * (1 - beta1) * (0.1e1 - 0.177e0 * R212) /
            CSR2 / (0.1e1 + 0.11e0 * R2105) ** 2 * R2 ** 0.50000000e-1 * y * c + 0.528e0 * beta1 * y * c / CSR2 / (0.1e1
            + 0.11e0 * R212) - 0.12e1 * beta1 * (0.1e1 + o3R2) / CSR2 ** 2 / (0.1e1 + 0.11e0 * R212) * SNR2 * R2 **
            (-0.1e1 / 0.2e1) * y * c - 0.3168000000e0 * beta1 * (0.1e1 + o3R2) / CSR2 / (0.1e1 + 0.11e0 * R212) ** 2 *
            R2 ** 0.200000000e0 * y * c) + c ** 2 * ((1 - beta1) * (-0.624344e2 * y * c + 0.302502e2 * R * y * c -
            0.1591476e2 * R2 * y * c + 0.1743714e0 * R2 ** 2 * y * c) / (0.1e1 + 0.779734e2 * R - o4R2+ 0.554646e2 * R2
            ** (0.3e1 / 0.2e1) - 0.129335e2 * R2 ** 2 + 0.10351e1 * R2 ** (0.5e1 / 0.2e1) + 0.628801e0 * R2 ** 3 -
            0.573272e-2 * R2 ** 4) - (1 - beta1) * (o5R2 - 0.100834e2 * R2 ** (0.3e1 / 0.2e1) + 0.397869e1 * R2 ** 2 -
            0.290619e-1 * R2 ** 3) / (0.1e1 + 0.779734e2 * R - o4R2+ 0.554646e2 * R2 ** (0.3e1 / 0.2e1) - 0.129335e2 *
            R2 ** 2 + 0.10351e1 * R2 ** (0.5e1 / 0.2e1) + 0.628801e0 * R2 ** 3 - 0.573272e-2 * R2 ** 4) ** 2 *
            (-0.779734e2 * R2 ** (-0.1e1 / 0.2e1) * y * c + 0.1538398e3 * y * c - 0.1663938e3 * R * y * c + 0.517340e2 *
            R2 * y * c - 0.51755e1 * R2 ** (0.3e1 / 0.2e1) * y * c - 0.3772806e1 * R2 ** 2 * y * c + 0.4586176e-1 * R2
            ** 3 * y * c) + beta1 * (-0.624344e2 * y * c + 0.302502e2 * R * y * c - 0.1591476e2 * R2 * y * c +
            0.1743714e0 * R2 ** 2 * y * c) / (0.1e1 + 0.779734e2 * R - o4R2+ 0.554646e2 * R2 ** (0.3e1 / 0.2e1) -
            0.129335e2 * R2 ** 2 + 0.10351e1 * R2 ** (0.5e1 / 0.2e1) + 0.628801e0 * R2 ** 3 - 0.573272e-2 * R2 ** 4) -
            beta1 * (o5R2 - 0.100834e2 * R2 ** (0.3e1 / 0.2e1) + 0.397869e1 * R2 ** 2 - 0.290619e-1 * R2 ** 3) / (0.1e1
            + 0.779734e2 * R - o4R2+ 0.554646e2 * R2 ** (0.3e1 / 0.2e1) - 0.129335e2 * R2 ** 2 + 0.10351e1 * R2 **
            (0.5e1 / 0.2e1) + 0.628801e0 * R2 ** 3 - 0.573272e-2 * R2 ** 4) ** 2 * (-0.779734e2 * R2 ** (-0.1e1 / 0.2e1)
            * y * c + 0.1538398e3 * y * c - 0.1663938e3 * R * y * c + 0.517340e2 * R2 * y * c - 0.51755e1 * R2 ** (0.3e1
            / 0.2e1) * y * c - 0.3772806e1 * R2 ** 2 * y * c + 0.4586176e-1 * R2 ** 3 * y * c)) * (X_Y) / R2 + 0.2e1 * c
            ** 3 * ((1 - beta1) * (o5R2 - 0.100834e2 * R2 ** (0.3e1 / 0.2e1) + 0.397869e1 * R2 ** 2 - 0.290619e-1 * R2
            ** 3) / (0.1e1 + 0.779734e2 * R - o4R2+ 0.554646e2 * R2 ** (0.3e1 / 0.2e1) - 0.129335e2 * R2 ** 2 +
            0.10351e1 * R2 ** (0.5e1 / 0.2e1) + 0.628801e0 * R2 ** 3 - 0.573272e-2 * R2 ** 4) + beta1 * (o5R2 -
            0.100834e2 * R2 ** (0.3e1 / 0.2e1) + 0.397869e1 * R2 ** 2 - 0.290619e-1 * R2 ** 3) / (0.1e1 + 0.779734e2 * R
            - o4R2+ 0.554646e2 * R2 ** (0.3e1 / 0.2e1) - 0.129335e2 * R2 ** 2 + 0.10351e1 * R2 ** (0.5e1 / 0.2e1) +
            0.628801e0 * R2 ** 3 - 0.573272e-2 * R2 ** 4)) * y / R2 + 0.2e1 * c ** 3 * ((1 - beta1) * (o5R2 - 0.100834e2
            * R2 ** (0.3e1 / 0.2e1) + 0.397869e1 * R2 ** 2 - 0.290619e-1 * R2 ** 3) / (0.1e1 + 0.779734e2 * R - o4R2+
            0.554646e2 * R2 ** (0.3e1 / 0.2e1) - 0.129335e2 * R2 ** 2 + 0.10351e1 * R2 ** (0.5e1 / 0.2e1) + 0.628801e0 *
            R2 ** 3 - 0.573272e-2 * R2 ** 4) + beta1 * (o5R2 - 0.100834e2 * R2 ** (0.3e1 / 0.2e1) + 0.397869e1 * R2 ** 2
            - 0.290619e-1 * R2 ** 3) / (0.1e1 + 0.779734e2 * R - o4R2 + 0.554646e2 * R2 ** (0.3e1 / 0.2e1) - 0.129335e2
            * R2 ** 2 + 0.10351e1 * R2 ** (0.5e1 / 0.2e1) + 0.628801e0 * R2 ** 3 - 0.573272e-2 * R2 ** 4)) * (X_Y) / R2
            ** 2 * y)
    return (beta1 / np.sqrt(beta2)) * cg0


def best_fit(x, y, c, beta1, beta2=1.0):
    """(u, u_t) at t = 0 on the grid x, y: WaveFactory2 with vc = 1. u_t = 0 for c = 0; the node at
    the origin (0/0 in the formula) gets u_t = 0, as in WaveFactory2."""
    X, Y = mesh(x, y)
    with np.errstate(over="ignore"):
        u = u_best_fit(X, Y, c, beta1)
    if c == 0:
        return u, np.zeros_like(u)
    ut = dudt_best_fit(X, Y, c, beta1, beta2)
    ut[~np.isfinite(ut)] = 0.0
    return u, ut


def dudt_from_u(u, c, h, order):
    """WaveFactory.GetTDer: u_t = -c du/dy with the one-sided first-difference matrix of
    BEUtilities.GetFinDiffMat1DerZeroBnd (the wave moves along +y with speed c)."""
    D1 = first_derivative_matrix_zero_bnd(u.shape[1], order)
    return -c * (u @ D1.T) / h


def load_elliptic_mat(path, order=None, bnd_cut=0.0):
    """WaveFactory1: read a workspace saved by the elliptic solver. Returns a dict with x, y, h, u, ut,
    c, alpha, beta1, beta2, order, mu, theta. `order` overrides the order of the file (the engines
    take 2, 4, 6); bnd_cut removes a strip of that width on every side."""
    import scipy.io as sio
    d = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    h = float(d["h"])
    x, y = np.asarray(d["x"], float), np.asarray(d["y"], float)
    u = np.asarray(d["bigU"], float)
    c = float(d["c"])
    file_order = len(np.atleast_1d(d["derivative"].second)) - 1
    order = file_order if order is None else order
    if order not in (2, 4, 6):
        raise ValueError(f"order {order} of {path}: the time-stepping engines take 2, 4 or 6 (give the order)")
    mu = getattr(d["mu"], "muU", None) if "mu" in d else None
    if mu is None:
        mu = float(d["c1"]) if "c1" in d else 0.0           # "Using old c1, c2 params!"
    zero_bnd = int(getattr(d.get("prmtrs"), "useZeroBoundary", 0) or 0)
    if zero_bnd:
        mu = 0.0
    ut = dudt_from_u(u, c, h, order)
    n = int(round(bnd_cut / h))
    if n:
        x, y, u, ut = x[n:-n], y[n:-n], u[n:-n, n:-n], ut[n:-n, n:-n]
    return dict(x=x, y=y, h=h, u=u, ut=ut, c=c, alpha=float(d["al"]), beta1=float(d["bt1"]),
                beta2=float(d["bt2"]), order=order, file_order=file_order, mu=float(mu),
                theta=float(np.atleast_1d(d["theta"])[-1]), use_zero_boundary=zero_bnd)
