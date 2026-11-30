"""Floating-point geometry of Xbar on an FFT grid of the full torus (float64, NOT rigorous).

Used for: the trigonometric approximation g of 1/|Xbar_x|^2 (any g is admissible; its quality enters the proof only
through the exact defect |1 - g lambda^2|_1), and for the floating-point cross-checks (sector conventions, exact
eigenfunctions).  Coefficient arrays A[k, p, n] in the bases cos(px)cos(nt), sin(px)cos(nt), cos(px)sin(nt).
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import numpy as np

PAR = [(0, 0), (1, 0), (0, 1)]


def hat_from_parity(Ak, sx, st, Ng, Ngt):
    """exponential coefficients (FFT layout) of sum Ak[p,n] T_sx(px) T_st(nt), T_0 = cos, T_1 = sin."""
    M, N = Ak.shape[0] - 1, Ak.shape[1] - 1
    p = np.arange(M + 1); n = np.arange(N + 1)
    H = np.zeros((Ng, Ngt), complex)
    fx = [(1, 0.5), (-1, 0.5)] if sx == 0 else [(1, -0.5j), (-1, 0.5j)]
    ft = [(1, 0.5), (-1, 0.5)] if st == 0 else [(1, -0.5j), (-1, 0.5j)]
    for s1, w1 in fx:
        for s2, w2 in ft:
            np.add.at(H, (((s1 * p) % Ng)[:, None], ((s2 * n) % Ngt)[None, :]), w1 * w2 * Ak)
    return H


def freqs(Ng, Ngt):
    return np.fft.fftfreq(Ng, 1.0 / Ng)[:, None], np.fft.fftfreq(Ngt, 1.0 / Ngt)[None, :]


def to_grid(H):
    return (np.fft.ifft2(H) * H.size).real


def to_hat(f):
    return np.fft.fft2(f) / f.size


def cross(a, b):
    return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


def dot(a, b):
    return (a * b).sum(0)


def fields(A, Ng, Ngt):
    """X and its first and second derivatives on the grid (dict of arrays of shape (3, Ng, Ngt))."""
    P, Q = freqs(Ng, Ngt)
    F = {k: np.zeros((3, Ng, Ngt)) for k in ('X', 'Xx', 'Xt', 'Xxx', 'Xxt', 'Xtt')}
    for k in range(3):
        H = hat_from_parity(A[k], PAR[k][0], PAR[k][1], Ng, Ngt)
        for nm, fac in (('X', 1), ('Xx', 1j * P), ('Xt', 1j * Q), ('Xxx', -P * P), ('Xxt', -P * Q), ('Xtt', -Q * Q)):
            F[nm][k] = to_grid(H * fac)
    return F


def cos_cos_coeffs(fgrid, amax, bmax):
    """coefficients c[a,b] of an even-even grid function in the basis cos(ax)cos(bt), 0<=a<=amax, 0<=b<=bmax."""
    Fh = to_hat(fgrid).real
    c = Fh[:amax + 1, :bmax + 1].copy()
    c[1:, :] *= 2; c[:, 1:] *= 2
    return c


def eval_cos_cos(c, Ng, Ngt):
    """grid values of sum c[a,b] cos(ax) cos(bt)."""
    return to_grid(hat_from_parity(c, 0, 0, Ng, Ngt))


def lap_sigma(f, sig):
    P, Q = freqs(*f.shape)
    return to_grid(to_hat(f) * (-(P * P) - sig * Q * Q))
