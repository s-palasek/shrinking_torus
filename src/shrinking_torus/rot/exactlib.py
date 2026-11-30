"""Exact arithmetic for trigonometric polynomials in C_G-type parity classes (no rounding anywhere).

A real function f with parities (ss, st) (0 = cos/even, 1 = sin/odd in x resp. t) is stored as an integer array
G[m,n], m in [-Mx,Mx], n in [-Nx,Nx], and a scale S, such that its exponential Fourier coefficients are
    fhat[m,n] = i^{-(ss+st)} * G[m,n] / 2^S.
(For f = sum_{P,Q>=0} A[P,Q] T_ss(Px) T_st(Qt), fhat[m,n] = A[|m|,|n|] e_ss(m) e_st(n) with e_cos(m) = 1/2 (m != 0),
 1 (m = 0), e_sin(m) = sign(m)/(2i); hence G = A * eint_ss(m) * eint_st(n) / 4 * 2^S with eint_cos = 1 or 2, eint_sin = sign.)
Products: fhat_1 * fhat_2 (convolution) = i^{-(k1+k2)} (G1*G2)/2^(S1+S2), and i^{-(k1+k2)} = (-1)^{[ss1&ss2]+[st1&st2]} i^{-k}
with k the parity count of the product.  Convolutions are exact integer polynomial products (FLINT fmpz_poly,
Kronecker substitution).  d/dx multiplies fhat by i m:  G -> (+m G if ss=1 else -m G), parity ss flips.
This is a copy of the exact-arithmetic module of the earlier floating-point pipeline; the only changes are the guard
against python -O below and its two asserts, which are explicit raises here (same conditions).
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import numpy as np
from fractions import Fraction
from flint import fmpz_poly

class EF:
    __slots__ = ('G', 'ss', 'st', 'S', 'Mx', 'Nx')
    def __init__(self, G, ss, st, S):
        self.G = G; self.ss = ss; self.st = st; self.S = S
        self.Mx = (G.shape[0] - 1) // 2; self.Nx = (G.shape[1] - 1) // 2

def eint(sig, m):
    m = np.asarray(m)
    if sig == 0:
        return np.where(m == 0, 2, 1).astype(object)
    return np.sign(m).astype(object)

def from_coef(A, ss, st, SA):
    """A: object int array (Mx+1,Nx+1) = coefficients * 2^SA."""
    Mx, Nx = A.shape[0] - 1, A.shape[1] - 1
    m = np.arange(-Mx, Mx + 1); n = np.arange(-Nx, Nx + 1)
    G = A[np.abs(m)][:, np.abs(n)] * eint(ss, m)[:, None] * eint(st, n)[None, :]
    return EF(G, ss, st, SA + 2)

def coef_fraction(f, P, Q):
    """exact real coefficient A[P,Q] (P,Q >= 0) of f in its parity basis T_ss(Px)T_st(Qt)."""
    if not (0 <= P <= f.Mx and 0 <= Q <= f.Nx):
        return Fraction(0)
    d = int(eint(f.ss, P)) * int(eint(f.st, Q))
    if d == 0:
        return Fraction(0)
    return Fraction(4 * int(f.G[f.Mx + P, f.Nx + Q]), d * (1 << f.S))

def check_symmetric(f):
    """exact check that G has the parity symmetry of (ss,st): G[-m,n] = (-1)^ss G[m,n], G[m,-n] = (-1)^st G[m,n]."""
    G = f.G
    a = G[::-1, :]; b = G[:, ::-1]
    sa = -1 if f.ss else 1; sb = -1 if f.st else 1
    return bool(np.all(a == sa * G)) and bool(np.all(b == sb * G))

def _topoly(h, W):
    a = np.zeros((2 * h.Mx + 1, W), dtype=object); a[:] = 0
    a[:, :2 * h.Nx + 1] = h.G
    return fmpz_poly(a.ravel().tolist())

def mul(f, g, crop=None):
    Mx, Nx = f.Mx + g.Mx, f.Nx + g.Nx
    W = 2 * Nx + 1
    pr = _topoly(f, W) * _topoly(g, W)
    co = pr.coeffs()
    L = (2 * Mx + 1) * W
    co = [int(v) for v in co] + [0] * (L - len(co))
    G = np.array(co, dtype=object).reshape(2 * Mx + 1, W)
    if crop is not None:
        Mc, Nc = crop
        Mc = min(Mc, Mx); Nc = min(Nc, Nx)
        G = G[Mx - Mc:Mx + Mc + 1, Nx - Nc:Nx + Nc + 1]
    if (f.ss & g.ss) ^ (f.st & g.st):
        G = -G
    return EF(G, f.ss ^ g.ss, f.st ^ g.st, f.S + g.S)

def dx(f):
    m = np.arange(-f.Mx, f.Mx + 1).astype(object)
    return EF(f.G * (m if f.ss == 1 else -m)[:, None], f.ss ^ 1, f.st, f.S)

def dt(f):
    n = np.arange(-f.Nx, f.Nx + 1).astype(object)
    return EF(f.G * (n if f.st == 1 else -n)[None, :], f.ss, f.st ^ 1, f.S)

def pad(f, Mx, Nx):
    if f.Mx == Mx and f.Nx == Nx:
        return f.G
    G = np.zeros((2 * Mx + 1, 2 * Nx + 1), dtype=object); G[:] = 0
    G[Mx - f.Mx:Mx + f.Mx + 1, Nx - f.Nx:Nx + f.Nx + 1] = f.G
    return G

def lin(*terms):
    """exact linear combination sum c_i f_i, c_i = Fraction with power-of-two denominator (or int)."""
    Mx = max(f.Mx for c, f in terms); Nx = max(f.Nx for c, f in terms)
    par = (terms[0][1].ss, terms[0][1].st)
    Smax = 0; cs = []
    for c, f in terms:
        if not ((f.ss, f.st) == par):
            raise RuntimeError('check failed: (f.ss, f.st) == par')
        c = Fraction(c); den = c.denominator
        e = den.bit_length() - 1
        if not (den == 1 << e):
            raise RuntimeError('check failed: den == 1 << e')
        cs.append((c.numerator, f.S + e, f)); Smax = max(Smax, f.S + e)
    G = None
    for num, S, f in cs:
        t = pad(f, Mx, Nx) * (num << (Smax - S))
        G = t if G is None else G + t
    return EF(G, par[0], par[1], Smax)

def scal(f, c):
    return lin((c, f))

def mean(f):
    """exact mean value (0,0 coefficient); zero unless both parities even."""
    if f.ss or f.st:
        return Fraction(0)
    return Fraction(int(f.G[f.Mx, f.Nx]), 1 << f.S)

def wiener(f, sig=None, rho=None):
    """exact |f|_1 = sum |fhat|; if rho given, only frequencies with m^2 + sig n^2 > rho^2."""
    G = f.G
    if rho is None:
        return Fraction(int(sum(abs(int(v)) for v in G.ravel())), 1 << f.S)
    sig = Fraction(sig); r2 = Fraction(rho) ** 2
    tot = 0
    for i in range(G.shape[0]):
        m = i - f.Mx
        for j in range(G.shape[1]):
            n = j - f.Nx
            v = int(G[i, j])
            if v and m * m + sig * n * n > r2:
                tot += abs(v)
    return Fraction(tot, 1 << f.S)
