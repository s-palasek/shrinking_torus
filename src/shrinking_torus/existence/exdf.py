"""DF_K on a column-scaled integer grid with an entrywise error bound.  Library module.

DF_K is the (n x n) matrix, n = |K| + 1, rows = residual components [K..., eta], columns = unknowns [K..., sigma]:
   DF[l,c] = -D_lc - delta_lc theta_c^2      (l, c in K;  D = multiplier operator of eq:DF/eq:M, from kernel_int)
   DF[l,sigma] = G2K_l = (Xbar_tt - N2(Xbar))_l,   DF[eta,c] = deta_c,   DF[eta,sigma] = -<|Xbar_t|^2>   (exact, ex_step2).
For every column c we fix an integer T_c and an int64 column Dhat[:,c] with
   |DF[l,c] - Dhat[l,c] 2^-T_c|  <=  Wk[l,c] 2^-(2G+5) + 2^-(T_c+1)                                         (*)
where Wk is the integer error weight of kernel_int (Wk = 0 in the eta row and the sigma column).  Proof of (*):
kernel_int gives |D_lc - Dfull 2^-(2G+4)| <= Wk 2^-(2G+5), Dfull = Dhi 2^G + Dlo; Dhat is the nearest integer to the exact
rational 2^T_c (-Dfull 2^-(2G+4) - delta theta^2) (resp. to 2^T_c times the exact value in the eta row / sigma column).
T_c is chosen from an exact integer upper bound Bc >= max_l |DF[l,c]| 2^(G+4) as the largest T <= TMAX with
(Bc + 1) 2^T <= 2^(G+4) 2^61 (so |Dhat| <= 2^61, a small fmpz), and we assert T_c >= G + 4 (then the rounding below needs
only int64 shifts; overflow is excluded by explicit checks, which raise RuntimeError).
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import numpy as np
import numba as nb
from fractions import Fraction

LIM = 1 << 61
TMAX = 60


@nb.njit(parallel=True, cache=True)
def _colmax_hi(Dhi, out):
    for j in nb.prange(Dhi.shape[1]):
        m = 0
        for i in range(Dhi.shape[0]):
            v = Dhi[i, j]
            if v < 0:
                v = -v
            if v > m:
                m = v
        out[j] = m


@nb.njit(parallel=True, cache=True)
def _round_cols(Dhi, Dlo, G, a, out, bad):
    """out[i,j] = -round_half_up((Dhi 2^G + Dlo) 2^(a_j - G))  with  0 <= a_j < G:
       = -( (Dhi << a_j) + floor((Dlo + 2^(G-a_j-1)) / 2^(G-a_j)) ).
    Overflow guards: |Dhi| <= 2^(61-a_j) (so |Dhi << a_j| <= 2^61), |Dlo| < 2^61; sums stay below 2^62.  bad[j] = 1 if violated."""
    for j in nb.prange(Dhi.shape[1]):
        aj = a[j]; s = G - aj
        lim = np.int64(1) << (61 - aj)
        half = np.int64(1) << (s - 1)
        for i in range(Dhi.shape[0]):
            h = Dhi[i, j]; l = Dlo[i, j]
            if h > lim or -h > lim or l >= (np.int64(1) << 61) or -l >= (np.int64(1) << 61):
                bad[j] = 1
                continue
            out[i, j] = -((h << aj) + ((l + half) >> s))      # >> on int64 is floor division by 2^s


def round_half_up(fr):
    """nearest integer to the Fraction fr (ties up), exact."""
    fr = Fraction(fr)
    return (2 * fr.numerator + fr.denominator) // (2 * fr.denominator)


def build_columns(cols, K, grid, ki, s2x, T_min=None):
    """Dhat (n x C int64), T (C Python ints), Wk (n x C int64, zero in the eta row and sigma column) for the unknown indices
    cols (array of ints in [0, n), n-1 = sigma).
    K: dict with t (types), p, n, t2num (theta^2 * sd, Python ints), sd (power of two), nX.
    grid: kernel_int.load_grid(...).  ki: kernel_int module.  s2x: dict with exact Fractions G2K (len nX), deta (len nX),
    deta_sigma."""
    nX = K['nX']; n = nX + 1; G = grid['G']
    cols = np.asarray(cols, dtype=np.int64)
    kc = cols[cols < nX]; has_sig = bool(np.any(cols == nX))
    if not np.all(np.diff(cols) > 0):
        raise RuntimeError('columns not increasing')
    C = cols.size
    Dhat = np.zeros((n, C), dtype=np.int64); Wk = np.zeros((n, C), dtype=np.int64); T = [0] * C
    E = 1 << (G + 4)                       # grid of Dhi:  value ~ Dhi / 2^(G+4)
    if kc.size:
        Dhi, Dlo, W = ki.dense_block_int(K['t'], K['p'], K['n'], K['t'][kc], K['p'][kc], K['n'][kc], grid)
        assert Dhi.shape == (nX, kc.size)
        mh = np.zeros(kc.size, dtype=np.int64); _colmax_hi(Dhi, mh)
        a = np.zeros(kc.size, dtype=np.int64)
        for j, c in enumerate(kc.tolist()):
            # exact bound Bc >= max_l |DF[l,c]| * 2^(G+4):  |Dfull 2^-(2G+4)| <= (|Dhi| + 2^(59-G) + 1) 2^-(G+4)
            Bc = int(mh[j]) + (1 << max(59 - G, 0)) + 1 + ((K['t2num'][c] * E) // K['sd'] + 1)
            Bc = max(Bc, abs(Fraction(s2x['deta'][c])) * E)
            Bc = int(Bc) + 1
            Tc = TMAX
            while (Bc + 1) * (1 << Tc) > E * LIM:
                Tc -= 1
            if not (Tc >= G + 4 and Tc < 2 * G + 4):
                raise RuntimeError('T_c out of range: column %d, T_c %d' % (c, Tc))
            T[int(np.searchsorted(cols, c))] = Tc
            a[j] = Tc - (G + 4)
        Dr = np.zeros_like(Dhi); bad = np.zeros(kc.size, dtype=np.int64)
        _round_cols(Dhi, Dlo, G, a, Dr, bad)
        if bad.any():
            raise RuntimeError('overflow guard in _round_cols')
        pos = np.searchsorted(cols, kc)
        Dhat[:nX, pos] = Dr
        Wk[:nX, pos] = W
        # diagonal entries: exact rational, rounded once
        for j, c in enumerate(kc.tolist()):
            Tc = T[pos[j]]
            dfull = int(Dhi[c, j]) * (1 << G) + int(Dlo[c, j])
            val = Fraction(-dfull, 1 << (2 * G + 4)) - Fraction(K['t2num'][c], K['sd'])
            Dhat[c, pos[j]] = round_half_up(val * (1 << Tc))
            # eta row
            Dhat[nX, pos[j]] = round_half_up(Fraction(s2x['deta'][c]) * (1 << Tc))
        del Dhi, Dlo, W, Dr
    if has_sig:
        j = C - 1; assert cols[j] == nX
        vals = [Fraction(v) for v in s2x['G2K']] + [Fraction(s2x['deta_sigma'])]
        Bs = max(abs(v) for v in vals)
        Tc = TMAX
        while (Bs + 1) * (1 << Tc) > LIM:
            Tc -= 1
        T[j] = Tc
        Dhat[:, j] = np.array([round_half_up(v * (1 << Tc)) for v in vals], dtype=np.int64)
    if not int(np.abs(Dhat).max()) <= LIM:
        raise RuntimeError('|Dhat| > 2^61')
    return Dhat, T, Wk
