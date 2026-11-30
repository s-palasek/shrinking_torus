"""Integer kernels: exact matrix entries of the multiplier operator  D xi = M0 xi + M1 xi_x + M2 xi_t  in the
reduced basis, from the multiplier coefficients on the two-limb grid of prep_as.py.  No floating point anywhere.

Formula (integer port of the matrix-entry kernel of the earlier floating-point pipeline, which was checked there in exact
arithmetic; test_kernel_int.py checks this port against exact convolutions):
  D_ij = sum_{rc,cc,dk} sum_{a in {a1,a2}, b in {b1,b2}} (rf cf df w_a x_b) As[t, a, b],   t = (rc*3+cc)*3+dk,
with rf in {+-1,+-2} (W row: (1 if n_i=0 else 2) * (1 or eps_i)) or {2,4} (X3 row), cf in {1, eps_j}, df in {1, +-p_j, +-n_j},
w, x in {0, +-1/4, +-1/2} from the product-to-sum identities.  Hence c = 16 rf cf df w x = rf cf df (4w)(4x) is an INTEGER,
|c| <= 16 max(1, p_j, n_j), and every entry has at most 2*2*3*4 = 48 terms.
With As = (As_hi 2^G + As_lo) 2^-2G + delta, |delta| <= As_E 2^-(2G+1), define the integers
  Dhi = sum c As_hi,  Dlo = sum c As_lo,  W = sum |c| As_E   (sums over the terms with a <= PB, b <= NB).
Then EXACTLY
  | D_ij - (Dhi 2^G + Dlo) 2^-(2G+4) |  <=  W 2^-(2G+5).
Overflow: prep_as.py guarantees 48*16*512*(max|As_hi|+1) <= 2^61, |As_lo| <= 2^(G-1), 20 <= G <= 40; we require
max(p_j, n_j) <= 512 (checked).  Hence |Dhi| <= 2^61, |Dlo| <= 48*16*512*2^(G-1) < 2^59, W <= 48*16*512 < 2^19 <= 2^G.
Row/column type: 0 = W-mode (components 1,2), 1 = X3-mode (component 3).
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import numpy as np
import numba as nb

PS = np.array([0, 1, 0], dtype=np.int64)     # x-parity of X1, X2, X3 (0 = cos, 1 = sin)
PT = np.array([0, 0, 1], dtype=np.int64)     # t-parity
PCMAX = 512
CMAX = 48 * 16 * PCMAX
M62 = (1 << 62) - 1
M31 = (1 << 31) - 1
LIM61 = 1 << 61


def load_grid(path):
    """load prep_as.py's _As.npz and re-verify the overflow hypotheses exactly (integer arithmetic)."""
    z = np.load(path)
    Ahi = np.ascontiguousarray(z['As_hi'], dtype=np.int64); Alo = np.ascontiguousarray(z['As_lo'], dtype=np.int64)
    AE = np.ascontiguousarray(z['As_E'], dtype=np.int64)
    G = int(z['G'])
    if not 20 <= G <= 40:
        raise RuntimeError('grid parameter G out of range')
    hmax = int(np.abs(Ahi).max()); lmax = int(np.abs(Alo).max())
    if not (CMAX * (hmax + 1) <= LIM61 and lmax <= (1 << (G - 1))):
        raise RuntimeError('overflow hypothesis of the integer kernel violated by the grid')
    if not set(np.unique(AE).tolist()) <= {0, 1}:
        raise RuntimeError('error flags of the grid are not 0/1')
    return dict(Ahi=Ahi, Alo=Alo, AE=AE, G=G, PB=Ahi.shape[1] - 1, NB=Ahi.shape[2] - 1, hi_max=hmax, lo_max=lmax)


@nb.njit(cache=True, inline='always')
def _sw4(tau, taup, p, pp):
    """mean-value weights (times 4) of the product of a test factor T_tau(p .) and a trial factor T_taup(pp .) against the
    multiplier basis T_{tau^taup}(k .): returns (|k1|, 4w1, |k2|, 4w2) (integers), as kernel._sw (w = c*h)."""
    if tau == 0 and taup == 0:
        k1 = p - pp; s1 = 1; k2 = p + pp; s2 = 1
    elif tau == 1 and taup == 1:
        k1 = p - pp; s1 = 1; k2 = p + pp; s2 = -1
    elif tau == 1 and taup == 0:
        k1 = p + pp; s1 = 1; k2 = p - pp; s2 = 1
    else:
        k1 = p + pp; s1 = 1; k2 = p - pp; s2 = -1
    if (tau ^ taup) == 0:
        h1 = 2 if k1 == 0 else 1
        h2 = 2 if k2 == 0 else 1
    else:
        h1 = 1 if k1 > 0 else (-1 if k1 < 0 else 0)
        h2 = 1 if k2 > 0 else (-1 if k2 < 0 else 0)
    return abs(k1), s1 * h1, abs(k2), s2 * h2


@nb.njit(cache=True)
def entry_int(rtype, pi, ni, ctype, pj, nj, Ahi, Alo, AE, PS, PT):
    """(Dhi, Dlo, W) for row (rtype, pi, ni) and column (ctype, pj, nj); see the module docstring."""
    PBm = Ahi.shape[1] - 1; NBm = Ahi.shape[2] - 1
    dh = 0; dl = 0; ww = 0
    eps_i = 1 if pi % 3 == 1 else -1
    eps_j = 1 if pj % 3 == 1 else -1
    r0 = 0 if rtype == 0 else 2; r1 = 1 if rtype == 0 else 2
    c0 = 0 if ctype == 0 else 2; c1 = 1 if ctype == 0 else 2
    for rc in range(r0, r1 + 1):
        if rc < 2:
            rf = (1 if ni == 0 else 2) * (1 if rc == 0 else eps_i)
        else:
            rf = 4 if pi > 0 else 2
        ts = PS[rc]; tt = PT[rc]
        for cc in range(c0, c1 + 1):
            cf = 1 if cc != 1 else eps_j
            for dk in range(3):
                t = (rc * 3 + cc) * 3 + dk
                us = PS[cc]; ut = PT[cc]
                if dk == 1:
                    df = -pj if us == 0 else pj
                    us = us ^ 1
                elif dk == 2:
                    df = -nj if ut == 0 else nj
                    ut = ut ^ 1
                else:
                    df = 1
                if df == 0:
                    continue
                a1, w1, a2, w2 = _sw4(ts, us, pi, pj)
                b1, x1, b2, x2 = _sw4(tt, ut, ni, nj)
                f = rf * cf * df
                if a1 <= PBm:
                    if b1 <= NBm:
                        c = f * w1 * x1
                        dh += c * Ahi[t, a1, b1]; dl += c * Alo[t, a1, b1]; ww += abs(c) * AE[t, a1, b1]
                    if b2 <= NBm:
                        c = f * w1 * x2
                        dh += c * Ahi[t, a1, b2]; dl += c * Alo[t, a1, b2]; ww += abs(c) * AE[t, a1, b2]
                if a2 <= PBm:
                    if b1 <= NBm:
                        c = f * w2 * x1
                        dh += c * Ahi[t, a2, b1]; dl += c * Alo[t, a2, b1]; ww += abs(c) * AE[t, a2, b1]
                    if b2 <= NBm:
                        c = f * w2 * x2
                        dh += c * Ahi[t, a2, b2]; dl += c * Alo[t, a2, b2]; ww += abs(c) * AE[t, a2, b2]
    return dh, dl, ww


@nb.njit(parallel=True, cache=True)
def _dense_block(rt, rp, rn, ct, cp, cn, Ahi, Alo, AE, Dhi, Dlo, W, PS, PT):
    for j in nb.prange(ct.shape[0]):
        for i in range(rt.shape[0]):
            a, b, c = entry_int(rt[i], rp[i], rn[i], ct[j], cp[j], cn[j], Ahi, Alo, AE, PS, PT)
            Dhi[i, j] = a; Dlo[i, j] = b; W[i, j] = c


def _check_cols(cp, cn):
    if not (cp.dtype == np.int64 and cn.dtype == np.int64):
        raise RuntimeError('column indices must be int64')
    if not (cp.size == 0 or (int(cp.min()) >= 0 and int(cn.min()) >= 0 and max(int(cp.max()), int(cn.max())) <= PCMAX)):
        raise RuntimeError('column frequencies out of the range of the overflow bound (max(p, n) <= %d)' % PCMAX)


def dense_block_int(rt, rp, rn, ct, cp, cn, grid):
    """int64 arrays (Dhi, Dlo, W) of shape (len(rows), len(cols)):
    |D_true[i,j] - (Dhi 2^G + Dlo) 2^-(2G+4)| <= W 2^-(2G+5), with |Dhi| <= 2^61, |Dlo| < 2^59, 0 <= W < 2^19."""
    rt, rp, rn, ct, cp, cn = (np.ascontiguousarray(a, dtype=np.int64) for a in (rt, rp, rn, ct, cp, cn))
    _check_cols(cp, cn)
    Dhi = np.empty((rt.size, ct.size), np.int64); Dlo = np.empty_like(Dhi); W = np.empty_like(Dhi)
    _dense_block(rt, rp, rn, ct, cp, cn, grid['Ahi'], grid['Alo'], grid['AE'], Dhi, Dlo, W, PS, PT)
    return Dhi, Dlo, W


@nb.njit(parallel=True, cache=True)
def _round_grid(Dhi, Dlo, G, s, Dr):
    sh = s - G; half = 1 << (s - 1)
    for i in nb.prange(Dhi.shape[0]):
        for j in range(Dhi.shape[1]):
            T = Dlo[i, j] + half
            q = T >> G
            Dr[i, j] = (Dhi[i, j] + q) >> sh


def round_grid(Dhi, Dlo, W, G, F):
    """Dr = round((Dhi 2^G + Dlo) / 2^s), s = 2G+4-F (round half up, exact integer arithmetic); then
    |D_true - Dr 2^-F| <= 2^-(F+1) + W 2^-(2G+5) <= 2^-F   (checked: max W <= 2^(s-1)).  Requires G <= s <= 61."""
    s = 2 * G + 4 - F
    if not G <= s <= 61:
        raise RuntimeError('round_grid: shift out of range')
    if not int(W.max(initial=0)) <= (1 << (s - 1)):
        raise RuntimeError('round_grid: error weight too large')
    Dr = np.empty(Dhi.shape, np.int64)
    _round_grid(np.ascontiguousarray(Dhi), np.ascontiguousarray(Dlo), G, s, Dr)
    return Dr


@nb.njit(cache=True, inline='always')
def absceil(dh, dl, ww, G):
    """U >= 0 with |D_true| <= U 2^-(G+4):  U = ceil(|Dhi 2^G + Dlo| / 2^G) + [W > 0]  (valid since W/2 <= 2^G)."""
    q = dl >> G
    r = dl - (q << G)          # 0 <= r < 2^G
    h = dh + q
    if h >= 0:
        u = h + (1 if r > 0 else 0)
    else:
        u = -h
    if ww > 0:
        u += 1
    return u


@nb.njit(cache=True, inline='always')
def mul128(a, b):
    """exact a*b = H 2^62 + L, 0 <= L < 2^62, for 0 <= a, b < 2^62 (31-bit limbs, all partial products < 2^63)."""
    a1 = a >> 31; a0 = a & M31; b1 = b >> 31; b0 = b & M31
    p0 = a0 * b0
    mid = a1 * b0 + a0 * b1
    L = p0 + ((mid & M31) << 31)
    H = a1 * b1 + (mid >> 31) + (L >> 62)
    return H, L & M62


@nb.njit(parallel=True, cache=True)
def colsums_int(ct, cp, cn, rows_off, rows_nmin, rows_cnt, Pmax_rows, B, PBand, NBand, G, Ahi, Alo, AE, outH, outL, err, PS, PT):
    """outH[j] 2^62 + outL[j] = sum over rows i in the band of B[i] * U_ij (exact), U_ij from absceil.
    Rows: per type (0: W, 1: X3) and per p, global index rows_off[type,p] + (n - rows_nmin[type,p]).  Rows outside the band
    |p_i - p_j| <= PBand, |n_i - n_j| <= NBand give exactly zero entries.  err[j] != 0 flags a violated overflow guard."""
    for j in nb.prange(ct.shape[0]):
        pj = cp[j]; nj = cn[j]; H = 0; L = 0; e = 0
        for typ in range(2):
            plo = pj - PBand
            if plo < 0: plo = 0
            phi = pj + PBand
            if phi > Pmax_rows: phi = Pmax_rows
            for p in range(plo, phi + 1):
                cnt = rows_cnt[typ, p]
                if cnt == 0: continue
                n0 = rows_nmin[typ, p]
                nlo = nj - NBand
                if nlo < n0: nlo = n0
                nhi = nj + NBand
                if nhi > n0 + cnt - 1: nhi = n0 + cnt - 1
                for n in range(nlo, nhi + 1):
                    i = rows_off[typ, p] + (n - n0)
                    b = B[i]
                    if b == 0: continue
                    dh, dl, ww = entry_int(typ, p, n, ct[j], pj, nj, Ahi, Alo, AE, PS, PT)
                    u = absceil(dh, dl, ww, G)
                    if u == 0: continue
                    if u > M62 or b > M62 or b < 0:
                        e = 1
                        continue
                    h, l = mul128(b, u)
                    L += l
                    H += h + (L >> 62)
                    L = L & M62
                    if H > LIM61:
                        e = 2
        outH[j] = H; outL[j] = L; err[j] = e


def build_rows(R):
    """per-type, per-p contiguous row tables for colsums_int (R: z1_lib.ThetaSetExact)."""
    Pmax = R.M
    rows_off = np.zeros((2, Pmax + 1), np.int64); rows_nmin = np.zeros((2, Pmax + 1), np.int64); rows_cnt = np.zeros((2, Pmax + 1), np.int64)
    for typ, (pp, nn, base) in enumerate(((R.zp, R.zn, 0), (R.wp, R.wn, R.nz))):
        for i in range(len(pp)):
            p = pp[i]
            if rows_cnt[typ, p] == 0:
                rows_off[typ, p] = base + i; rows_nmin[typ, p] = nn[i]
            else:
                if nn[i] != rows_nmin[typ, p] + rows_cnt[typ, p]:       # contiguity in n
                    raise RuntimeError('rows are not contiguous in n')
            rows_cnt[typ, p] += 1
    return rows_off, rows_nmin, rows_cnt, Pmax
