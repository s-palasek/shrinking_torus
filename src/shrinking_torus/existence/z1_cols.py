"""z1_cols.py: exact weighted column sums for Z1 (eq:columns), one slice of the columns.

Columns: the block columns i in K (K order; rows i' not in K) followed by the shell columns Theta < theta_i <= Theta + rho0
(rows: all i' with theta_i' <= 3 Theta + rho0, which contain every row with D_i'i != 0 since M_p is supported in
theta_l <= 2 Theta).  This job handles the columns j with j % njobs == jobidx.
Row weights on the integer grid 2^-Fb (exact upper bounds of beta_i'):
  i' not in K: B = ceil(|e|_1 2^(Fb+L) / s),  s = isqrt(floor(theta^2 4^L)) (so s 2^-L <= theta),
  i' in K:     B = ceil(alpha_i' |e|_1 2^Fb),  alpha_i' an exact rational upper bound.
Entries: |D_i'i| <= U 2^-(G+4) with U from kernel_int.absceil.  Output per column: the exact integer
  SUM_j = sum_i' B_i' U_i'j = outH 2^62 + outL,   so that   sum_i' beta_i' |D_i'j| <= SUM_j 2^-(Fb+G+4).
usage: z1_cols.py ubar.json prep_prefix alpha_spec rho0 njobs jobidx out_prefix   (jobidx = ARRAY: SLURM_ARRAY_TASK_ID)
alpha_spec: 'exact:<pickle with key alpha (list of Fractions, K order)>' or 'float:<npz with float array alpha>'
(the latter: binary64 values taken as exact rationals; PROVISIONAL, for tests only).  For 'exact:' the keys stored in the
pickle must equal the K order used here (asserted)."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time, pickle, hashlib
from fractions import Fraction
import numpy as np
import kernel_int as ki
from z1_lib import ThetaSetExact, sigma_from_hex, theta_lo_num, ceil_div, provenance, records, PROVENANCE_README

import os
FB = 40; LTH = 40
T0 = time.time()
def tic(m): print(m, round(time.time() - T0, 1), flush=True)


def load_alpha(kind, apath, nK, keys=None):
    """alpha (list of Fractions in K order).  For 'exact', the pickle's keys must equal `keys` (the K order of the caller)."""
    if kind == 'exact':
        d = pickle.load(open(apath, 'rb'))
        if not (keys is not None and [tuple(k) for k in d['keys']] == list(keys)):
            raise RuntimeError('alpha pickle is not in the K order')
        al = [Fraction(v) for v in d['alpha']]
    elif kind == 'float':
        al = [Fraction(float(v)) for v in np.load(apath)['alpha']]     # exact value of the stored binary64 numbers
    else:
        raise ValueError(kind)
    if not (len(al) == nK and all(v > 0 for v in al)):
        raise RuntimeError('alpha has the wrong length or a nonpositive entry')
    return al


def row_weights(R, K, alpha, sig):
    """exact integer weights B (grid 2^-FB) for all rows of R, and the mask of rows in K."""
    posK = {k: i for i, k in enumerate(K.keys())}
    keys = R.keys(); e1 = R.e1(); rp = R.p_all(); rn = R.n_all()
    B = np.zeros(len(keys), np.int64); inK = np.zeros(len(keys), bool)
    for i, k in enumerate(keys):
        e = int(e1[i])
        if k in posK:
            inK[i] = True
            a = alpha[posK[k]] * e * (1 << FB)
            b = ceil_div(a.numerator, a.denominator)
        else:
            s = theta_lo_num(int(rp[i]), int(rn[i]), sig, LTH)
            b = ceil_div(e << (FB + LTH), s)
        if not 0 < b <= ki.M62:
            raise RuntimeError('row weight out of range')
        B[i] = b
    return B, inK


if __name__ == '__main__':
    ub, pp, aspec, rho0, njobs, jobidx, outp = sys.argv[1:8]
    if jobidx == 'ARRAY':                    # slurm array wrapper: slice index from the environment
        jobidx = os.environ['SLURM_ARRAY_TASK_ID']
    rho0 = int(rho0); njobs = int(njobs); jobidx = int(jobidx)
    kind, apath = aspec.split(':', 1)
    PROV = provenance([ub, pp + '_As.npz', apath])
    U_ = json.load(open(ub)); Th = U_['Theta']; sig = sigma_from_hex(U_['sigma_bar_hex'])
    grid = ki.load_grid(pp + '_As.npz'); G = grid['G']
    K = ThetaSetExact(sig, Th)
    R = ThetaSetExact(sig, 3 * Th + rho0)
    Sh = ThetaSetExact(sig, Th + rho0, lo=Th)
    if not (2 * K.M <= grid['PB'] and 2 * K.N <= grid['NB']):
        raise RuntimeError('grid too small for the band of K')
    alpha = load_alpha(kind, apath, K.nX, K.keys())
    B, inK = row_weights(R, K, alpha, sig)
    assert int(inK.sum()) == K.nX
    Bout = B.copy(); Bout[inK] = 0
    bsha = hashlib.sha256(B.tobytes()).hexdigest()
    tic('rows %d, weights done' % len(B))
    rows_off, rows_nmin, rows_cnt, Pmax = ki.build_rows(R)
    ct = np.concatenate([K.types(), Sh.types()]); cp = np.concatenate([K.p_all(), Sh.p_all()]); cn = np.concatenate([K.n_all(), Sh.n_all()])
    nK = K.nX
    idx = np.arange(jobidx, len(ct), njobs, dtype=np.int64)
    ib = idx[idx < nK]; ish = idx[idx >= nK]
    ki._check_cols(cp, cn)
    PBand, NBand = 2 * K.M, 2 * K.N
    H = np.zeros(len(idx), np.int64); L = np.zeros(len(idx), np.int64); E = np.zeros(len(idx), np.int64)
    for sub, Buse in ((idx < nK, Bout), (idx >= nK, B)):
        jj = idx[sub]
        if jj.size == 0: continue
        h = np.zeros(jj.size, np.int64); l = np.zeros(jj.size, np.int64); e = np.zeros(jj.size, np.int64)
        ki.colsums_int(np.ascontiguousarray(ct[jj]), np.ascontiguousarray(cp[jj]), np.ascontiguousarray(cn[jj]),
                       rows_off, rows_nmin, rows_cnt, Pmax, Buse, PBand, NBand, G, grid['Ahi'], grid['Alo'], grid['AE'],
                       h, l, e, ki.PS, ki.PT)
        H[sub] = h; L[sub] = l; E[sub] = e
        tic('columns %d done' % jj.size)
    if int(np.abs(E).max(initial=0)) != 0:
        raise RuntimeError('overflow guard of kernel_int.colsums_int violated')
    np.savez(outp + '_%03d.npz' % jobidx, col=idx, H=H, L=L, err=E, G=G, FB=FB, LTH=LTH, rho0=rho0, njobs=njobs, jobidx=jobidx,
             nK=nK, nShell=Sh.nX, nRows=len(B), B_sha256=bsha, alpha_kind=kind,
             readme=np.array('z1_cols.py slice: for column index col (0..nK-1: block columns in K order, rows outside K; '
                             'nK..: shell columns in shell order, all rows), sum_i beta_i |D_ij| <= (H*2^62 + L) * 2^-(FB+G+4) '
                             '(exact integers). err must be 0. B_sha256 identifies the row weights.'))
    json.dump(dict(readme='z1_cols.py slice provenance.' + PROVENANCE_README, jobidx=jobidx, njobs=njobs, columns=int(idx.size),
                   alpha_kind=kind, seconds=time.time() - T0, output_files=records([outp + '_%03d.npz' % jobidx]), **PROV),
              open(outp + '_%03d.json' % jobidx, 'w'), indent=1)
    tic('done')
