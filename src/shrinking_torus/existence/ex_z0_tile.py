"""Exact Z0, one block of rows of A'.  Step script; library code in exlin.py, exdf.py, flintmat.py, kernel_int.py.

For the rows r in [r0, r1) of A' = diag(2^-S) Ahat and every unknown column c (all n columns, in blocks) this computes
EXACT integers from which the reduction step (ex_z0_reduce.py) bounds
    Z0 = max_c (1/omega_c) sum_r omega_r |(I - A' DF_K)_{rc}|                         (eq:Z0, eq:opnorm)
Error model.  DF_K = Dhat diag(2^-T) + Delta with |Delta_lc| <= Wk_lc 2^-(2G+5) + 2^-(T_c+1) (exdf.py).  Hence
    |I - A' DF_K| <= |Xh| + |A'| |Delta|,      Xh = I - A' Dhat diag(2^-T)  (computed exactly),
    sum_r omega_r (|A'||Delta|)_{rc} <= sum_l v_l Wk_lc 2^-(2G+5) + 2^-(T_c+1) ||v||_1,   v_l = sum_r omega_r |A'_rl|.
Exact pieces per task (g = weight grid bits, omega_r <= Wr 2^-g, Wr = |e_r| thetahi_r resp. ceil(vartheta 2^g)):
  * P = Ahat_I Dhat (FLINT fmpz_mat_mul), diagonal entries P_cc -= 2^(S_c+T_c), so |P_rc| = 2^(S_r+T_c) |Xh_rc|;
    q = floor(P_rc / 2^(k_r)), k_r = S_r + T0 - F + extra_r, so |Xh_rc| <= 2^(T0-F+extra_r-T_c) (|q_rc| + 1);
    colX_c = sum_r Wr 2^extra_r (|q_rc| + 1)  (FLINT product)  =>  sum_r omega_r |Xh_rc| <= colX_c 2^(T0-F-T_c-g).
  * V_I,l = sum_{r in I} Wr 2^(Smax-S_r) |Ahat_rl|  (FLINT product)  =>  v_l <= sum_I V_I,l 2^-(g+Smax).
  * EW_I,c = sum_{l in K} V_I,l Wk_lc  (FLINT product).
Provenance stored in the tile pickle (asserted by ex_z0_reduce.py): vartheta, the sha256 of S, of the grid, of ex_s2 and of
Ubar, and the sha256 of the int64 bytes of the rows [r0, r1) of Ahat (ex_alpha.py records the same hashes for every block
of 4096 rows together with the sha256 of the whole file), the versions of FLINT and python-flint, and the shape of the
FLINT self-test.  Before the computation the FLINT interface is tested at the shape of the products, R x n x cb (4096 x
45813 x 4096 in the published run; flintmat.selftest with sampled entries), and every product is checked by
flintmat.freivalds.
usage: ex_z0_tile.py --ahat F --S F --grid F --s2 F --ubar F --vartheta-hex H --task i --rows-per-task R --cb C --out PREFIX
       [--threads k] [--g 40] [--F 64] [--cbs i,j,...]"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, time, json, pickle, argparse, hashlib
from fractions import Fraction
import numpy as np
import exlin as L
import flintmat as fm
import exdf
import kernel_int as ki

T00 = time.time()
def tic(m): print(m, round(time.time() - T00, 1), flush=True)
ap = argparse.ArgumentParser()
for a in ('--ahat', '--S', '--grid', '--s2', '--ubar', '--vartheta-hex', '--out'):
    ap.add_argument(a, required=True)
ap.add_argument('--task', type=int, required=True); ap.add_argument('--rows-per-task', type=int, default=4096)
ap.add_argument('--cb', type=int, default=4096); ap.add_argument('--threads', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', '1')))
ap.add_argument('--g', type=int, default=40); ap.add_argument('--F', type=int, default=64)
ap.add_argument('--cbs', default=None, help='development: comma-separated list of column blocks (default: all)')
ap.add_argument('--check-rows', type=int, default=2, help='non-rigorous float cross-check on this many rows')
A_ = ap.parse_args()
fm.set_threads(A_.threads)
in_sha = {k: L.sha256_file(f) for k, f in (('S', A_.S), ('grid', A_.grid), ('s2', A_.s2), ('ubar', A_.ubar))}
g, F = A_.g, A_.F
U_ = json.load(open(A_.ubar)); sig = L.sigma_from_hex(U_['sigma_bar_hex'])
vth = L.sigma_from_hex(A_.vartheta_hex)          # exact dyadic (same parser)
s2 = pickle.load(open(A_.s2, 'rb'))
Ks = L.index_set(sig, U_['Theta']); p, nn, e = L.flat(Ks); nX = p.size; n = nX + 1
assert [('z', int(a), int(b)) for a, b in zip(Ks['zp'], Ks['zn'])] + [('w', int(a), int(b)) for a, b in zip(Ks['wp'], Ks['wn'])] == s2['K_keys']
t2num, sd = L.theta2_num(p, nn, sig)
K = dict(t=np.concatenate([np.zeros(Ks['nz'], np.int64), np.ones(Ks['nw'], np.int64)]), p=p, n=nn, t2num=t2num, sd=sd, nX=nX)
thlo, thhi = L.theta_grid(p, nn, sig, g)
Wrow = [int(a) * int(b) for a, b in zip(e, thhi)] + [L.ceil_div(vth.numerator << g, vth.denominator)]
grid = ki.load_grid(A_.grid); G = grid['G']; T0 = G + 4
s2x = dict(G2K=s2['G2K'], deta=s2['deta'], deta_sigma=s2['deta_sigma'])
S = np.load(A_.S); assert S.shape == (n,); Smax = int(S.max())
Ah = np.load(A_.ahat, mmap_mode='r'); assert Ah.shape == (n, n) and Ah.dtype == np.int64
r0 = A_.task * A_.rows_per_task; r1 = min(n, r0 + A_.rows_per_task); assert r0 < r1
# FLINT self-test at the shape of the products of this tile (rows_per_task x n x cb, capped at n), sampled entries
selftest_shape = [min(A_.rows_per_task, n), n, min(A_.cb, n)]
if not fm.selftest(r=selftest_shape[0], k=selftest_shape[1], c=selftest_shape[2], bits=(61, 61), samples=64):
    raise RuntimeError('FLINT self-test failed')
tic('FLINT self-test %d x %d x %d passed' % tuple(selftest_shape))
R = r1 - r0
AI = np.ascontiguousarray(Ah[r0:r1]); SI = S[r0:r1]
ahat_rows_sha256 = hashlib.sha256(AI.tobytes()).hexdigest()
tic('loaded rows %d..%d' % (r0, r1))
if not int(np.abs(AI).max()) <= fm.COEFF_MAX:
    raise RuntimeError('|Ahat| > COEFF_MAX')
MA = fm.from_int64(AI)
# ---- V_I
Mabs = fm.from_int64(np.abs(AI))
wv = fm.Mat(1, R)
for i in range(R):
    wv.set_big(0, i, Wrow[r0 + i] << (Smax - int(SI[i])))
MV = fm.mul(wv, Mabs); Mabs.free(); wv.free()
VI = [MV.get_int(0, l) for l in range(n)]; MV.free()
MVK = fm.Mat(1, nX)
for l in range(nX):
    MVK.set_big(0, l, VI[l])
tic('V_I done')
if not min(int(x) for x in SI) + T0 - F >= 0:
    raise RuntimeError('negative shift S_r + T0 - F')
kbase = SI.astype(np.int64) + T0 - F
colX = [None] * n; EW = [None] * nX; Tcol = [None] * n; extra_max = 0; blocks = []
xcheck = []
nb_ = (n + A_.cb - 1) // A_.cb
for b in (range(nb_) if A_.cbs is None else [int(x) for x in A_.cbs.split(',')]):
    c0 = b * A_.cb; c1 = min(n, c0 + A_.cb); cols = np.arange(c0, c1)
    Dhat, T, Wk = exdf.build_columns(cols, K, grid, ki, s2x)
    if not min(T) >= T0:
        raise RuntimeError('T_c < T0')
    t1 = time.time()
    MB = fm.from_int64(Dhat)
    P = fm.mul(MA, MB); MB.free()
    t2 = time.time()
    for c in range(max(c0, r0), min(c1, r1)):
        v = P.get_int(c - r0, c - c0) - (1 << (int(S[c]) + T[c - c0]))
        P.set_big(c - r0, c - c0, v)
    q, extra = P.fdiv_rows_to_int64(kbase, adapt=True); P.free()
    extra_max = max(extra_max, int(extra.max()))
    # non-rigorous cross-check of a few rows against floating point
    Df = Dhat.astype(np.float64) * np.ldexp(1.0, -np.array(T))[None, :] if A_.check_rows else None
    for i in range(min(A_.check_rows, R)):
        xf = -(AI[i].astype(np.float64) @ Df) * 2.0 ** (-int(SI[i]))
        for c in range(max(c0, r0), min(c1, r1)):
            if c - r0 == i:
                xf[c - c0] += 1.0
        xe = q[i].astype(np.float64) * np.ldexp(1.0, (int(kbase[i]) + int(extra[i]) - int(SI[i])) - np.array(T))
        xcheck.append(float(np.max(np.abs(np.abs(xe) - np.abs(xf)))))
    del Df
    Q1 = np.abs(q) + 1
    MQ = fm.from_int64(Q1); del q, Q1
    wq = fm.Mat(1, R)
    for i in range(R):
        wq.set_big(0, i, Wrow[r0 + i] << int(extra[i]))
    MX = fm.mul(wq, MQ); MQ.free(); wq.free()
    for j, c in enumerate(cols.tolist()):
        colX[c] = MX.get_int(0, j); Tcol[c] = T[j]
    MX.free()
    kc = cols[cols < nX]
    if kc.size:
        MW = fm.from_int64(Wk[:nX, :kc.size])
        ME = fm.mul(MVK, MW); MW.free()
        for j, c in enumerate(kc.tolist()):
            EW[c] = ME.get_int(0, j)
        ME.free()
    blocks.append(dict(c0=int(c0), c1=int(c1), Dhat_sha256=hashlib.sha256(Dhat.tobytes()).hexdigest(),
                       Wk_sha256=hashlib.sha256(Wk.tobytes()).hexdigest(), mul_seconds=round(t2 - t1, 1)))
    del Dhat, Wk
    tic('block %d (cols %d..%d) mul %.1f s' % (b, c0, c1, t2 - t1))
MA.free()
out = dict(readme='Partial exact Z0 data for rows [r0, r1) of A\' (ex_z0_tile.py; see its docstring for the exact '
           'meaning of colX, VI, EW, Tcol, g, F, T0, Smax). Python ints; None = column not computed (development runs). '
           'vartheta (exact), input_sha256 (S, grid, s2, ubar) and Ahat_rows_sha256 (sha256 of the int64 bytes of rows '
           '[r0, r1) of Ahat) identify the inputs; flint_versions and flint_selftest_shape (rows x inner x columns of the '
           'self-test run before the computation) are checked by ex_z0_reduce.py.',
           r0=r0, r1=r1, n=n, g=g, F=F, T0=T0, G=G, Smax=Smax, colX=colX, VI=VI, EW=EW, Tcol=Tcol, extra_max=extra_max,
           blocks=blocks, xcheck_max_abs=max(xcheck) if xcheck else None,
           vartheta=vth, vartheta_hex=A_.vartheta_hex, input_sha256=in_sha, Ahat_rows_sha256=ahat_rows_sha256,
           rows_per_task=A_.rows_per_task, cb=A_.cb, flint_versions=fm.FLINT_VERSIONS, flint_selftest_shape=selftest_shape)
pickle.dump(out, open(A_.out + '.pkl', 'wb'), protocol=4)
summ = dict(readme=out['readme'] + L.PROVENANCE_README, task=A_.task, r0=r0, r1=r1, g=g, F=F, T0=T0, G=G, Smax=Smax,
            extra_max=extra_max, blocks=blocks, nonrigorous_float_crosscheck_max_abs_diff=out['xcheck_max_abs'],
            vartheta_hex=A_.vartheta_hex, Ahat_rows_sha256=ahat_rows_sha256, flint_selftest_shape=selftest_shape,
            threads=A_.threads, seconds=round(time.time() - T00, 1))
summ.update(**L.provenance([A_.S, A_.grid, A_.s2, A_.ubar], [A_.out + '.pkl']))
summ['input_files']['Ahat'] = dict(path=os.path.abspath(A_.ahat), rows=[r0, r1], rows_sha256=ahat_rows_sha256,
                                   note='sha256 of the int64 bytes of these rows; ex_alpha.py records the same block hashes and '
                                        'the sha256 of the whole file, and ex_z0_reduce.py asserts the equality')
L.dump_json(summ, A_.out + '.json')
tic('done')
