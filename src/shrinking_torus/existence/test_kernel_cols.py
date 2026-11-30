"""test_kernel_cols.py: end-to-end check of kernel_int.colsums_int.  For selected block and shell columns the exact
column sum sum_i B_i U_ij is recomputed in Python integers from dense_block_int over ALL rows (no band restriction), with
U = ceil(|Dhi 2^G + Dlo| / 2^G) + [W > 0] evaluated in Python, and compared with colsums_int (H 2^62 + L).
usage: test_kernel_cols.py ubar.json prep_prefix alpha_spec out.json [rho0]      (rho0 = Theta_0, default 200)
The test columns are taken at fixed relative positions of K and of the shell (first, second, last, and two interior ones)."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time
import numpy as np
import kernel_int as ki
import z1_cols as zc
from z1_lib import ThetaSetExact, sigma_from_hex, check, provenance, PROVENANCE_README

T0 = time.time()
ub, pp, aspec, outj = sys.argv[1:5]
rho0 = int(sys.argv[5]) if len(sys.argv) > 5 else 200
kind, apath = aspec.split(':', 1)
U_ = json.load(open(ub)); Th = U_['Theta']; sig = sigma_from_hex(U_['sigma_bar_hex'])
grid = ki.load_grid(pp + '_As.npz'); G = grid['G']
K = ThetaSetExact(sig, Th); R = ThetaSetExact(sig, 3 * Th + rho0); Sh = ThetaSetExact(sig, Th + rho0, lo=Th)
alpha = zc.load_alpha(kind, apath, K.nX, K.keys())
B, inK = zc.row_weights(R, K, alpha, sig); Bout = B.copy(); Bout[inK] = 0
rows_off, rows_nmin, rows_cnt, Pmax = ki.build_rows(R)
rt, rp, rn = R.types(), R.p_all(), R.n_all()
tests = [('block', K, 0), ('block', K, 1), ('block', K, K.nX - 1), ('block', K, (K.nX * 7) // 16), ('shell', Sh, 0),
         ('shell', Sh, Sh.nX // 20), ('shell', Sh, Sh.nX - 1), ('shell', Sh, (Sh.nX * 3) // 4)]
out = []
for kind_, S, j in tests:
    ct = S.types()[j:j + 1]; cp = S.p_all()[j:j + 1]; cn = S.n_all()[j:j + 1]
    Buse = Bout if kind_ == 'block' else B
    h = np.zeros(1, np.int64); l = np.zeros(1, np.int64); e = np.zeros(1, np.int64)
    ki.colsums_int(ct, cp, cn, rows_off, rows_nmin, rows_cnt, Pmax, Buse, 2 * K.M, 2 * K.N, G, grid['Ahi'], grid['Alo'], grid['AE'],
                   h, l, e, ki.PS, ki.PT)
    Dhi, Dlo, W = ki.dense_block_int(rt, rp, rn, ct, cp, cn, grid)
    tot = 0
    for i in np.nonzero(Buse)[0].tolist():
        dn = int(Dhi[i, 0]) * (1 << G) + int(Dlo[i, 0])
        u = -(-abs(dn) // (1 << G)) + (1 if int(W[i, 0]) > 0 else 0)
        tot += int(Buse[i]) * u
    got = int(h[0]) * (1 << 62) + int(l[0])
    out.append(dict(kind=kind_, col=[int(ct[0]), int(cp[0]), int(cn[0])], equal=(tot == got) and int(e[0]) == 0, value=str(got)))
    print(out[-1], round(time.time() - T0, 1), flush=True)
ok = all(o['equal'] for o in out)
json.dump(dict(readme='test_kernel_cols.py: colsums_int equals a Python-integer recomputation over all rows.' + PROVENANCE_README,
               columns=out, checks=[check('colsums_int', 'eq:columns', 'colsums_int == Python-int sum over all rows', '%d columns' % len(out), ok)],
               all_ok=ok, **provenance([ub, pp + '_As.npz', apath])), open(outj, 'w'), indent=1)
print('all_ok', ok)
