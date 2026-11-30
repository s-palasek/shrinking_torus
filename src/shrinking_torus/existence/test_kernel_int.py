"""test_kernel_int.py: verification of prep_as.py and kernel_int.py.
 (a) the grid: for EVERY coefficient, |As_num 2^(2G) - (As_hi 2^G + As_lo) 2^S| <= 2^(S-1) and As_E = [not exact] (exact);
 (b) the exact multipliers are recomputed independently from Ubar (formulas of eq:M)
     and compared with As_num / 2^S for EVERY coefficient (exact);
 (c) for selected columns e_j, D e_j = M0 e_j + M1 (e_j)_x + M2 (e_j)_t is computed EXACTLY by integer convolution and
     compared with kernel_int on every row with theta <= 3 Theta + rho0 in the band: |exact - Dnum 2^-(2G+4)| <= W 2^-(2G+5);
     moreover every nonzero coefficient of D e_j is verified to belong to such a row (completeness) and to the class C_G;
 (d) the integer helpers mul128, absceil, round_grid against Python integers on random and extreme inputs;
 (e) optional, only with the earlier floating-point pipeline (not part of this package): ThetaSetExact against its
     ThetaSet, and a NON-rigorous float cross-check against its kernel (old binary64 As) within its radius cR*S.
usage: test_kernel_int.py ubar.json prep_prefix OLD_S2|- OLD_DIR|- out.json [full] [rho0=R] [col indices, e.g. 0,1,2]
With OLD_S2 = OLD_DIR = '-' the checks (e) are skipped.  The test columns are the published list COLS if Theta = 250, and
otherwise (or with the option auto) columns taken from K and the shell at fixed relative positions (first, last, middle,
largest p, largest n).  rho0 = Theta_0 (default 200) must be the value used by prep_as.py."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, time, importlib.util, random, tempfile
os.environ['NUMBA_CACHE_DIR'] = tempfile.mkdtemp(prefix='z1test_numba_')     # private cache (the old kernel is loaded dynamically)
from fractions import Fraction
import numpy as np
sys.dont_write_bytecode = True
import z1_trigexact as ex
import kernel_int as ki
from z1_lib import ThetaSetExact, sigma_from_hex, provenance, PROVENANCE_README, check
import pickle

T0 = time.time()
def tic(m): print(m, round(time.time() - T0, 1), flush=True)
ub, pp, olds2, olddir, outj = sys.argv[1:6]
COLS = [(0, 1, 0), (0, 2, 5), (0, 5, 0), (1, 3, 1), (1, 0, 7), (0, 124, 100), (1, 150, 120), (0, 250, 0), (0, 251, 3),
        (1, 0, 233), (0, 200, 120), (1, 252, 30), (0, 449, 0), (1, 0, 418), (1, 3, 233), (0, 445, 50)]
opts = sys.argv[6:]
full = 'full' in opts                     # run the full checks (a), (b) over all coefficients
old = olds2 != '-'
rho0 = 200
for o in opts:
    if o.startswith('rho0='):
        rho0 = int(o[5:])
cl = [o for o in opts if o not in ('full', 'auto') and not o.startswith('rho0=')]
PROV = provenance([ub, pp + '_As.npz', pp + '_exact.pkl'] + ([olds2] if old else []))
U_ = json.load(open(ub)); Th = U_['Theta']; sig = sigma_from_hex(U_['sigma_bar_hex'])
if Th != 250 or 'auto' in opts:
    def picks(S):
        ks = S.keys(); n_ = len(ks)
        idx = {0, n_ - 1, n_ // 2, n_ // 3, max(range(n_), key=lambda i: ks[i][1]), max(range(n_), key=lambda i: ks[i][2])}
        return [(0 if ks[i][0] == 'z' else 1, ks[i][1], ks[i][2]) for i in sorted(idx)]
    COLS = picks(ThetaSetExact(sig, Th)) + picks(ThetaSetExact(sig, Th + rho0, lo=Th))
sel = [int(s) for s in cl[0].split(',')] if cl else list(range(len(COLS)))
grid = ki.load_grid(pp + '_As.npz'); G = grid['G']
exd = pickle.load(open(pp + '_exact.pkl', 'rb'))
res = dict(G=G, checks=[])
# ---------------- (d) integer helpers
rng = random.Random(1)
for _ in range(20000):
    a = rng.randrange(0, 1 << 62) if rng.random() < .7 else (1 << 62) - 1 - rng.randrange(0, 1000)
    b = rng.randrange(0, 1 << 62) if rng.random() < .7 else rng.randrange(0, 1 << rng.randrange(1, 62))
    H, L = ki.mul128(np.int64(a), np.int64(b))
    assert int(H) * (1 << 62) + int(L) == a * b and 0 <= int(L) < (1 << 62)
for _ in range(20000):
    dh = rng.randrange(-(1 << 61), 1 << 61); dl = rng.randrange(-(1 << 58), 1 << 58); ww = rng.choice([0, 1, rng.randrange(0, 1 << 19)])
    u = int(ki.absceil(np.int64(dh), np.int64(dl), np.int64(ww), G))
    dn = dh * (1 << G) + dl
    assert Fraction(abs(dn), 1 << (2 * G + 4)) + Fraction(ww, 1 << (2 * G + 5)) <= Fraction(u, 1 << (G + 4))
    assert u <= -(-abs(dn) // (1 << G)) + 1
Dh = np.array([[rng.randrange(-(1 << 61), 1 << 61) for _ in range(50)] for _ in range(40)], dtype=np.int64)
Dl = np.array([[rng.randrange(-(1 << 58), 1 << 58) for _ in range(50)] for _ in range(40)], dtype=np.int64)
Wt = np.array([[rng.randrange(0, 1 << 19) for _ in range(50)] for _ in range(40)], dtype=np.int64)
for F in (G + 4, G, 30, 2 * G + 4 - 61):
    Dr = ki.round_grid(Dh, Dl, Wt, G, F)
    s = 2 * G + 4 - F
    for i in range(40):
        for j in range(50):
            dn = int(Dh[i, j]) * (1 << G) + int(Dl[i, j])
            assert int(Dr[i, j]) == (2 * dn + (1 << s)) // (1 << (s + 1))
            assert abs(Fraction(dn, 1 << (2 * G + 4)) - Fraction(int(Dr[i, j]), 1 << F)) + Fraction(int(Wt[i, j]), 1 << (2 * G + 5)) <= Fraction(1, 1 << F)
res['checks'].append(check('int_helpers', 'eq:columns', 'mul128, absceil, round_grid exact on 40000+ random/extreme inputs', 'ok', True))
tic('(d) integer helpers ok')
# ---------------- (e) index sets (only with the earlier pipeline)
if old:
    spec = importlib.util.spec_from_file_location('old_common', olddir + '/common.py'); oc = importlib.util.module_from_spec(spec); spec.loader.exec_module(oc)
    for hi, lo in ((Th, None), (3 * Th, None), (Th + rho0, Th), (3 * Th + rho0, None)):
        A_ = ThetaSetExact(sig, hi, lo); B_ = oc.ThetaSet(sig, hi, lo)
        assert A_.keys() == B_.keys(), (hi, lo)
    res['checks'].append(check('index_sets', 'eq:columns', 'ThetaSetExact == old ThetaSet for K, theta<=3Theta, shell, rows<=3Theta+Theta_0', 'equal', True))
    tic('(e) index sets equal')
# ---------------- (a) grid vs exact numerators
if full:
    nbad = 0
    for t in range(27):
        num = exd['As_num'][t]; S = exd['As_S'][t]
        Ahi = grid['Ahi'][t]; Alo = grid['Alo'][t]; AE = grid['AE'][t]
        for P in range(num.shape[0]):
            for Q in range(num.shape[1]):
                v = int(num[P, Q]) << (2 * G); a2 = (int(Ahi[P, Q]) << G) + int(Alo[P, Q])
                r = v - (a2 << S)
                if not (2 * abs(r) <= (1 << S) and int(AE[P, Q]) == (1 if r != 0 else 0)):
                    nbad += 1
    assert nbad == 0
    res['checks'].append(check('grid_rounding', 'eq:M', '|As - (hi 2^G + lo) 2^-2G| <= E 2^-(2G+1) for all coefficients', '0 violations', nbad == 0))
    tic('(a) grid verified for all coefficients')
# ---------------- (b) independent multipliers
K = ThetaSetExact(sig, Th)
zc = {(p, n): Fraction(float.fromhex(h)) for p, n, h in U_['z']}; wc = {(p, n): Fraction(float.fromhex(h)) for p, n, h in U_['w']}
SA = max(v.denominator.bit_length() - 1 for v in list(zc.values()) + list(wc.values()))
Mx, Nx = K.M, K.N; PAR = [(0, 0), (1, 0), (0, 1)]
A = [np.zeros((Mx + 1, Nx + 1), dtype=object) for _ in range(3)]
for a in A: a[:] = 0
for (p, n), v in zc.items():
    A[0][p, n] = int(v * (1 << SA)); A[1][p, n] = A[0][p, n] * (1 if p % 3 == 1 else -1)
for (p, n), v in wc.items():
    A[2][p, n] = int(v * (1 << SA))
X = [ex.from_coef(A[k], *PAR[k], SA) for k in range(3)]; Xx = [ex.dx(f) for f in X]; Xt = [ex.dt(f) for f in X]
Aa = ex.lin(*[(1, ex.mul(X[l], Xx[l])) for l in range(3)]); Bb = ex.lin(*[(1, ex.mul(X[l], Xt[l])) for l in range(3)])
Cc = ex.lin(*[(1, ex.mul(Xx[l], Xx[l])) for l in range(3)]); Dd = ex.lin(*[(1, ex.mul(Xt[l], Xt[l])) for l in range(3)])
M = {}
for a_ in range(3):
    for b_ in range(3):
        t0 = [(Fraction(1, 2), ex.mul(Xx[a_], Xx[b_])), (sig / 2, ex.mul(Xt[a_], Xt[b_]))]
        if a_ == b_: t0 += [(Fraction(-1, 4), Cc), (-sig / 4, Dd)]
        M[0, a_, b_] = ex.lin(*t0)
        t1 = [(Fraction(1, 2), ex.mul(Xx[a_], X[b_])), (Fraction(-1, 2), ex.mul(Xx[b_], X[a_]))]
        if a_ == b_: t1 += [(Fraction(1, 2), Aa)]
        M[1, a_, b_] = ex.lin(*t1)
        t2 = [(sig / 2, ex.mul(Xt[a_], X[b_])), (-sig / 2, ex.mul(Xt[b_], X[a_]))]
        if a_ == b_: t2 += [(sig / 2, Bb)]
        M[2, a_, b_] = ex.lin(*t2)
tic('multipliers recomputed')
if full:
    nbad = 0
    for t, (k, l, dk) in enumerate([(k, l, dk) for k in range(3) for l in range(3) for dk in range(3)]):
        f = M[dk, k, l]; num = exd['As_num'][t]; S = exd['As_S'][t]
        for P in range(num.shape[0]):
            for Q in range(num.shape[1]):
                if ex.coef_fraction(f, P, Q) != Fraction(int(num[P, Q]), 1 << S):
                    nbad += 1
    res['checks'].append(check('multipliers_independent', 'eq:M', 'As_num/2^S == independently recomputed coefficients', '%d mismatches' % nbad, nbad == 0))
    assert nbad == 0
    tic('(b) exact multiplier arrays agree with an independent recomputation')
# ---------------- (c) columns
R = ThetaSetExact(sig, 3 * Th + rho0)
rowpos = {k: i for i, k in enumerate(R.keys())}
rt = R.types(); rp = R.p_all(); rn = R.n_all()
if old:
    specK = importlib.util.spec_from_file_location('old_kernel', olddir + '/kernel.py'); ok_ = importlib.util.module_from_spec(specK); specK.loader.exec_module(ok_)
    oar = np.load(olds2); oAs = np.ascontiguousarray(oar['As']); oAsabs = np.abs(oAs)
    cR = (oc.gamma(256) + 2 * oc.U) * oc.INFL
cols_out = []
for ci in sel:
    ct, pj, nj = COLS[ci]
    if ct == 0:
        a0 = np.zeros((pj + 1, nj + 1), dtype=object); a0[:] = 0; a0[pj, nj] = 1
        a1 = a0.copy(); a1[pj, nj] = 1 if pj % 3 == 1 else -1
        comps = [ex.from_coef(a0, 0, 0, 0), ex.from_coef(a1, 1, 0, 0), None]
    else:
        a2 = np.zeros((pj + 1, nj + 1), dtype=object); a2[:] = 0; a2[pj, nj] = 1
        comps = [None, None, ex.from_coef(a2, 0, 1, 0)]
    De = []
    for a_ in range(3):
        terms = []
        for b_ in range(3):
            if comps[b_] is None: continue
            e = comps[b_]
            for dk, de in ((0, e), (1, ex.dx(e)), (2, ex.dt(e))):
                if all(int(v) == 0 for v in de.G.ravel()): continue
                terms.append((1, ex.mul(M[dk, a_, b_], de)))
        De.append(ex.lin(*terms))
    # completeness and class: every nonzero coefficient (P,Q >= 0) of D e_j is a row of R in the band
    nnz = 0
    for comp in range(3):
        F = De[comp]
        for P in range(F.Mx + 1):
            for Q in range(F.Nx + 1):
                v = ex.coef_fraction(F, P, Q)
                if v == 0: continue
                nnz += 1
                if comp < 2:
                    key = ('z', P, Q)
                    assert P % 3 != 0 and key in rowpos, (comp, P, Q)
                    e2 = ex.coef_fraction(De[1], P, Q) if comp == 0 else None
                    if comp == 0: assert e2 == (1 if P % 3 == 1 else -1) * v
                else:
                    key = ('w', P, Q)
                    assert P % 3 == 0 and Q >= 1 and key in rowpos, (comp, P, Q)
                assert abs(P - pj) <= 2 * Mx and abs(Q - nj) <= 2 * Nx
    band = np.nonzero((np.abs(rp - pj) <= 2 * Mx) & (np.abs(rn - nj) <= 2 * Nx))[0]
    Dhi, Dlo, Wm = ki.dense_block_int(rt[band], rp[band], rn[band], np.array([ct]), np.array([pj]), np.array([nj]), grid)
    worst = Fraction(0); nfail = 0; fworst = 0.0; maxabs = Fraction(0); nnz_rows = 0
    den = 1 << (2 * G + 4)
    for r_, i in enumerate(band.tolist()):
        typ, p, n = int(rt[i]), int(rp[i]), int(rn[i])
        exv = ex.coef_fraction(De[0], p, n) if typ == 0 else ex.coef_fraction(De[2], p, n)
        dn = int(Dhi[r_, 0]) * (1 << G) + int(Dlo[r_, 0]); w_ = int(Wm[r_, 0])
        err = abs(exv - Fraction(dn, den)); bnd = Fraction(w_, 2 * den)
        if err > bnd: nfail += 1
        if bnd > 0: worst = max(worst, err / bnd)
        elif err > 0: nfail += 1
        if exv != 0: nnz_rows += 1; maxabs = max(maxabs, abs(exv))
        if old and (r_ % 7 == 0 or exv != 0 and r_ % 3 == 0):      # float cross-check on a subsample (non-rigorous)
            mid, ab = ok_.entry(typ, p, n, ct, pj, nj, oAs, oAsabs, ok_.PS, ok_.PT)
            fr = abs(float(Fraction(dn, den)) - mid) / (cR * ab + w_ / (2.0 * den) + 2.0 ** -1000)
            fworst = max(fworst, fr)
    o = dict(col=[ct, pj, nj], theta2=str(pj * pj + sig * nj * nj), rows_band=int(band.size), nonzero_rows=nnz_rows,
             nonzero_coefficients_all_components=nnz, max_abs_entry=float(maxabs), exact_failures=nfail,
             max_err_over_bound=float(worst), float_kernel_dev_over_radius=fworst if old else None, ok=nfail == 0)
    cols_out.append(o)
    print(o, round(time.time() - T0, 1), flush=True)
allok = all(o['ok'] for o in cols_out)
res['checks'].append(check('kernel_exact_columns', 'eq:columns', '|D_exact - Dnum 2^-(2G+4)| <= W 2^-(2G+5) on all band rows of the test columns',
                           '%d columns, %d failures' % (len(cols_out), sum(o['exact_failures'] for o in cols_out)), allok))
res.update(readme='test_kernel_int.py: exact verification of the grid (a), of the exact multipliers (b), of kernel_int against exact '
           'convolutions on test columns (c), of the integer helpers (d) and of the index sets (e); float_kernel_dev_over_radius is a '
           'NON-rigorous comparison with the old binary64 kernel: max |D_int - mid| / (cR*S + W 2^-(2G+5) + 2^-1000), should be <= 1 '
           '(the integer grid has absolute resolution 2^-(2G+4), the float kernel relative accuracy).' + PROVENANCE_README,
           columns=cols_out, all_ok=allok and all(c['pass'] for c in res['checks']), seconds=time.time() - T0, **PROV)
json.dump(res, open(outj, 'w'), indent=1)
tic('done all_ok=%s' % res['all_ok'])
