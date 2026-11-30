"""Optional: compute a floating-point approximate inverse A_K of DF_K by LAPACK.  NOT part of the verification.

Any A_K is admissible (make_aprime.py rounds it to A' = diag(2^-S) Ahat, and only A' enters the proof), so a reader may use
this script instead of downloading the published Ahat.  DF_K is taken from the integer grid of exdf.py (Dhat 2^-T, converted
to binary64), LU-factorised with scipy/LAPACK, and A_K = DF^-1 is formed by solving against identity blocks.  The result is
deterministic only up to the BLAS/LAPACK build; the published A_K has sha256 e8d1751f...ea05 (computed by the earlier floating-point pipeline).
usage: make_ak_float.py --grid As.npz --s2 ex_s2.pkl --ubar ubar.json --out AK.npy"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, pickle, argparse, time
import numpy as np, scipy.linalg as sla
import exlin as L, exdf, kernel_int as ki

ap = argparse.ArgumentParser()
for a in ('--grid', '--s2', '--ubar', '--out'):
    ap.add_argument(a, required=True)
A_ = ap.parse_args()
T0 = time.time()
U_ = json.load(open(A_.ubar)); sig = L.sigma_from_hex(U_['sigma_bar_hex'])
s2 = pickle.load(open(A_.s2, 'rb'))
Ks = L.index_set(sig, U_['Theta']); p, nn, e = L.flat(Ks); nX = p.size; n = nX + 1
t2num, sd = L.theta2_num(p, nn, sig)
K = dict(t=np.concatenate([np.zeros(Ks['nz'], np.int64), np.ones(Ks['nw'], np.int64)]), p=p, n=nn, t2num=t2num, sd=sd, nX=nX)
grid = ki.load_grid(A_.grid)
s2x = dict(G2K=s2['G2K'], deta=s2['deta'], deta_sigma=s2['deta_sigma'])
DF = np.empty((n, n))
for c0 in range(0, n, 4096):
    cols = np.arange(c0, min(n, c0 + 4096))
    Dh, T, _ = exdf.build_columns(cols, K, grid, ki, s2x)
    DF[:, cols] = Dh.astype(np.float64) * np.ldexp(1.0, -np.array(T))[None, :]
    print('columns', c0, round(time.time() - T0, 1), flush=True)
lu = sla.lu_factor(DF, check_finite=False); del DF
AK = np.lib.format.open_memmap(A_.out, mode='w+', dtype=np.float64, shape=(n, n))
for j0 in range(0, n, 4096):
    m = min(4096, n - j0); E = np.zeros((n, m)); E[j0 + np.arange(m), np.arange(m)] = 1.0
    AK[:, j0:j0 + m] = sla.lu_solve(lu, E, check_finite=False)
AK.flush()
print('done', round(time.time() - T0, 1))
