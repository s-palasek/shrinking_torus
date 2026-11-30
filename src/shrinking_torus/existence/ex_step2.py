"""Exact data at Ubar for Z0, alpha, Y0, Z2.  Formulas as in the exact step 2 of the earlier floating-point pipeline;
exact FLINT polynomial arithmetic from z1_trigexact.py (copy of rigorous/exact.py with a guard against python -O).  No rounding anywhere.

Computes exactly (all values Fractions with power-of-two denominators):
  * N(Ubar) on all reduced indices with theta <= 3 Theta (support verified exactly: N(Ubar) vanishes elsewhere; the residual
    is verified to lie in C_G), eta(Ubar) = <|Xbar_x|^2 - sigma |Xbar_t|^2>, mD = <|Xbar_t|^2>;
  * the sigma column of DF_K: G2K = coefficients of Xbar_tt - N2(Xbar) on K;
  * the eta row of DF_K: deta_i = 2<Xbar_x.(e_i)_x> - 2 sigma <Xbar_t.(e_i)_t> (closed form), deta_sigma = -mD;
  * b0 = |Xbar|_1, b1 = |Xbar_x|_1, b2 = |Xbar_t|_1.
usage: ex_step2.py ubar.json out_prefix      (writes out_prefix_s2.pkl and out_prefix_s2.json)"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time, pickle
from fractions import Fraction
import numpy as np
import z1_trigexact as ex
import exlin as L

T0 = time.time()
def tic(msg): print(msg, round(time.time() - T0, 1), flush=True)
ub, outp = sys.argv[1], sys.argv[2]
U_ = json.load(open(ub)); Th = U_['Theta']
sig = L.sigma_from_hex(U_['sigma_bar_hex'])
K = L.index_set(sig, Th)
assert K['nz'] == U_['nz'] and K['nw'] == U_['nw']
zc = {(p, n): Fraction(float.fromhex(h)) for p, n, h in U_['z']}
wc = {(p, n): Fraction(float.fromhex(h)) for p, n, h in U_['w']}
Kz = list(zip(K['zp'].tolist(), K['zn'].tolist())); Kw = list(zip(K['wp'].tolist(), K['wn'].tolist()))
assert set(zc) == set(Kz) and set(wc) == set(Kw)
SA = max([v.denominator.bit_length() - 1 for v in list(zc.values()) + list(wc.values())] + [0])
Mx = int(max(K['zp'].max(), K['wp'].max())); Nx = int(max(K['zn'].max(), K['wn'].max()))
PAR = [(0, 0), (1, 0), (0, 1)]
A = [np.zeros((Mx + 1, Nx + 1), dtype=object) for _ in range(3)]
for a in A: a[:] = 0
for (p, n), v in zc.items():
    iv = v * (1 << SA); assert iv.denominator == 1
    A[0][p, n] = int(iv); A[1][p, n] = int(iv) if p % 3 == 1 else -int(iv)
for (p, n), v in wc.items():
    iv = v * (1 << SA); assert iv.denominator == 1
    A[2][p, n] = int(iv)
X = [ex.from_coef(A[k], *PAR[k], SA) for k in range(3)]
Xx = [ex.dx(f) for f in X]; Xt = [ex.dt(f) for f in X]
Aa = ex.lin(*[(1, ex.mul(X[l], Xx[l])) for l in range(3)])
Bb = ex.lin(*[(1, ex.mul(X[l], Xt[l])) for l in range(3)])
Cc = ex.lin(*[(1, ex.mul(Xx[l], Xx[l])) for l in range(3)])
Dd = ex.lin(*[(1, ex.mul(Xt[l], Xt[l])) for l in range(3)])
eta = ex.mean(Cc) - sig * ex.mean(Dd)
mD = ex.mean(Dd)
N1 = [ex.lin((Fraction(1, 2), ex.mul(Aa, Xx[k])), (Fraction(-1, 4), ex.mul(Cc, X[k]))) for k in range(3)]
N2 = [ex.lin((Fraction(1, 2), ex.mul(Bb, Xt[k])), (Fraction(-1, 4), ex.mul(Dd, X[k]))) for k in range(3)]
Nf = [ex.lin((1, ex.dx(Xx[k])), (sig, ex.dt(Xt[k])), (-1, N1[k]), (-sig, N2[k])) for k in range(3)]
G2f = [ex.lin((1, ex.dt(Xt[k])), (-1, N2[k])) for k in range(3)]
tic('cubic terms')
for f in Nf + G2f:
    if not ex.check_symmetric(f):
        raise RuntimeError('N(Ubar) or G2 is not symmetric')
def check_class(F):
    """True iff the three components satisfy the parity and component relations of C_G (exact)."""
    G1, G2_, G3 = F[0], F[1], F[2]
    M_ = G1.Mx
    ok = True
    for p in range(0, M_ + 1):
        r1 = G1.G[M_ + p]; r2 = G2_.G[M_ + p]
        if p % 3 == 0:
            ok = ok and all(int(v) == 0 for v in r1) and all(int(v) == 0 for v in r2)
        else:
            e = 1 if p % 3 == 1 else -1
            ok = ok and all(int(a) * e * (1 << G2_.S) == int(b) * (1 << G1.S) for a, b in zip(r1, r2))
            if p <= G3.Mx:
                ok = ok and all(int(v) == 0 for v in G3.G[G3.Mx + p])
    return ok
class_ok = all([check_class(F) for F in (Nf, G2f)])
tic('symmetry class verified')
R3 = L.index_set(sig, 3 * Th)
def reduced(F, S):
    vz = [ex.coef_fraction(F[0], int(p), int(n)) for p, n in zip(S['zp'], S['zn'])]
    vw = [ex.coef_fraction(F[2], int(p), int(n)) for p, n in zip(S['wp'], S['wn'])]
    return vz + vw
Nred = reduced(Nf, R3)
# completeness: every nonzero Fourier coefficient of N(Ubar) has theta <= 3 Theta, and its reduced coefficients account
# for all of them (the W components are determined by component 1 and eps; component 3 by its (p,n), p,n >= 0)
cnt = 0
support_ok = True
R3_2 = Fraction(3 * Th) ** 2
for F in Nf:
    for i in range(F.G.shape[0]):
        m = i - F.Mx
        for j in range(F.G.shape[1]):
            if int(F.G[i, j]) != 0:
                n = j - F.Nx
                support_ok = support_ok and m * m + sig * n * n <= R3_2
                cnt += 1
tic('residual on theta <= 3 Theta, support verified')
G2K = reduced(G2f, K)
deta = []
for p, n in Kz:
    a = zc[(p, n)]; nu = Fraction(1) if n == 0 else Fraction(1, 2)
    deta.append((2 * p * p * nu - (sig * n * n if n > 0 else 0)) * a)
for p, n in Kw:
    b = wc[(p, n)]; mu = Fraction(1) if p == 0 else Fraction(1, 2)
    deta.append((Fraction(p * p, 2) if p > 0 else 0) * b - sig * n * n * mu * b)
def wsum(fn):
    return sum(2 * abs(v) * fn(p, n) for (p, n), v in zc.items()) + sum(abs(v) * fn(p, n) for (p, n), v in wc.items())
b0 = wsum(lambda p, n: 1); b1 = wsum(lambda p, n: p); b2 = wsum(lambda p, n: n)
R3keys = [('z', int(p), int(n)) for p, n in zip(R3['zp'], R3['zn'])] + [('w', int(p), int(n)) for p, n in zip(R3['wp'], R3['wn'])]
Kkeys = [('z', p, n) for p, n in Kz] + [('w', p, n) for p, n in Kw]
data = dict(readme='Exact data at Ubar (ex_step2.py); all values are Fractions. R3_keys: reduced indices with theta <= '
            '3 Theta (W-modes then X3-modes, sorted by (p,n)); Nred[i] = coefficient of N(Ubar) on R3_keys[i] in the basis e_i; '
            'K_keys likewise for theta <= Theta; G2K = coefficients of Xbar_tt - N2(Xbar) on K (sigma column of DF_K); deta = '
            'eta row of DF_K on K, deta_sigma = -<|Xbar_t|^2>; eta = eta(Ubar); b0,b1,b2 = |Xbar|_1, |Xbar_x|_1, |Xbar_t|_1.',
            sig=sig, Theta=Th, R3_keys=R3keys, Nred=Nred, K_keys=Kkeys, G2K=G2K, deta=deta, deta_sigma=-mD, eta=eta, mD=mD,
            b0=b0, b1=b1, b2=b2, SA=SA)
pickle.dump(data, open(outp + '_s2.pkl', 'wb'), protocol=4)
Kset = set(Kkeys)
nK = sum(1 for k in R3keys if k in Kset)
checks = [L.check('residual_support', 'eq:Y0-def', 'N(Ubar) vanishes outside theta <= 3 Theta', 'verified exactly', support_ok),
          L.check('residual_in_CG', 'eq:Y0-def', 'N(Ubar) lies in C_G (parity and component relations)', 'verified exactly', class_ok),
          L.check('K_inside_R3', 'eq:Y0-def', 'K is contained in R3', str(nK), nK == len(Kkeys))]
res = dict(readme=data['readme'] + ' This JSON gives outward-rounded decimals.' + L.PROVENANCE_README,
           Theta=Th, sigma_bar_hex=U_['sigma_bar_hex'], nK=len(Kkeys), nR3=len(R3keys), N_nonzero_coefficients=cnt,
           eta=[L.dec_down(eta, 25), L.dec_up(eta, 25)], mean_Xt2=[L.dec_down(mD, 25), L.dec_up(mD, 25)],
           b0=L.dec_up(b0), b1=L.dec_up(b1), b2=L.dec_up(b2), checks=checks, seconds=round(time.time() - T0, 1))
res.update(**L.provenance([ub], [outp + '_s2.pkl']))
L.dump_json(res, outp + '_s2.json')
tic('done')
