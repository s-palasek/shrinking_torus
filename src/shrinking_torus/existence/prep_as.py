"""prep_as.py: exact multiplier coefficients on a two-limb integer grid, and exact data for Z1.

From the stored Ubar (dyadic coefficients) we compute EXACTLY (FLINT integer polynomial products, z1_trigexact.py =
verbatim copy of rigorous/exact.py; formulas as in the exact step 2 of the earlier floating-point pipeline):
  * the real Fourier coefficients As[t,P,Q] (P,Q >= 0) of the 27 multipliers M_dk^{kl} of eq:M in their parity basis,
    t = (k*3 + l)*3 + dk (k = row component, l = column component, dk = 0,1,2 for M0, M1 d_x, M2 d_t).
    As = 4g/(d 2^S) with d in {+-1,+-2,+-4} is an exact dyadic number.
  * the two-limb integer grid: A2 = round(As * 2^(2G)) (round half up, exact integer arithmetic),
        A2 = As_hi * 2^G + As_lo,  -2^(G-1) <= As_lo < 2^(G-1),
    and As_E = 1 if As != A2 * 2^-2G, else 0; hence |As - (As_hi 2^G + As_lo) 2^-2G| <= As_E * 2^-(2G+1).
  * the Wiener norms ||M_p|| and the tails m_p(rho) (exact comparison theta_l > rho), N2(Xbar) on all reduced rows with
    theta <= 3 Theta (exact rationals), eta(Ubar), <|Xbar_t|^2>, the eta-row of DF and G2 = Xbar_tt - N2(Xbar) on K.
usage: prep_as.py ubar.json out_prefix [G] [--rho0 R]      (R = Theta_0 of eq:Z1-def, default 200; the tails m_p(R) are
       computed for this value only, and z1_cols.py / z1_final.py must be run with the same Theta_0)
outputs: out_prefix_As.npz (integer grid), out_prefix_exact.pkl (exact rationals), out_prefix_prep.json (readme, checks)."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time, pickle
from fractions import Fraction
import numpy as np
import z1_trigexact as ex
from z1_lib import (ThetaSetExact, sigma_from_hex, sha256_file, provenance, records, PROVENANCE_README, dec_up, dec_down,
                    check)

T0 = time.time()
def tic(msg): print(msg, round(time.time() - T0, 1), flush=True)

argv = sys.argv[1:]
RHO0 = 200
if '--rho0' in argv:
    i_ = argv.index('--rho0'); RHO0 = int(argv[i_ + 1]); del argv[i_:i_ + 2]
assert RHO0 > 0
ub, outp = argv[0], argv[1]
G_req = int(argv[2]) if len(argv) > 2 else None
PROV = provenance([ub])
U_ = json.load(open(ub)); Th = U_['Theta']
sig = sigma_from_hex(U_['sigma_bar_hex'])
assert sig.denominator & (sig.denominator - 1) == 0
K = ThetaSetExact(sig, Th)
assert K.nz == U_['nz'] and K.nw == U_['nw']
zc = {(p, n): Fraction(float.fromhex(h)) for p, n, h in U_['z']}
wc = {(p, n): Fraction(float.fromhex(h)) for p, n, h in U_['w']}
assert set(zc) == set(zip(K.zp.tolist(), K.zn.tolist())) and set(wc) == set(zip(K.wp.tolist(), K.wn.tolist()))
SA = max([v.denominator.bit_length() - 1 for v in list(zc.values()) + list(wc.values())] + [0])
Mx, Nx = K.M, K.N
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
tic('quadratic scalars')
# ---------------- N2 (cubic) and G2
N2 = [ex.lin((Fraction(1, 2), ex.mul(Bb, Xt[k])), (Fraction(-1, 4), ex.mul(Dd, X[k]))) for k in range(3)]
G2f = [ex.lin((1, ex.dt(Xt[k])), (-1, N2[k])) for k in range(3)]
for f in N2 + G2f:
    assert ex.check_symmetric(f)

def check_class(F):
    G1, G2_, G3 = F[0], F[1], F[2]
    M_ = G1.Mx
    for p in range(0, M_ + 1):
        r1 = G1.G[M_ + p]; r2 = G2_.G[M_ + p]
        if p % 3 == 0:
            assert all(int(v) == 0 for v in r1) and all(int(v) == 0 for v in r2)
        else:
            e = 1 if p % 3 == 1 else -1
            assert all(int(a) * e * (1 << G2_.S) == int(b) * (1 << G1.S) for a, b in zip(r1, r2)), p
            if p <= G3.Mx:
                assert all(int(v) == 0 for v in G3.G[G3.Mx + p])
    return True

for F in (N2, G2f):
    check_class(F)
tic('N2, G2: parity and symmetry class verified exactly')
R3 = ThetaSetExact(sig, 3 * Th)
def reduced(F, rows):
    return ([ex.coef_fraction(F[0], int(p), int(n)) for p, n in zip(rows.zp, rows.zn)] +
            [ex.coef_fraction(F[2], int(p), int(n)) for p, n in zip(rows.wp, rows.wn)])
N2red = reduced(N2, R3)
# completeness: every nonzero coefficient of N2 lies in theta <= 3 Theta
th3sq = Fraction(3 * Th) ** 2
for F in N2:
    for i in range(F.G.shape[0]):
        m = i - F.Mx
        for j in range(F.G.shape[1]):
            if int(F.G[i, j]) != 0:
                n = j - F.Nx
                assert m * m + sig * n * n <= th3sq
posK = {k: i for i, k in enumerate(K.keys())}
G2red = reduced(G2f, K)
del N2, G2f
tic('N2 on theta <= 3 Theta (support verified), G2 on K')
# ---------------- eta row (closed form, as in the earlier floating-point pipeline)
deta = []
for p, n in zip(K.zp.tolist(), K.zn.tolist()):
    a = zc[(p, n)]; nu = Fraction(1) if n == 0 else Fraction(1, 2)
    deta.append((2 * p * p * nu - (sig * n * n if n > 0 else 0)) * a)
for p, n in zip(K.wp.tolist(), K.wn.tolist()):
    b = wc[(p, n)]; mu = Fraction(1) if p == 0 else Fraction(1, 2)
    deta.append((Fraction(p * p, 2) if p > 0 else 0) * b - sig * n * n * mu * b)
deta_sigma = -mD
# ---------------- multipliers
Pxx = {}; Ptt = {}; Qx = {}; Qt = {}
for a_ in range(3):
    for b_ in range(3):
        if a_ <= b_:
            Pxx[a_, b_] = ex.mul(Xx[a_], Xx[b_]); Ptt[a_, b_] = ex.mul(Xt[a_], Xt[b_])
        Qx[a_, b_] = ex.mul(Xx[a_], X[b_]); Qt[a_, b_] = ex.mul(Xt[a_], X[b_])
P2 = lambda D, a_, b_: D[(min(a_, b_), max(a_, b_))]
Mfun = {}
for a_ in range(3):
    for b_ in range(3):
        t0 = [(Fraction(1, 2), P2(Pxx, a_, b_)), (sig / 2, P2(Ptt, a_, b_))]
        if a_ == b_: t0 += [(Fraction(-1, 4), Cc), (-sig / 4, Dd)]
        Mfun[0, a_, b_] = ex.lin(*t0)
        t1 = [(Fraction(1, 2), Qx[a_, b_]), (Fraction(-1, 2), Qx[b_, a_])]
        if a_ == b_: t1 += [(Fraction(1, 2), Aa)]
        Mfun[1, a_, b_] = ex.lin(*t1)
        t2 = [(sig / 2, Qt[a_, b_]), (-sig / 2, Qt[b_, a_])]
        if a_ == b_: t2 += [(sig / 2, Bb)]
        Mfun[2, a_, b_] = ex.lin(*t2)
del Pxx, Ptt, Qx, Qt
tic('multiplier products')
PB, NB = 2 * Mx, 2 * Nx
rho_list = [RHO0]
masks = {}
def tail_mask(Mx_, Nx_, rho):
    key = (Mx_, Nx_, rho)
    if key not in masks:
        sn, sd = sig.numerator, sig.denominator
        mm = np.arange(-Mx_, Mx_ + 1).astype(object)[:, None]; nn = np.arange(-Nx_, Nx_ + 1).astype(object)[None, :]
        masks[key] = np.array((mm * mm * sd + sn * nn * nn) > rho * rho * sd, dtype=bool)    # exact: m^2 + sig n^2 > rho^2
    return masks[key]
num_list = []; S_list = []; meta = []; wien = {}
support_ok = True                  # check multiplier_support: no nonzero coefficient with theta_l > 2 Theta
for t, (k, l, dk) in enumerate([(k, l, dk) for k in range(3) for l in range(3) for dk in range(3)]):
    pk, pl = PAR[k], PAR[l]
    trial = (pl[0] ^ (1 if dk == 1 else 0), pl[1] ^ (1 if dk == 2 else 0))
    sg_ = (pk[0] ^ trial[0], pk[1] ^ trial[1])
    f = Mfun[dk, k, l]
    nz_ = any(int(v) != 0 for v in f.G.ravel())
    if not ((not nz_) or (f.ss, f.st) == sg_):
        raise RuntimeError('parity class of M_%d^{%d%d}' % (dk, k, l))
    if not (ex.check_symmetric(f) or not nz_):
        raise RuntimeError('M_%d^{%d%d} is not symmetric' % (dk, k, l))
    if not (f.Mx <= PB and f.Nx <= NB):
        raise RuntimeError('M_%d^{%d%d} does not fit into the grid' % (dk, k, l))
    # support: theta_l <= 2 Theta for every nonzero coefficient (exact)
    sn, sd = sig.numerator, sig.denominator
    mm = np.arange(-f.Mx, f.Mx + 1).astype(object)[:, None]; nn = np.arange(-f.Nx, f.Nx + 1).astype(object)[None, :]
    outside = (mm * mm * sd + sn * nn * nn) > (2 * Th) ** 2 * sd
    support_ok = support_ok and not any(int(v) != 0 for v in f.G[np.array(outside, dtype=bool)])
    es = ex.eint(sg_[0], np.arange(f.Mx + 1)); et = ex.eint(sg_[1], np.arange(f.Nx + 1))
    d = es[:, None] * et[None, :]
    g = f.G[f.Mx:, f.Nx:]
    num = np.zeros((PB + 1, NB + 1), dtype=object); num[:] = 0
    for P in range(f.Mx + 1):
        for Q in range(f.Nx + 1):
            d_ = int(d[P, Q]); g_ = int(g[P, Q])
            if d_ == 0:
                if g_ != 0:               # sin-type frequency 0: coefficient vanishes by symmetry
                    raise RuntimeError('nonzero sin coefficient at frequency 0')
                continue
            v4 = 4 * g_
            if v4 % d_ != 0:
                raise RuntimeError('coefficient is not an integer multiple of 2^-S')
            num[P, Q] = v4 // d_          # As[t,P,Q] = num / 2^S exactly
    num_list.append(num); S_list.append(f.S)
    meta.append((k, l, pk[0], pk[1], trial[0], trial[1], dk, pl[0], pl[1]))
    absG = np.abs(f.G)
    den = 1 << f.S
    full = Fraction(int(absG.sum()), den)
    tails = {rho: Fraction(int(absG[tail_mask(f.Mx, f.Nx, rho)].sum()), den) for rho in rho_list}
    wien[dk, k, l] = (full, tails)
del Mfun
tic('multiplier coefficient arrays (exact) and Wiener norms')
def opnorm(dk, rho=None):
    return max(sum((wien[dk, a_, b_][0] if rho is None else wien[dk, a_, b_][1][rho]) for a_ in range(3)) for b_ in range(3))
Mnorm = {dk: opnorm(dk) for dk in range(3)}
mtail = {rho: [opnorm(dk, rho) for dk in range(3)] for rho in rho_list}
# ---------------- the integer grid
Amax = max(Fraction(max(abs(int(v)) for v in num.ravel()), 1 << S) for num, S in zip(num_list, S_list))
# Overflow requirement of kernel_int (see there): 48 * 16 * PCMAX * (max|As_hi| + 1) <= 2^61, PCMAX = 512.
CMAX = 48 * 16 * 512
if G_req is None:
    G = 0
    while G < 40 and CMAX * (Amax * (1 << (G + 1)) + 2) <= (1 << 61):
        G += 1
else:
    G = G_req
print('max|As| =', float(Amax), 'G =', G, flush=True)
if not 20 <= G <= 40:
    raise RuntimeError('grid parameter G out of range')
As_hi = np.zeros((27, PB + 1, NB + 1), np.int64); As_lo = np.zeros((27, PB + 1, NB + 1), np.int64)
As_E = np.zeros((27, PB + 1, NB + 1), np.int8)
two2G = 1 << (2 * G); halfG = 1 << (G - 1); oneG = 1 << G
hi_max = 0; lo_max = 0; nE = 0
for t in range(27):
    num = num_list[t]; S = S_list[t]; twoS = 1 << S
    for P in range(PB + 1):
        rowh = [0] * (NB + 1); rowl = [0] * (NB + 1); rowe = [0] * (NB + 1)
        for Q in range(NB + 1):
            v = int(num[P, Q])
            if v == 0:
                continue
            x = v * two2G
            a2 = (2 * x + twoS) // (2 * twoS)          # floor(x/2^S + 1/2): |x/2^S - a2| <= 1/2
            r = x - a2 * twoS
            if not 2 * abs(r) <= twoS:
                raise RuntimeError('rounding to the grid')
            hi = (a2 + halfG) // oneG; lo = a2 - hi * oneG
            if not -halfG <= lo < halfG:
                raise RuntimeError('low limb out of range')
            rowh[Q] = hi; rowl[Q] = lo; rowe[Q] = 1 if r != 0 else 0
            hi_max = max(hi_max, abs(hi)); lo_max = max(lo_max, abs(lo)); nE += rowe[Q]
        As_hi[t, P] = rowh; As_lo[t, P] = rowl; As_E[t, P] = rowe
if not CMAX * (hi_max + 1) <= (1 << 61):
    raise RuntimeError('grid too fine for int64')
if not hi_max < (1 << 62):
    raise RuntimeError('high limb too large for int64')
tic('integer grid G=%d, max|As_hi|=%d (2^%.2f), max|As|=%.6g' % (G, hi_max, np.log2(max(hi_max, 1)), float(Amax)))
np.savez(outp + '_As.npz', As_hi=As_hi, As_lo=As_lo, As_E=As_E, G=G, PB=PB, NB=NB, Theta=Th, sigma_bar_hex=U_['sigma_bar_hex'],
         tmeta=np.array(meta, dtype=np.int64), hi_max=hi_max, lo_max=lo_max,
         readme=np.array('Multiplier coefficients on the two-limb grid (prep_as.py). As[t,P,Q] (t=(k*3+l)*3+dk, '
                         'P in [0,PB], Q in [0,NB]) is the real coefficient of M_dk^{kl} (eq:M) in its parity basis '
                         'T_ss(Px)T_st(Qt). Exact: |As - (As_hi*2^G + As_lo)*2^(-2G)| <= As_E*2^(-2G-1). '
                         'tmeta[t] = (k, l, ss_k, st_k, ss_trial, st_trial, dk, ss_l, st_l).'))
exact_data = dict(
    readme='Exact rationals from prep_as.py. As[t][P,Q] = As_num[t][P,Q] / 2^As_S[t] (object arrays of Python ints, '
           'P in [0,PB], Q in [0,NB]); Mnorm[dk] = ||M_dk|| (exact), mtail[rho] = [m_0, m_1, m_2](rho) (exact: modes with '
           'm^2 + sigma n^2 > rho^2); R3 rows (theta <= 3 Theta, exact) with N2red = coefficients of N2(Xbar); K rows with '
           'G2K = coefficients of Xbar_tt - N2(Xbar), deta = eta-row of DF (closed form) and deta_sigma = -<|Xbar_t|^2>; '
           'eta = eta(Ubar), mD = <|Xbar_t|^2>, sig = sigma_bar (exact).',
    As_num=num_list, As_S=S_list, G=G, PB=PB, NB=NB, Mnorm=Mnorm, mtail=mtail, sig=sig, Th=Th, eta=eta, mD=mD,
    R3_keys=R3.keys(), N2red=N2red, K_keys=K.keys(), G2K=G2red, deta=deta, deta_sigma=deta_sigma, wien=wien, SA=SA)
pickle.dump(exact_data, open(outp + '_exact.pkl', 'wb'), protocol=4)
tic('saved')
checks = [check('multiplier_support', 'eq:M', 'all coefficients of M_p vanish for theta_l > 2 Theta', 'verified exactly', support_ok),
          check('grid_overflow', 'eq:M', '48*16*512*(max|As_hi|+1) <= 2^61', str(CMAX * (hi_max + 1)), CMAX * (hi_max + 1) <= 1 << 61)]
res = dict(readme='prep_as.py: exact multiplier coefficients of eq:M on the two-limb integer grid, exact Wiener norms ||M_p|| and '
           'm_p(rho), exact N2(Xbar) on theta <= 3 Theta, G2 on K, eta-row. Error model: |As - (As_hi 2^G + As_lo) 2^-2G| <= '
           'As_E 2^-(2G+1) for every coefficient.' + PROVENANCE_README,
           G=G, PB=PB, NB=NB, SA=SA, As_S=S_list, max_abs_As=dec_up(Amax), hi_max=hi_max, lo_max=lo_max, inexact_coefficients=nE,
           M_norm={str(dk): dec_up(Mnorm[dk]) for dk in range(3)},
           m_tail={str(r): [dec_up(v) for v in mtail[r]] for r in rho_list},
           eta=[dec_down(eta, 25), dec_up(eta, 25)], mean_Xt2=[dec_down(mD, 25), dec_up(mD, 25)],
           rows_3Theta=R3.nX, K=[K.nz, K.nw], checks=checks, seconds=time.time() - T0)
res.update(output_files=records([outp + '_As.npz', outp + '_exact.pkl']), **PROV)
json.dump(res, open(outp + '_prep.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'As_S')}, indent=1))
