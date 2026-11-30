"""Step 2 (exact rational arithmetic; no floating point enters any value): the potential V_trig and the exact Wiener norms of the paper,
sec:enclosure (eq:V0, lem:second, lem:neumann, prop:eps, eq:exact-norms).  No rounding anywhere: all products are exact integer polynomial products (FLINT), all norms are
exact rationals (stored in the pickle; decimal strings in the JSON are rounded outward).

Computed at (Xbar, sigma_bar) and g (step 1):
  nu_0 = |N(Ubar)|_1, n_2 = |N_2(Xbar)|_1, b0, b1, b2, |Xbar_xx|_1, |Xbar_xt|_1, |Xbar_tt|_1                (lem:second)
  rho_bar = |1 - g lam2|_1, gamma_0 = |g|_1, gamma_1 = [[g Xbar_x]], gamma_xx, gamma_xt, gamma_tt           (lem:neumann, prop:eps)
  pi_1 = |g p1|_1, pi_2 = |g p2|_1, d_xt = |g |Xbar_xt|^2|_1, d_tt = |g |Xbar_tt|^2|_1, d_2 = |g D2|_1
  V_poly = Vp - g D2 + 4 (g p1)^2 + 4 sigma_bar (g p2)^2   (eq:V0, all at Xbar, sigma_bar),
  V_trig = V_poly restricted to theta = (a^2 + sigma_bar b^2)^(1/2) <= K_V (exact comparison), t_V = |V_poly - V_trig|_1,
  |V_trig|_1, and the coefficients of V_trig^2 with |a| <= 2 K_mat + 2, |b| <= 2 K_mat/sqrt(sigma_bar) + 2.
Exact checks: V_poly is even in x and t, and its coefficients vanish unless 3 | a (G-invariance).
[[Y]] = max over Cartesian components of the Wiener norm; |Y|_1 = sum over components.
usage: s2_exact.py ubar.json g.json K_V K_mat out_prefix"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time, pickle, math
from fractions import Fraction as Fr
import numpy as np
from common_idx import (ex, load_ubar, wiener_masked, theta_mask, dec_up, dec_down, sha256_file, provenance, file_record,
                        PROV_README)
T0 = time.time()
def tic(m): print(m, round(time.time() - T0, 1), flush=True)
ub, gj, KV, Kmat, outp = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
X, sig, Th, U_ = load_ubar(ub)
G_ = json.load(open(gj))
if not (G_['ubar_sha256'] == sha256_file(ub)):
    raise RuntimeError("check failed: G_['ubar_sha256'] == sha256_file(ub)")
Xx = [ex.dx(f) for f in X]; Xt = [ex.dt(f) for f in X]
Xxx = [ex.dx(f) for f in Xx]; Xxt = [ex.dt(f) for f in Xx]; Xtt = [ex.dt(f) for f in Xt]
def dot(A, B): return ex.lin(*[(1, ex.mul(A[k], B[k])) for k in range(3)])
W = wiener_masked
def W3(F): return sum(W(f) for f in F)
def Wmax(F): return max(W(f) for f in F)
E = {}
E['b0'], E['b1'], E['b2'] = W3(X), W3(Xx), W3(Xt)
E['bxx'], E['bxt'], E['btt'] = W3(Xxx), W3(Xxt), W3(Xtt)
tic('linear norms')
# ---- g as an exact EF (cos cos)
gm = [(a, b, Fr(float.fromhex(h))) for a, b, h in G_['g']]
if not (all(a % 3 == 0 for a, b, v in gm)):
    raise RuntimeError('check failed: all(a % 3 == 0 for a, b, v in gm)')
SAg = max([v.denominator.bit_length() - 1 for a, b, v in gm] + [0])
Ag = np.zeros((max(a for a, b, v in gm) + 1, max(b for a, b, v in gm) + 1), dtype=object); Ag[:] = 0
for a, b, v in gm:
    iv = v * (1 << SAg)
    if not (iv.denominator == 1):
        raise RuntimeError('check failed: iv.denominator == 1')
    Ag[a, b] = int(iv)
g = ex.from_coef(Ag, 0, 0, SAg)
g_symmetric = ex.check_symmetric(g)
if not g_symmetric:
    raise RuntimeError('g is not even in x and t')
one = ex.from_coef(np.array([[1]], dtype=object), 0, 0, 0)
# ---- quadratic scalars
Aa, Bb = dot(X, Xx), dot(X, Xt)
lam2, Dd, X2 = dot(Xx, Xx), dot(Xt, Xt), dot(X, X)
tic('quadratic scalars')
# ---- residual N(Ubar) and N_2(Xbar) (as in the earlier floating-point pipeline, not part of this package)
N1 = [ex.lin((Fr(1, 2), ex.mul(Aa, Xx[k])), (Fr(-1, 4), ex.mul(lam2, X[k]))) for k in range(3)]
N2 = [ex.lin((Fr(1, 2), ex.mul(Bb, Xt[k])), (Fr(-1, 4), ex.mul(Dd, X[k]))) for k in range(3)]
Nf = [ex.lin((1, Xxx[k]), (sig, Xtt[k]), (-1, N1[k]), (-sig, N2[k])) for k in range(3)]
E['nu0'] = W3(Nf); E['n2'] = W3(N2)
del N1, N2, Nf
tic('residual norms nu0, n2')
# ---- second-order scalars
Sxx, Sxt, Stt = dot(Xxx, Xxx), dot(Xxt, Xxt), dot(Xtt, Xtt)
D2 = ex.lin((1, Sxx), (2 * sig, Sxt), (sig * sig, Stt))
p1, p2 = dot(Xx, Xxx), dot(Xx, Xxt)
if not ((p1.ss, p1.st) == (1, 0) and (p2.ss, p2.st) == (0, 1)):
    raise RuntimeError('check failed: (p1.ss, p1.st) == (1, 0) and (p2.ss, p2.st) == (0, 1)')
tic('D2, p1, p2')
# ---- Neumann and enclosure norms
E['rho_bar'] = W(ex.lin((1, one), (-1, ex.mul(g, lam2))))
E['gamma0'] = W(g)
E['gamma1'] = Wmax([ex.mul(g, f) for f in Xx])
E['gamma_xx'] = Wmax([ex.mul(g, f) for f in Xxx])
E['gamma_xt'] = Wmax([ex.mul(g, f) for f in Xxt])
E['gamma_tt'] = Wmax([ex.mul(g, f) for f in Xtt])
gD2, gp1, gp2 = ex.mul(g, D2), ex.mul(g, p1), ex.mul(g, p2)
E['pi1'], E['pi2'], E['d2'] = W(gp1), W(gp2), W(gD2)
E['d_xt'], E['d_tt'] = W(ex.mul(g, Sxt)), W(ex.mul(g, Stt))
tic('enclosure norms')
# ---- V_poly (formula (3.3))
Vp = ex.lin((-1, lam2), (Fr(1, 8), ex.mul(lam2, X2)), (Fr(-1, 16), ex.mul(Aa, Aa)), (-sig / 16, ex.mul(Bb, Bb)))
Q1 = ex.mul(gp1, gp1); tic('(g p1)^2')
Q2 = ex.mul(gp2, gp2); tic('(g p2)^2')
Vpoly = ex.lin((1, Vp), (-1, gD2), (4, Q1), (4 * sig, Q2))
del Q1, Q2
tic('V_poly')
Vpoly_ok = ((Vpoly.ss, Vpoly.st) == (0, 0) and ex.check_symmetric(Vpoly)
            and all(not np.any(Vpoly.G[i] != 0) for i in range(Vpoly.G.shape[0]) if (i - Vpoly.Mx) % 3))
if not Vpoly_ok:
    raise RuntimeError('V_poly is not even in x and t, or has a coefficient with 3 not dividing a')
tic('V_poly: parity and 3|a verified exactly')
# ---- truncation to theta <= K_V
Mt = KV; Nt = int(math.isqrt(int(Fr(KV * KV) / sig))) + 1
Mt = min(Mt, Vpoly.Mx); Nt = min(Nt, Vpoly.Nx)
Gc = Vpoly.G[Vpoly.Mx - Mt:Vpoly.Mx + Mt + 1, Vpoly.Nx - Nt:Vpoly.Nx + Nt + 1]
mask = theta_mask(Mt, Nt, sig, KV)
Vtrig = ex.EF(np.where(mask, Gc, 0).astype(object), 0, 0, Vpoly.S)
WVp = W(Vpoly); WVt = W(Vtrig)
E['t_V'] = WVp - WVt          # = |V_poly - V_trig|_1 (disjoint supports)
E['Vtrig_l1'] = WVt; E['Vpoly_l1'] = WVp
E['Vtrig_mean'] = ex.mean(Vtrig)
# check that every mode of V_poly with theta <= K_V lies inside the cropped window (window contains the theta-ball)
window_ok = ((Mt + 1) ** 2 > KV * KV or Mt == Vpoly.Mx) and (sig * (Nt + 1) ** 2 > KV * KV or Nt == Vpoly.Nx)
if not window_ok:
    raise RuntimeError('the cropped window does not contain every mode of V_poly with theta <= K_V')
tic('V_trig, t_V')
# ---- low modes of V_trig^2
Mc = 2 * Kmat + 2; Nc = math.isqrt(int(Fr(4 * Kmat * Kmat) / sig)) + 3     # exact; the window is re-checked in s4 (exact_B)
V2 = ex.mul(Vtrig, Vtrig, crop=(Mc, Nc))
tic('V_trig^2 low modes')
pk = dict(sig=sig, Theta=Th, K_V=KV, K_mat=Kmat, K_g=G_['K_g'], E=E,
          Vtrig=dict(G=Vtrig.G, S=Vtrig.S, Mx=Vtrig.Mx, Nx=Vtrig.Nx),
          V2=dict(G=V2.G, S=V2.S, Mx=V2.Mx, Nx=V2.Nx),
          lam2=dict(G=lam2.G, S=lam2.S, Mx=lam2.Mx, Nx=lam2.Nx))
pickle.dump(pk, open(outp + '_exact.pkl', 'wb'))
res = dict(readme="Exact quantities of the paper, sec:enclosure, at (Xbar, sigma_bar) and g "
           "(index/s2_exact.py). Each value is given as [lower, upper] decimal strings rounded outward from the exact "
           "rational (stored in the pickle). b0=|Xbar|_1, b1=|Xbar_x|_1, b2=|Xbar_t|_1, bxx, bxt, btt Wiener norms of second "
           "derivatives (sums over Cartesian components); nu0 = |N(Ubar)|_1; n2 = |N_2(Xbar)|_1; rho_bar = |1 - g|Xbar_x|^2|_1; "
           "gamma0 = |g|_1; gamma1, gamma_xx, gamma_xt, gamma_tt = max over components of |g Xbar_x|_1, |g Xbar_xx|_1, ...; "
           "pi1 = |g p1|_1, pi2 = |g p2|_1 (p1 = Xbar_x.Xbar_xx, p2 = Xbar_x.Xbar_xt); d_xt = |g|Xbar_xt|^2|_1, d_tt = |g|Xbar_tt|^2|_1, "
           "d2 = |g D2|_1; t_V = |V_poly - V_trig|_1; Vtrig_l1 = |V_trig|_1; V_trig = V_poly on theta <= K_V. V_poly is verified "
           "exactly to be even in x and t and supported on 3|a." + PROV_README,
           ubar_sha256=sha256_file(ub), g_sha256=sha256_file(gj), K_V=KV, K_mat=Kmat, K_g=G_['K_g'],
           Vpoly_extent=[Vpoly.Mx, Vpoly.Nx], Vtrig_extent=[Vtrig.Mx, Vtrig.Nx], Vtrig_nonzero=int(np.count_nonzero(Vtrig.G != 0)),
           values={k: [dec_down(v, 20), dec_up(v, 20)] for k, v in E.items()},
           checks=[dict(name='Vpoly_even_and_3_divides_a', paper_ref='eq:V0', statement='V_pol is even in x and t and its '
                        'Fourier coefficients vanish unless 3 | k_1 (exact; the step aborts otherwise)', value=bool(Vpoly_ok), **{'pass': bool(Vpoly_ok)}),
                   dict(name='g_symmetric', paper_ref='sec:index-computation', statement='g is even in x and t (exact)',
                        value=bool(g_symmetric), **{'pass': bool(g_symmetric)}),
                   dict(name='Vtrig_window', paper_ref='eq:V0', statement='the cropped window contains every mode with '
                        'theta_k <= Theta_V (exact)', value=[Mt, Nt], **{'pass': bool(window_ok)})],
           seconds=time.time() - T0)
res.update(output_files={'s2_exact.pkl': file_record(outp + '_exact.pkl')}, **provenance([ub, gj]))
json.dump(res, open(outp + '_exact.json', 'w'), indent=1)
tic('done')
print(json.dumps(res['values'], indent=1))
