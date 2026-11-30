"""Step 5 (floating point, NOT rigorous): conventions check for the counting test.

For the exact eigenfunctions of the Jacobi operator (paper, sec:index; lem:rotfields), evaluated at Xbar on an Ng x Ng grid,
f = H = <X,n>/2 (kappa = -1), n_1, n_2, n_3 (kappa = -1/2), <e_a x X, n> (kappa = 0), and phi = w^(1/2) f:
  (a) the fraction of the L^2(dx dt) mass of phi in each of the eight sectors (which sector holds which function,
      in particular which sectors hold the three rotation fields, z_s);
  (b) the pointwise residual of S_0 phi - kappa |Xbar_x|^2 phi with the code's own V_trig (step 2), relative to sup|lam^2 phi|;
  (c) the generalised Rayleigh quotient q_0(phi) / int lam^2 phi^2 (should be kappa).
usage: s5_float_checks.py ubar.json s2_prefix Ng out.json"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, pickle, time
import numpy as np
from common_idx import float_coef_arrays, SECTORS, MULLIKEN, sha256_file, provenance, PROV_README
import fgeom
T0 = time.time()
ub, p2, Ng, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
U_ = json.load(open(ub)); sig = float.fromhex(U_['sigma_bar_hex'])
A = float_coef_arrays(U_)
F = fgeom.fields(A, Ng, Ng)
X, Xx, Xt = F['X'], F['Xx'], F['Xt']
lam2 = fgeom.dot(Xx, Xx)
Nv = fgeom.cross(Xx, Xt); nrm = Nv / np.sqrt(fgeom.dot(Nv, Nv))
w12 = np.exp(-fgeom.dot(X, X) / 8)
P = pickle.load(open(p2 + '_exact.pkl', 'rb'))
G, S, Mx, Nx = P['Vtrig']['G'], P['Vtrig']['S'], P['Vtrig']['Mx'], P['Vtrig']['Nx']
c = np.zeros((Mx + 1, Nx + 1))
for a in range(Mx + 1):
    for b in range(Nx + 1):
        v = int(G[Mx + a, Nx + b])
        if v:
            c[a, b] = v / (1 << S) * (1 if a == 0 else 2) * (1 if b == 0 else 2)
Vg = fgeom.eval_cos_cos(c, Ng, Ng)
e = np.eye(3)
funcs = {'H': (0.5 * fgeom.dot(X, nrm), -1.0)}
for a in range(3):
    funcs[f'n_{a + 1}'] = (nrm[a], -0.5)
    ea = e[a][:, None, None] * np.ones((1, Ng, Ng))
    funcs[f'rot_e{a + 1}'] = (fgeom.dot(fgeom.cross(ea, X), nrm), 0.0)
Pq, Qq = fgeom.freqs(Ng, Ng)
mod3 = (np.round(Pq).astype(int) % 3 == 0) * np.ones((1, Ng), bool)
def flipx(f): return np.roll(f[::-1, :], 1, axis=0)
def flipt(f): return np.roll(f[:, ::-1], 1, axis=1)
out_d = {}
for name, (f, kap) in funcs.items():
    phi = w12 * f
    tot = (phi ** 2).sum()
    fr = {}
    for key, (cls, sx, st) in SECTORS.items():
        g = phi
        g = 0.5 * (g + (1 - 2 * sx) * flipx(g))
        g = 0.5 * (g + (1 - 2 * st) * flipt(g))
        H = fgeom.to_hat(g)
        H = H * (mod3 if cls == 'A' else ~mod3)
        # sin(nx) and cos(nx) parts of the E class are both present in g; split E_e/E_e_sin by x-parity already done
        fr[key] = float((np.abs(H) ** 2).sum() * Ng * Ng / tot)
    lap = fgeom.lap_sigma(phi, sig)
    res = -lap + Vg * phi - kap * lam2 * phi
    Hh = fgeom.to_hat(phi)
    q = ((np.abs(Hh) ** 2) * (Pq ** 2 + sig * Qq ** 2)).sum() * Ng * Ng + (Vg * phi ** 2).sum()
    out_d[name] = dict(kappa=kap, sector_mass_fraction=fr, dominant_sector=max(fr, key=fr.get),
                       dominant_mulliken=MULLIKEN[max(fr, key=fr.get)],
                       residual_rel=float(np.abs(res).max() / np.abs(lam2 * phi).max()),
                       rayleigh_q0_over_lam2=float(q / (lam2 * phi ** 2).sum()))
EXPECT = {'H': 'A_ee', 'n_1': 'E_e', 'n_2': 'E_e_sin', 'n_3': 'A_eo', 'rot_e1': 'E_o_sin', 'rot_e2': 'E_o', 'rot_e3': 'A_oe'}
res = dict(readme="Floating-point (NOT rigorous) conventions check (index/s5_float_checks.py): for phi = w^(1/2) f with "
           "f = H, n_a, <e_a x X, n> at Xbar on an Ng x Ng grid, the fraction of the flat L^2 mass in each sector (keys as in "
           "s4: A_ee cos cos, A_oe sin cos, A_eo cos sin, A_oo sin sin with 3|n; E_e cos cos, E_o cos sin, E_e_sin sin cos, "
           "E_o_sin sin sin with 3 not dividing n), the relative pointwise residual of (-d_x^2 - sigma_bar d_t^2 + V_trig - kappa "
           "lam^2) phi with the code's own V_trig, and the quotient q_0(phi)/int lam^2 phi^2." + PROV_README,
           ubar_sha256=sha256_file(ub), Ng=Ng, functions=out_d,
           checks=[dict(name=f'sector_of_{nm}', paper_ref='lem:rotfields' if nm.startswith('rot') else 'lem:sectors',
                        statement=f'(NOT rigorous) {nm} lies in sector {EXPECT[nm]}', value=out_d[nm]['dominant_sector'],
                        rigorous=False, **{'pass': bool(out_d[nm]['dominant_sector'] == EXPECT[nm]
                                                        and out_d[nm]['sector_mass_fraction'][EXPECT[nm]] > 0.999)})
                   for nm in EXPECT], seconds=time.time() - T0, **provenance([ub, p2 + '_exact.pkl']))
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(out_d, indent=1))
