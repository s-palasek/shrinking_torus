"""Step 1 (floating point, NOT rigorous; any g is admissible): the trigonometric polynomial g ~ 1/|Xbar_x|^2 of sec:enclosure.

g = sum_{a,b} g[a,b] cos(ax) cos(bt) over 3 | a, (a^2 + sigma_bar b^2)^(1/2) <= K_g (float comparison; g is arbitrary),
coefficients from an FFT of 1/|Xbar_x|^2 on an Ng x Ng grid of the full torus, stored as exact binary64 hex strings.
Any g is admissible: the proof uses only the exact Wiener norm rho_bar = |1 - g |Xbar_x|^2|_1 computed in step 2.
usage: s1_g.py ubar.json K_g Ng out.json"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time
import numpy as np
from common_idx import float_coef_arrays, sha256_file, provenance, PROV_README
import fgeom
T0 = time.time()
ub, Kg, Ng, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
U_ = json.load(open(ub)); sig = float.fromhex(U_['sigma_bar_hex'])
A = float_coef_arrays(U_)
F = fgeom.fields(A, Ng, Ng)
lam2 = fgeom.dot(F['Xx'], F['Xx'])
amax = int(Kg); bmax = int(Kg / np.sqrt(sig)) + 1
c = fgeom.cos_cos_coeffs(1.0 / lam2, amax, bmax)
modes = []
for a in range(0, amax + 1, 3):
    for b in range(0, bmax + 1):
        if a * a + sig * b * b <= Kg * Kg and c[a, b] != 0.0:
            modes.append([a, b, float(c[a, b]).hex()])
# float diagnostics
gg = np.zeros_like(c)
for a, b, h in modes:
    gg[a, b] = float.fromhex(h)
ggrid = fgeom.eval_cos_cos(gg, Ng, Ng)
defect = 1 - ggrid * lam2
res = dict(readme="Trigonometric approximation g of 1/|Xbar_x|^2 (index/s1_g.py, floating point, NOT rigorous). "
           "g = sum g[a,b] cos(a x) cos(b t); 'g' lists [a, b, hex] with exact binary64 coefficients; only 3|a, "
           "a^2 + sigma_bar b^2 <= K_g^2 (float test). Diagnostics are float64 grid values (sup over the Ng x Ng grid)." + PROV_README,
           ubar_sha256=sha256_file(ub), K_g=Kg, Ng=Ng, n_modes=len(modes), sigma_bar_hex=U_['sigma_bar_hex'],
           float_diag=dict(lam2_min=float(lam2.min()), lam2_max=float(lam2.max()), sup_defect_grid=float(np.abs(defect).max()),
                           g_l1_float=float(np.abs(gg).sum()), seconds=time.time() - T0),
           checks=[], g=modes, **provenance([ub]))
json.dump(res, open(out, 'w'))
print(json.dumps({k: v for k, v in res.items() if k not in ('g', 'readme', 'code_sha256')}, indent=1))
