"""Step 3 (exact rational arithmetic): eps_V >= |V_* - V_0|_1 (paper, prop:eps), with eps_Delta of lem:second, the Neumann
bound rho of lem:neumann, and varpi = r/(vartheta sigma_bar) of eq:varpi.

Inputs:
  the existence certificate in cert_dir, read through existence_cert.load(cert_dir, fmt) (fmt = exact | planA | auto):
      r (upper bound of r_min), tau (tau^2 sigma_bar >= 1, checked), vartheta (exact or lower bound), ||M_0||, ||M_1||,
      ||M_2|| (upper bounds), and b0, b1, b2, btt (upper bounds; each checked to dominate the exact value of s2; if the
      certificate does not state one, the exact value of s2 is used)
  s2_exact.pkl (this chain): exact nu0, n2, rho_bar, gamma_*, pi_*, d_*, t_V, |V_trig|_1, b0, b1, b2, btt
  ubar.json: sigma_bar (exact binary64)
Every bound is a rational upper bound; square roots are enclosed by integer square roots verified by squaring.
No floating-point number enters any value.
usage: s3_eps.py ubar.json s2_prefix cert_dir cert_format out.json"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, pickle
from fractions import Fraction as Fr
from common_idx import sqrt_up, sqrt_down, dec_up, dec_down, sha256_file, provenance, file_record, PROV_README
import existence_cert
ub, p2, cdir, cfmt, out = sys.argv[1:6]
C = existence_cert.load(cdir, cfmt)
# provenance of the existence certificate: its MANIFEST.json and, for the format 'exact', ex_z0.json and z1_z1.json
# (which carry the Z0 bound and the provisional flag of Z1) are hashed in addition to the files the constants come from
EXIST_PROV = ['MANIFEST.json'] + (['ex_z0.json', 'z1_z1.json'] if C['fmt'] == 'exact' else [])
for nm in EXIST_PROV:
    if not (os.path.isfile(os.path.join(cdir, nm))):
        raise RuntimeError(f'existence certificate {cdir}: {nm} not found')
exist_records = {nm: file_record(os.path.join(cdir, nm)) for nm in EXIST_PROV}
ush = sha256_file(ub)
if not (C['ubar_sha256'] == ush):
    raise RuntimeError('existence certificate is about a different Ubar')
P = pickle.load(open(p2 + '_exact.pkl', 'rb')); E = P['E']; sig = P['sig']
U_ = json.load(open(ub))
if not (Fr(float.fromhex(U_['sigma_bar_hex'])) == sig):
    raise RuntimeError("check failed: Fr(float.fromhex(U_['sigma_bar_hex'])) == sig")
r, tau, vth = C['r'], C['tau'], C['vartheta']
checks = []
def chk(name, ref, statement, value, ok):
    checks.append(dict(name=name, paper_ref=ref, statement=statement, value=value, **{'pass': bool(ok)}))
    if not (ok):
        raise RuntimeError('check failed: ' + name)
chk('existence_verified', 'prop:existence', 'the existence certificate states that the radii-polynomial test passed and no provisional flag is set',
    str(C['source_keys'].get('verified')), C['verified'])
chk('tau', 'lem:second', 'tau^2 sigma_bar >= 1', dec_down(tau * tau * sig, 20), tau * tau * sig >= 1)
b = {}
for k in ('b0', 'b1', 'b2', 'btt'):
    cert = C.get(k); exv = E[k]
    if cert is None:
        b[k] = exv
    else:
        chk(f'{k}_dominates_exact', 'tab:bounds', f'certified {k} >= exact Wiener norm computed in s2', dec_up(cert - exv, 20),
            exv <= cert <= exv * (1 + Fr(1, 10 ** 12)))
        b[k] = cert
b0, b1, b2, btt = b['b0'], b['b1'], b['b2'], b['btt']
M0n, M1n, M2n = C['M0'], C['M1'], C['M2']
rs_up = sqrt_up(sig)
if C.get('sqrt_sigma') is not None:
    chk('sqrt_sigma_cert', 'tab:bounds', 'stated bound of sigma_bar^(1/2) squares to >= sigma_bar (not used)',
        dec_up(C['sqrt_sigma'], 20), C['sqrt_sigma'] ** 2 >= sig)
s_rad = r / vth                      # |sigma_* - sigma_bar| <= r / vartheta
sp, sm = sig + s_rad, sig - s_rad    # sigma_+, sigma_-
sp_half_up = sqrt_up(sp); sm_half_down = sqrt_down(sm)
# ---------------- lem:second
def Gam2(rr): return Fr(3, 4) * ((b2 + tau * rr) ** 2 + 2 * tau * (b0 + rr) * (b2 + tau * rr))
mD = M0n + M1n + tau * M2n
cR = Fr(3, 4) * (2 * b0 + 2 * b1 + 2 * rs_up * b2 + 2 * r)
epsD = E['nu0'] + mD * r + cR * r * r + s_rad * (E['n2'] + Gam2(r) * r + btt)
# ---------------- lem:neumann
g0, g1 = E['gamma0'], E['gamma1']
rho = E['rho_bar'] + 2 * g1 * r + g0 * r * r
chk('rho_lt_1', 'lem:neumann', 'rho < 1', dec_up(rho, 20), rho < 1)
rho1 = rho / (1 - rho)
# ---------------- prop:eps
def Vmaj(a0, a1, a2, s): return a1 * a1 + Fr(3, 16) * a0 * a0 * a1 * a1 + s / 16 * a0 * a0 * a2 * a2
eps1 = Vmaj(b0 + r, b1 + r, b2 + tau * r, sp) - Vmaj(b0, b1, b2, sig)
gxx, gxt, gtt = E['gamma_xx'], E['gamma_xt'], E['gamma_tt']
eps2 = (2 * epsD * (max(gxx, sp * gtt) + sp_half_up * gxt) + Fr(3, 2) * g0 * epsD * epsD
        + s_rad * (2 * E['d_xt'] + (sig + sp) * E['d_tt']))
D1 = gxx * r + (g1 + g0 * r) * epsD
D2 = gxt * r + (g1 + g0 * r) * epsD / (2 * sm_half_down)
pi1, pi2 = E['pi1'], E['pi2']
eps3 = 4 * (2 * pi1 * D1 + D1 * D1 + sp * (2 * pi2 * D2 + D2 * D2)) + 4 * s_rad * pi2 * pi2
Gp = 4 * ((pi1 + D1) ** 2 + sp * (pi2 + D2) ** 2)
eps4 = (E['d2'] + eps2) * rho1 + Gp * (2 * rho1 + rho1 * rho1)
tV = E['t_V']
eps = eps1 + eps2 + eps3 + eps4 + tV
eta = r / (vth * sig)
chk('varpi_lt_1', 'eq:varpi', 'varpi = r/(vartheta sigma_bar) < 1', dec_up(eta, 20), eta < 1)
Q = dict(r=r, tau=tau, vartheta=vth, sigma_bar=sig, sigma_plus=sp, sigma_minus=sm, m_D=mD, c_R=cR, Gamma2_r=Gam2(r),
         eps_Delta=epsD, rho=rho, rho_prime=rho1, eps1=eps1, eps2=eps2, Delta1=D1, Delta2=D2, eps3=eps3, G_plus=Gp, eps4=eps4,
         t_V=tV, eps=eps, eta=eta, Vtrig_l1=E['Vtrig_l1'], b0=b0, b1=b1, b2=b2, btt=btt, M0=M0n, M1=M1n, M2=M2n)
pickle.dump(Q, open(out.replace('.json', '.pkl'), 'wb'))
res = dict(readme="Bound eps >= |V_* - V_0|_1 (paper lem:second, lem:neumann, prop:eps; index/s3_eps.py). All values are "
           "exact rationals (stored in the pickle) computed from rigorous bounds, printed as decimal upper bounds (lower bound for "
           "sigma_minus). r = upper bound of r_min of the existence certificate, tau >= sigma_bar^(-1/2), vartheta exact or a lower "
           "bound; eps_Delta bounds |xi_xx|_1 + sigma_*|xi_tt|_1 and 2 sigma_*^(1/2)|xi_xt|_1 for xi = X_* - Xbar; rho = rho_bar + "
           "2 gamma1 r + gamma0 r^2 < 1, rho_prime = rho/(1-rho); eps = eps1 + eps2 + eps3 + eps4 + t_V; eta = varpi = "
           "r/(vartheta sigma_bar). existence_certificate records which file and key each input came from, the sha256 of every file of the existence certificate that was read and of its MANIFEST.json (manifest_sha256). 'checks' lists "
           "every verified inequality." + PROV_README,
           ubar_sha256=ush,
           existence_certificate=dict(dir=cdir, format=C['fmt'], source_keys=C['source_keys'],
                                      manifest_sha256=exist_records['MANIFEST.json']['sha256'],
                                      files={os.path.basename(f): sha256_file(f) for f in
                                             sorted(set(C['files']) | {os.path.join(cdir, nm) for nm in EXIST_PROV})}),
           values={k: (dec_down(v, 20) if k == 'sigma_minus' else dec_up(v, 20)) for k, v in Q.items()},
           checks=checks)
res.update(output_files={'s3_eps.pkl': file_record(out.replace('.json', '.pkl'))},
           **provenance([ub, p2 + '_exact.pkl'] + sorted(set(C['files']) | {os.path.join(cdir, nm) for nm in EXIST_PROV})))
json.dump(res, open(out, 'w'), indent=1)
print(json.dumps(res['values'], indent=1))
