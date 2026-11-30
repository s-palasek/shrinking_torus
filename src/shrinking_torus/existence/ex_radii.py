"""Z2(r) (eq:Z2-def) and the radii polynomial (eq:radii, thm:radii) in exact rational arithmetic.  Step script.

Inputs are exact rational upper bounds: Y0, alpha_eta, alpha_max, alpha_tt (ex_alpha.py), Z0 (ex_z0_reduce.py), Z1
(z1_final.py), b0, b1, b2 (ex_step2.py).  tau = sigma_bar^(-1/2) and sigma_bar^(1/2) are replaced by dyadic upper bounds
verified by squaring.  p(r) = Z2(r) r^2 - (1 - Z0 - Z1) r + Y0.
The published radii are decimal strings, and p < 0 is verified exactly AT THOSE DECIMAL VALUES: r_min is a decimal rounded up
from a bisection point, r_max a decimal rounded down, and r_min_exact / r_max_exact are the same numbers as fractions.
usage: ex_radii.py --alpha F --z0 F --z1 F --s2 F --ubar F --vartheta-hex H --out PREFIX [--prep-json F]"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, pickle, argparse, time
from fractions import Fraction as Fr
from math import isqrt
import exlin as L

T00 = time.time()
ap = argparse.ArgumentParser()
for a in ('--alpha', '--z0', '--z1', '--s2', '--ubar', '--vartheta-hex', '--out'):
    ap.add_argument(a, required=True)
ap.add_argument('--prep-json', default=None)
A_ = ap.parse_args()
U_ = json.load(open(A_.ubar)); sig = L.sigma_from_hex(U_['sigma_bar_hex'])
vth = L.sigma_from_hex(A_.vartheta_hex)
al = pickle.load(open(A_.alpha, 'rb')); z0 = pickle.load(open(A_.z0, 'rb')); z1 = pickle.load(open(A_.z1, 'rb'))
s2 = pickle.load(open(A_.s2, 'rb'))
if not (al['vartheta'] == vth and al['sigma_bar'] == sig):
    raise RuntimeError('ex_alpha used another vartheta or sigma_bar')
if 'vartheta' in z1 and Fr(z1['vartheta']) != vth:
    raise RuntimeError('Z1 used another vartheta')
h = 80
sn, sd = sig.numerator, sig.denominator
tau = Fr(isqrt((sd << (2 * h)) // sn) + 1, 1 << h); tau_ok = tau * tau * sig >= 1
rs = Fr(isqrt((sn << (2 * h)) // sd) + 1, 1 << h); rs_ok = rs * rs >= sig
b0, b1, b2 = s2['b0'], s2['b1'], s2['b2']
Y0, Z0, Z1 = al['Y0'], z0['Z0'], Fr(z1['Z1'])
a, a2, aeta = al['alpha_max'], al['alpha_tt'], al['alpha_eta']
provisional = bool(z1.get('provisional', False))
if 'alpha_max' in z1:
    z1_alpha_ok = Fr(z1['alpha_max']) >= a          # Z1 must have used an alpha_max at least ours
else:
    z1_alpha_ok = None
def Gam2(r): return Fr(3, 4) * ((b2 + tau * r) ** 2 + 2 * tau * (b0 + r) * (b2 + tau * r))
def Z2(r): return a * (3 * b0 + 3 * b1 + 3 * rs * b2 + Fr(9, 2) * r) + (a * Gam2(r) + a2) / vth + aeta * (4 + (2 * tau / vth) * (b2 + tau * r))
def p(r): return Z2(r) * r * r - (1 - Z0 - Z1) * r + Y0
ok = Z0 + Z1 < 1
res = dict(readme="Radii-polynomial certificate (thm:radii, eq:radii, eq:Z2-def), ex_radii.py. All inputs are exact rational upper "
           "bounds (decimal strings rounded up). p(r) = Z2(r) r^2 - (1 - Z0 - Z1) r + Y0 is evaluated in exact rational arithmetic AT "
           "THE PUBLISHED DECIMALS r_min (rounded up from a bisection point within 0.05% of the smallest root) and r_max (rounded down, "
           "within 0.05% of the largest root); r_min_exact, r_max_exact are these decimals as fractions [num, den]. alpha_max = 'a', "
           "alpha_tt = 'a2' in the old certificates. Z1_provisional is true if z1_final.py marked its Z1 as provisional (alpha not an exact bound); then verified is false." + L.PROVENANCE_README,
           ubar_sha256=L.sha256_file(A_.ubar), vartheta_hex=A_.vartheta_hex, vartheta=repr(float(vth)),
           Y0=L.dec_up(Y0), Z0=L.dec_up(Z0), Z1=L.dec_up(Z1), Z1_provisional=provisional, Z0_plus_Z1_lt_1=bool(ok),
           alpha_max=L.dec_up(a), a=L.dec_up(a), alpha_tt=L.dec_up(a2), a2=L.dec_up(a2), alpha_eta=L.dec_up(aeta),
           b0=L.dec_up(b0), b1=L.dec_up(b1), b2=L.dec_up(b2), tau=L.dec_up(tau, 20), tau_exact=L.frac_to_json(tau),
           sqrt_sigma=L.dec_up(rs, 20), sqrt_sigma_exact=L.frac_to_json(rs), Z2_at_0=L.dec_up(Z2(Fr(0))))
if A_.prep_json:
    pj = json.load(open(A_.prep_json))
    res['Mnorm'] = pj.get('M_norm'); res['m_tail'] = pj.get('m_tail')
checks = [L.check('Z0_plus_Z1', 'eq:radii', 'Z0 + Z1 < 1', L.dec_up(Z0 + Z1), ok),
          L.check('tau', 'eq:Z2-def', 'tau_up^2 sigma_bar >= 1', L.dec_up(tau, 20), tau_ok),
          L.check('sqrt_sigma', 'eq:Z2-def', 'sqrt_up^2 >= sigma_bar', L.dec_up(rs, 20), rs_ok),
          L.check('Z1_not_provisional', 'lem:Z1', 'Z1 is an exact bound (not marked provisional by z1_final.py)', str(provisional),
                  not provisional),
          L.check('sigma_bar_ge_1', 'sec:functional', 'sigma_bar >= 1', L.dec_down(sig, 20), sig >= 1)]
if z1_alpha_ok is not None:
    checks.append(L.check('Z1_alpha_consistent', 'eq:Z1-def', 'alpha_max used in Z1 >= alpha_max of ex_alpha', L.dec_up(Fr(z1['alpha_max'])), z1_alpha_ok))
verified = False
if ok:
    gq = 1 - Z0 - Z1
    r = 2 * Y0 / gq
    if p(r) < 0:
        lo, hi = Fr(0), r
        while hi - lo > hi / 4000:
            mid = (lo + hi) / 2
            if p(mid) < 0: hi = mid
            else: lo = mid
        rmin = Fr(L.dec_up(hi, 17))
        hi2 = r
        while p(hi2) < 0: hi2 *= 2
        lo2 = hi2 / 2
        while hi2 - lo2 > lo2 / 4000:
            mid = (lo2 + hi2) / 2
            if p(mid) < 0: lo2 = mid
            else: hi2 = mid
        rmax = Fr(L.dec_down(lo2, 17))
        pmin, pmax = p(rmin), p(rmax)
        verified = (pmin < 0 and pmax < 0 and rmin < rmax and (z1_alpha_ok is not False) and not provisional
                    and tau_ok and rs_ok and sig >= 1)
        res.update(r_min=L.dec_up(rmin, 17), r_min_exact=L.frac_to_json(rmin), r_max=L.dec_down(rmax, 17), r_max_exact=L.frac_to_json(rmax),
                   p_at_r_min=L.dec_up(pmin), p_at_r_max=L.dec_up(pmax), Z2_at_r_min=L.dec_up(Z2(rmin)), Z2_at_r_max=L.dec_up(Z2(rmax)))
        if not (Fr(res['r_min']) == rmin and Fr(res['r_max']) == rmax):
            raise RuntimeError('published decimals differ from the radii checked')
        checks += [L.check('p_at_r_min', 'eq:radii', 'p(r_min) < 0 at the published decimal r_min', L.dec_up(pmin), pmin < 0),
                   L.check('p_at_r_max', 'eq:radii', 'p(r_max) < 0 at the published decimal r_max', L.dec_up(pmax), pmax < 0)]
        pickle.dump(dict(rmin=rmin, rmax=rmax, vth=vth, tau=tau, rs=rs, Z0=Z0, Z1=Z1, Y0=Y0), open(A_.out + '_radii.pkl', 'wb'))
if not any(c['name'] == 'p_at_r_min' for c in checks):          # no radius found: the failing checks are recorded
    checks += [L.check('p_at_r_min', 'eq:radii', 'p(r_min) < 0 at the published decimal r_min', 'no radius found', False),
               L.check('p_at_r_max', 'eq:radii', 'p(r_max) < 0 at the published decimal r_max', 'no radius found', False)]
res.update(verified=bool(verified), checks=checks, seconds=round(time.time() - T00, 2))
ins = [A_.alpha, A_.z0, A_.z1, A_.s2, A_.ubar] + ([A_.prep_json] if A_.prep_json else [])
outs = [A_.out + '_radii.pkl'] if os.path.exists(A_.out + '_radii.pkl') and verified else []
res.update(**L.provenance(ins, outs))
L.dump_json(res, A_.out + '_radii.json')
print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))
