"""z1_final.py: exact Z1 (eq:columns, eq:Z1-def, lem:Z1) from the z1_cols.py slices.  Exact rationals only.

  c_i (block and shell columns) <= SUM_i 2^-(FB+G+4) / (|e_i|_1 s_i 2^-L),  s_i = isqrt(floor(theta_i^2 4^L));
  c_sigma = (1/vartheta) sum_{i' not in K, theta <= 3 Theta} beta_i' |N2(Xbar)_i'|, each term rounded up on the grid 2^-FC;
  Z1_far = (||M1|| + tau ||M2|| + ||M0||/Theta')/Theta + alpha_max (m1 + tau m2 + m0/Theta'), with exact ||M_p||, m_p(Theta_0),
           tau <= tau_up (verified tau_up^2 sigma >= 1), alpha_max = max(max_i alpha_i, 1/Theta_+) (exact upper bound);
  Z1 = max(c_sigma, max block, max shell, Z1_far).
usage: z1_final.py ubar.json prep_prefix alpha_spec cols_prefix njobs out_prefix
alpha_spec as in z1_cols.py; for 'exact:' the pickle may also contain 'vartheta' (Fraction); otherwise vartheta is read from
the old s3_alpha.npz given by 'float:' (exact value of the binary64 number).
The row weights B of the slices are recomputed here from the alpha that is loaded (z1_cols.row_weights) and their sha256
is asserted to equal the B_sha256 of every slice; for 'exact:' the keys of the alpha pickle must equal the K order.  The
sha256 of Ubar, of the multiplier grid and of alpha recorded in every slice JSON must equal those of the files read here,
and the slice files must be those the slices wrote (check slices_inputs).  The guards raise RuntimeError."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, time, pickle, os
from fractions import Fraction
from math import isqrt
import numpy as np
from z1_lib import (ThetaSetExact, sigma_from_hex, theta_lo_num, ceil_div, dec_up, check, provenance, records,
                    PROVENANCE_README, sha256_file)
import hashlib
from z1_cols import row_weights

T0 = time.time()
def tic(m): print(m, round(time.time() - T0, 1), flush=True)
ub, pp, aspec, cpref, njobs, outp = sys.argv[1:7]
njobs = int(njobs)
kind, apath = aspec.split(':', 1)
slices = [cpref + '_%03d.npz' % k for k in range(njobs)]
PROV = provenance([ub, pp + '_As.npz', pp + '_exact.pkl', apath] + slices)
U_ = json.load(open(ub)); Th = U_['Theta']; sig = sigma_from_hex(U_['sigma_bar_hex'])
exd = pickle.load(open(pp + '_exact.pkl', 'rb'))
if not (exd['sig'] == sig and exd['Th'] == Th):
    raise RuntimeError('prep_as data for another sigma_bar or Theta')
K = ThetaSetExact(sig, Th)
if kind == 'exact':
    ad = pickle.load(open(apath, 'rb')); alpha = [Fraction(v) for v in ad['alpha']]; vth = Fraction(ad['vartheta'])
    if [tuple(k) for k in ad['keys']] != K.keys():
        raise RuntimeError('alpha pickle is not in the K order')
    provisional = False
else:
    az = np.load(apath); alpha = [Fraction(float(v)) for v in az['alpha']]; vth = Fraction(float(az['vth']))
    provisional = True
assert len(alpha) == K.nX and vth > 0
# ---------------- gather the slices
cols = {}; meta = None
for f in slices:
    z = np.load(f)
    m = (int(z['G']), int(z['FB']), int(z['LTH']), int(z['rho0']), int(z['nK']), int(z['nShell']), str(z['B_sha256']), str(z['alpha_kind']))
    if not (meta is None or m == meta):
        raise RuntimeError('slices with different parameters: %r %r' % (m, meta))
    meta = m
    if int(z['njobs']) != njobs:
        raise RuntimeError('slice of another split')
    if int(np.abs(z['err']).max(initial=0)) != 0:
        raise RuntimeError('overflow flag set in slice %s' % f)
    for j, h, l in zip(z['col'].tolist(), z['H'].tolist(), z['L'].tolist()):
        if not (j not in cols and 0 <= l < (1 << 62) and h >= 0):
            raise RuntimeError('column %d repeated or limbs out of range' % j)
        cols[j] = h * (1 << 62) + l
G, FB, LTH, rho0, nK, nSh, bsha, akind = meta
if akind != kind:
    raise RuntimeError('slices used another kind of alpha')
if sorted(cols) != list(range(nK + nSh)):
    raise RuntimeError('missing columns')
Sh = ThetaSetExact(sig, Th + rho0, lo=Th)
if not (nK == K.nX and nSh == Sh.nX):
    raise RuntimeError('slices for another K or shell')
# the slices read the same Ubar, multiplier grid and alpha as this step (sha256 recorded in the slice JSONs), and the
# slice files read here are those they wrote
slice_inputs = {}
for k, f in enumerate(slices):
    sj = json.load(open(f[:-4] + '.json'))
    for p_ in (ub, pp + '_As.npz', apath):
        b_ = os.path.basename(p_)
        slice_inputs['%03d:%s' % (k, b_)] = sj['input_files'][b_]['sha256'] == PROV['input_files'][b_]['sha256']
    b_ = os.path.basename(f)
    slice_inputs['%03d:%s' % (k, b_)] = sj['output_files'][b_]['sha256'] == PROV['input_files'][b_]['sha256']
slices_ok = all(slice_inputs.values())
if not slices_ok:
    raise RuntimeError('the Z1 slices read other inputs: %r' % [k for k, v in slice_inputs.items() if not v])
# the slices used the row weights of the alpha loaded here
Bre, inKre = row_weights(ThetaSetExact(sig, 3 * Th + rho0), K, alpha, sig)
if int(inKre.sum()) != K.nX:
    raise RuntimeError('K is not contained in the rows')
B_ok = hashlib.sha256(Bre.tobytes()).hexdigest() == bsha
if not B_ok:
    raise RuntimeError('the slices used other row weights than the alpha given here')
del Bre, inKre
tic('gathered %d columns' % len(cols))
# ---------------- column bounds c_i (exact rationals)
def colmax(S, j0):
    best = None; arg = None
    for i, (p, n, e) in enumerate(zip(S.p_all().tolist(), S.n_all().tolist(), S.e1().tolist())):
        s = theta_lo_num(p, n, sig, LTH)
        c = Fraction(cols[j0 + i] << LTH, (e * s) << (FB + G + 4))
        if best is None or c > best:
            best = c; arg = (p, n)
    return best, arg
cb, cb_arg = colmax(K, 0)
cs, cs_arg = colmax(Sh, nK)
tic('block max %s at %s, shell max %s at %s' % (dec_up(cb, 8), cb_arg, dec_up(cs, 8), cs_arg))
# ---------------- c_sigma
FC = 160
R3keys = exd['R3_keys']; N2red = exd['N2red']
inK = set(K.keys())
tot = 0
for (typ, p, n), v in zip(R3keys, N2red):
    if (typ, p, n) in inK or v == 0: continue
    e = 2 if typ == 'z' else 1
    s = theta_lo_num(p, n, sig, LTH)
    a = abs(v) * (e << (LTH + FC))
    tot += ceil_div(a.numerator, a.denominator * s)       # >= beta |N2| 2^FC
c_sigma = Fraction(tot, 1 << FC) / vth
# ---------------- Z1_far
sn, sd = sig.numerator, sig.denominator                # tau = sqrt(sd/sn)
LT = 128
r = isqrt((sd << (2 * LT)) // sn) + 1
tau_up = Fraction(r, 1 << LT)
if not tau_up * tau_up * sig >= 1:
    raise RuntimeError('tau_up^2 sigma_bar < 1')
Mn = exd['Mnorm']; mt = exd['mtail'][rho0]
Tp = Fraction(Th + rho0)
E_ = ThetaSetExact(sig, Th + 3, lo=Th)
assert E_.nX > 0
smin = min(theta_lo_num(p, n, sig, LTH) for p, n in zip(E_.p_all().tolist(), E_.n_all().tolist()))
inv_Thplus_up = Fraction(1 << LTH, smin)              # >= 1/Theta_+ (Theta_+ is attained in (Theta, Theta+3])
alpha_max = max(max(alpha), inv_Thplus_up)
Z1_far = (Mn[1] + tau_up * Mn[2] + Mn[0] / Tp) / Th + alpha_max * (mt[1] + tau_up * mt[2] + mt[0] / Tp)
Z1 = max(c_sigma, cb, cs, Z1_far)
tic('Z1 = %s' % dec_up(Z1, 8))
D = 6
vals = dict(c_sigma=c_sigma, Z1_block_max=cb, Z1_shell_max=cs, Z1_far=Z1_far, Z1=Z1, tau_upper=tau_up, alpha_max=alpha_max)
def up_ok(x):                      # the decimal written is >= the exact bound
    return Fraction(dec_up(x, D)) >= x
checks = [check('c_sigma', 'eq:columns', 'c_sigma <= ' + dec_up(c_sigma, D), dec_up(c_sigma, D), up_ok(c_sigma)),
          check('Z1_block', 'eq:columns', 'max_{i in K} c_i <= ' + dec_up(cb, D), dec_up(cb, D), up_ok(cb)),
          check('Z1_shell', 'eq:columns', 'max_{Theta<theta_i<=Theta+Theta_0} c_i <= ' + dec_up(cs, D), dec_up(cs, D), up_ok(cs)),
          check('Z1_far', 'eq:Z1-def', 'Z1_far <= ' + dec_up(Z1_far, D), dec_up(Z1_far, D), up_ok(Z1_far)),
          check('Z1', 'lem:Z1', 'Z1 <= ' + dec_up(Z1, D), dec_up(Z1, D), up_ok(Z1)),
          check('Z1_vs_table', 'tab:bounds', 'Z1 <= 0.443505 (value of the old Table)', dec_up(Z1, D), Z1 <= Fraction('0.443505')),
          check('tau', 'eq:Z1-def', 'tau_up^2 sigma_bar >= 1', dec_up(tau_up, 20), tau_up * tau_up * sig >= 1),
          check('row_weights', 'eq:columns', 'the row weights of every slice (B_sha256) equal those recomputed from the alpha used here',
                'equal', B_ok),
          check('slices_inputs', 'eq:columns', 'every slice read the Ubar, multiplier grid and alpha read here, and wrote the '
                'slice file read here (sha256)', 'equal', slices_ok)]
README = ('z1_final.py: exact rational upper bounds of the Z1 constants of eq:columns and eq:Z1-def (Theta=%d, Theta_0=%d): '
          'c_sigma, the maximum of c_i over the block columns (i in K, rows outside K) and over the shell columns '
          'Theta < theta_i <= Theta+Theta_0 (all rows), Z1_far, Z1 = max. Decimal strings are rounded up; the exact values are in '
          'the pickle. Matrix entries from kernel_int (two-limb grid G=%d, per-coefficient error <= 2^-(2G+1), included), weights '
          'beta on the grid 2^-%d (rounded up), theta bounded below by isqrt with L=%d. alpha source: %s%s.'
          % (Th, rho0, G, FB, LTH, kind, ' (PROVISIONAL: old binary64 alpha, not an exact upper bound)' if provisional else '')) + PROVENANCE_README
res = dict(readme=README, provisional=provisional, Theta=Th, rho0=rho0, G=G, FB=FB, LTH=LTH, FC=FC, block_columns=nK, shell_columns=nSh,
           B_sha256=bsha, vartheta=str(vth),
           **{k: dec_up(v) for k, v in vals.items()},
           Z1_block_argmax=list(cb_arg), Z1_shell_argmax=list(cs_arg),
           Mnorm=[dec_up(Mn[k]) for k in range(3)], m_tail=[dec_up(v) for v in mt],
           old_values=dict(Z1_block_max='0.126575 (s4_z1.json), 0.126576 in tab:bounds', Z1_shell_max='0.285778', Z1_far='0.443505', Z1='0.443505', c_sigma='8.73537e-11'),
           checks=checks, seconds=time.time() - T0)
pickle.dump(dict(vals, vartheta=vth, provisional=provisional), open(outp + '_z1.pkl', 'wb'))
res.update(output_files=records([outp + '_z1.pkl']), **PROV)
json.dump(res, open(outp + '_z1.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'input_files', 'code_sha256')}, indent=1))
