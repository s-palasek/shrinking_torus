"""Exact alpha constants (eq:constants) and Y0 (eq:Y0-def) for A' = diag(2^-S) Ahat.  Step script.

v_l = sum_r omega_r |A'_rl| = ||A'(0,e_l)||_X (l in K) resp. ||A'(1,0)||_X (l = eta), with omega_r = |e_r|_1 theta_r
(r in K) and omega_sigma = vartheta.  Exact upper bound: V_l = sum_r Wr 2^(Smax-S_r) |Ahat_rl| (FLINT products over row
blocks), Wr = |e_r| thetahi_r >= omega_r 2^g (isqrt), W_sigma = ceil(vartheta 2^g); v_l <= V_l / 2^(g+Smax).
Then (all exact rationals):
  alpha_eta = v_eta,  alpha_i = v_i/|e_i|_1,  beta_i = v_i (i in K),  alpha_max = max(max alpha_i, 1/Theta_+),
  alpha_tt = max(max_i n_i^2 alpha_i/theta_i, 1/sigma_bar)  (k_2(i) = n_i),
  Y0 = alpha_eta |eta(Ubar)| + sum_{i in K} v_i |N(Ubar)_i| + sum_{i not in K, theta_i <= 3 Theta} |e_i|_1 |N(Ubar)_i| / theta_i
(N(Ubar) vanishes for theta > 3 Theta, verified in ex_step2).  1/theta_i is bounded above by 2^h / thetalo_i (isqrt, h = 64 bits)
and every tail term is rounded up to the grid 2^-256 before summation.
The sha256 of the whole file Ahat (npy header and the row blocks, read once) and of the int64 bytes of every block of
--rb rows are recorded (Ahat_sha256, Ahat_block_sha256); ex_z0_reduce.py compares them with the Z0 tiles and with
aprime_aprime.json.
usage: ex_alpha.py --ahat F --S F --s2 F --ubar F --vartheta-hex H --out PREFIX [--threads k] [--g 40]
outputs: PREFIX_alpha.pkl (exact: V, alpha, vartheta, keys, ...), PREFIX_alpha.json (decimals, checks)"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, time, json, pickle, argparse, hashlib
from fractions import Fraction
from math import isqrt
import numpy as np
import exlin as L
import flintmat as fm

T00 = time.time()
def tic(m): print(m, round(time.time() - T00, 1), flush=True)
ap = argparse.ArgumentParser()
for a in ('--ahat', '--S', '--s2', '--ubar', '--vartheta-hex', '--out'):
    ap.add_argument(a, required=True)
ap.add_argument('--threads', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', '1')))
ap.add_argument('--g', type=int, default=40); ap.add_argument('--rb', type=int, default=4096)
A_ = ap.parse_args()
fm.set_threads(A_.threads); g = A_.g
U_ = json.load(open(A_.ubar)); sig = L.sigma_from_hex(U_['sigma_bar_hex']); Th = U_['Theta']
vth = L.sigma_from_hex(A_.vartheta_hex)
s2 = pickle.load(open(A_.s2, 'rb'))
Ks = L.index_set(sig, Th); p, nn, e = L.flat(Ks); nX = p.size; n = nX + 1
keys = [('z', int(a), int(b)) for a, b in zip(Ks['zp'], Ks['zn'])] + [('w', int(a), int(b)) for a, b in zip(Ks['wp'], Ks['wn'])]
assert keys == s2['K_keys']
thlo, thhi = L.theta_grid(p, nn, sig, g)
Wrow = [int(a) * int(b) for a, b in zip(e, thhi)] + [L.ceil_div(vth.numerator << g, vth.denominator)]
S = np.load(A_.S); assert S.shape == (n,); Smax = int(S.max())
Ah = np.load(A_.ahat, mmap_mode='r'); assert Ah.shape == (n, n) and Ah.dtype == np.int64 and Ah.flags['C_CONTIGUOUS']
if os.path.getsize(A_.ahat) != Ah.offset + 8 * n * n:
    raise RuntimeError('Ahat file is not header + n^2 int64 words')
hfile = hashlib.sha256()
with open(A_.ahat, 'rb') as fh:
    hfile.update(fh.read(Ah.offset))                 # npy header; the data follow in row-major order
block_sha = []
V = [0] * n
for r0 in range(0, n, A_.rb):
    r1 = min(n, r0 + A_.rb); R = r1 - r0
    raw = np.ascontiguousarray(Ah[r0:r1])
    hfile.update(raw.data); block_sha.append([r0, r1, hashlib.sha256(raw.data).hexdigest()])
    blk = np.abs(raw); del raw
    if not int(blk.max()) <= fm.COEFF_MAX:
        raise RuntimeError('|Ahat| > COEFF_MAX')
    M = fm.from_int64(blk); del blk
    w = fm.Mat(1, R)
    for i in range(R):
        w.set_big(0, i, Wrow[r0 + i] << (Smax - int(S[r0 + i])))
    P = fm.mul(w, M); M.free(); w.free()
    for l in range(n):
        V[l] += P.get_int(0, l)
    P.free()
    tic('rows %d..%d' % (r0, r1))
ahat_sha256 = hfile.hexdigest()
tic('Ahat sha256 %s' % ahat_sha256)
Dv = 1 << (g + Smax)
v = [Fraction(x, Dv) for x in V]
alpha = [v[i] / int(e[i]) for i in range(nX)]
alpha_eta = v[nX]
# Theta_+ = min theta outside K: exact min of theta^2 over Theta < theta <= Theta + 3 (nonempty), lower bound by isqrt
Ex = L.index_set(sig, Th + 3, lo=Th); pe, ne, _ = L.flat(Ex)
t2min = min(Fraction(int(a) * int(a)) + sig * int(b) * int(b) for a, b in zip(pe, ne))
if not t2min > Th * Th:
    raise RuntimeError('Theta_+ <= Theta')
h = 64
tp_lo = isqrt((t2min.numerator << (2 * h)) // t2min.denominator)      # tp_lo 2^-h <= Theta_+
inv_Tp = Fraction(1 << h, tp_lo)
amax_K = max(alpha); iarg = alpha.index(amax_K)
alpha_max = max(amax_K, inv_Tp)
# alpha_tt
att = [Fraction(int(nn[i]) ** 2 * (1 << g), int(thlo[i])) * alpha[i] for i in range(nX)]
att_K = max(att)
alpha_tt = max(att_K, 1 / sig)
# Y0
Nmap = dict(zip(s2['R3_keys'], s2['Nred']))
Y0_block = alpha_eta * abs(s2['eta']) + sum(v[i] * abs(Nmap.get(k, Fraction(0))) for i, k in enumerate(keys))
Kset = set(keys)
tk = [(k, val) for k, val in zip(s2['R3_keys'], s2['Nred']) if k not in Kset and val != 0]
tp_ = np.array([k[1] for k, _ in tk], dtype=np.int64); tn_ = np.array([k[2] for k, _ in tk], dtype=np.int64)
tlo, _ = L.theta_grid(tp_, tn_, sig, h)
GY = 256
tot = 0
for (k, val), tl in zip(tk, tlo):
    ee = 2 if k[0] == 'z' else 1
    a = abs(val)
    tot += L.ceil_div(ee * a.numerator << (h + GY), a.denominator * int(tl))
Y0_tail = Fraction(tot, 1 << GY)
Y0 = Y0_block + Y0_tail
vnorm = sum(v)
tic('constants')
pickle.dump(dict(readme='Exact upper bounds (Fractions) from ex_alpha.py for A\' = diag(2^-S) Ahat: V (ints, v_l <= V_l/2^(g+Smax), '
                 'l in residual order [K..., eta]), alpha[i] (i in K, order of keys) = upper bound of alpha_i, beta = alpha_i |e_i|_1 = v_i, '
                 'alpha_eta, alpha_max, alpha_tt, inv_Theta_plus (>= 1/Theta_+), Y0 (with Y0_block, Y0_tail), vnorm >= ||v||_1, vartheta '
                 '(exact), keys (K order), Ahat_sha256 (whole file), Ahat_block_sha256 ([r0, r1, sha256 of the int64 bytes of rows '
                 'r0..r1-1]).',
                 V=V, g=g, Smax=Smax, alpha=alpha, beta=v[:nX], alpha_eta=alpha_eta, alpha_max=alpha_max, alpha_tt=alpha_tt,
                 inv_Theta_plus=inv_Tp, Y0=Y0, Y0_block=Y0_block, Y0_tail=Y0_tail, vnorm=vnorm, vartheta=vth, keys=keys,
                 sigma_bar=sig, Ahat_sha256=ahat_sha256, Ahat_block_sha256=block_sha, S_sha256=L.sha256_file(A_.S)),
            open(A_.out + '_alpha.pkl', 'wb'), protocol=4)
D = L.dec_up
def up_ok(x):                      # the decimal written is >= the exact bound
    return Fraction(D(x)) >= x
checks = [L.check('alpha_eta', 'eq:constants', 'alpha_eta <= value', D(alpha_eta), up_ok(alpha_eta)),
          L.check('alpha_max', 'eq:constants', 'alpha_max = max(max_K alpha_i, 1/Theta_+) <= value', D(alpha_max), up_ok(alpha_max)),
          L.check('alpha_tt', 'eq:constants', 'alpha_tt <= value', D(alpha_tt), up_ok(alpha_tt)),
          L.check('Theta_plus', 'eq:constants', 'Theta_+ >= value', L.dec_down(Fraction(tp_lo, 1 << h)), Fraction(tp_lo, 1 << h) > Th),
          L.check('Y0', 'eq:Y0-def', 'Y0 <= value', D(Y0), up_ok(Y0))]
res = dict(readme='alpha constants (eq:constants) and Y0 (eq:Y0-def), exact upper bounds rounded up to decimals, for A\' = diag(2^-S) Ahat '
           '(ex_alpha.py, see docstring). alpha_argmax = (p, n) of the maximizing alpha_i. vnorm = ||v||_1 = sum of all '
           'column norms of A\' (used in the Z0 error term).' + L.PROVENANCE_README,
           g=g, Smax=Smax, vartheta_hex=A_.vartheta_hex, alpha_eta=D(alpha_eta), alpha_max_K=D(amax_K), alpha_argmax=[int(p[iarg]), int(nn[iarg])],
           inv_Theta_plus=D(inv_Tp), Theta_plus_lower=L.dec_down(Fraction(tp_lo, 1 << h)), alpha_max=D(alpha_max),
           alpha_tt_K=D(att_K), alpha_tt=D(alpha_tt), Y0=D(Y0), Y0_block=D(Y0_block), Y0_tail=D(Y0_tail), vnorm=D(vnorm),
           Ahat_sha256=ahat_sha256,
           checks=checks, seconds=round(time.time() - T00, 1))
res.update(**L.provenance([A_.S, A_.s2, A_.ubar], [A_.out + '_alpha.pkl']))
res['input_files']['Ahat'] = dict(path=os.path.abspath(A_.ahat), sha256=ahat_sha256, bytes=os.path.getsize(A_.ahat),
                                  block_sha256=block_sha)
L.dump_json(res, A_.out + '_alpha.json')
print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))
