"""Step 4 (exact): Z1 of (eq:Z1-def): c_sigma, the shell columns c_i, Theta < theta_i <= Theta' = Theta + rho0 (all rows), the
block maximum from step 3, Z1_far, and Z1 = max.  Exact integer/rational arithmetic only.
usage: python step4_z1.py S2_DIR S3_DIR OUT_DIR [--procs N]"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, time, pickle, argparse
from fractions import Fraction
import rotlib as rl
import columns as cl

L_BITS = 160

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('s2dir'); ap.add_argument('s3dir'); ap.add_argument('outdir')
    ap.add_argument('--procs', type=int, default=1)
    a = ap.parse_args(); T0 = time.time()
    s2pkl = os.path.join(a.s2dir, 's2_exact.pkl'); s3pkl = os.path.join(a.s3dir, 's3_linear.pkl')
    pk = pickle.load(open(s2pkl, 'rb')); l3 = pickle.load(open(s3pkl, 'rb'))
    geo = rl.Geo(pk['s'], pk['E']); sig = pk['sig']; Th = pk['Theta']; rho0 = pk['rho0']; Tp = Th + rho0
    K = pk['K']; Kset = set(K); vth = l3['vth']
    pos = {k: i for i, k in enumerate(K)}
    rows_hi = 3 * Th + rho0
    rows = rl.rot_indices(geo, rows_hi)
    # beta_i (exact dyadic upper bounds): alpha_i |e_i|_1 = colB_i on K, |e_i|_1 inv_theta_hi(i) outside K
    beta = {}
    for k in rows:
        beta[k] = l3['colB'][pos[k]] if k in Kset else rl.e1(k) * geo.inv_theta_hi(k[1], k[2], L_BITS)
    LB = max(v.denominator.bit_length() - 1 for v in beta.values())
    beta_int = {}
    for k, v in beta.items():
        w = v * (1 << LB)
        if not (w.denominator == 1):
            raise RuntimeError('check failed: w.denominator == 1')
        beta_int[k] = int(w)
    shell = rl.rot_indices(geo, Tp, lo=Th)
    res_cols = cl.run_columns(shell, s2pkl, L_BITS, rows_hi, procs=a.procs, beta_int=beta_int, beta_L=LB)
    cs = {key: Fraction(tot, 1 << (S + lb)) / (rl.e1(key) * geo.theta_lo(key[1], key[2])) for key, S, sel, tot, lb, nnz, in_rot in res_cols}
    cs_max = max(cs.values()); cs_arg = max(cs, key=cs.get)
    # c_sigma = (1/vartheta) sum_{i not in K} beta_i |N_2(Xbar)_i|  (all nonzero coefficients of N_2, exact)
    c_sigma = sum(rl.e1(k) * geo.inv_theta_hi(k[1], k[2], L_BITS) * abs(v) for k, v in pk['N2'].items() if k not in Kset) / vth
    # Z1_far
    tau = geo.tau_hi()
    Mn = pk['Mnorm']; mt = pk['mtail']; amax = l3['alpha_max']
    Z1_far = (Mn[1] + tau * Mn[2] + Mn[0] / Tp) / Th + amax * (mt[1] + tau * mt[2] + mt[0] / Tp)
    cb = l3['cblk_max']
    Z1 = max(c_sigma, cb, cs_max, Z1_far)
    cols_in_rot = len(res_cols) == len(shell) and all(r[6] for r in res_cols)
    checks = [rl.check('rows', 'sec:rot-computation', 'rows theta <= 3 Theta + rho0 = 1900: 3507', str(len(rows)), len(rows) == 3507),
              rl.check('shell_columns', 'sec:rot-computation', 'shell columns Theta < theta <= Theta + rho0: 738', str(len(shell)), len(shell) == 738),
              rl.check('block_columns', 'sec:rot-computation', 'block columns in K: 923', str(len(K)), len(K) == 923),
              rl.check('columns_in_C_rot', 'sec:rot-computation', 'D e_j lies in C_rot for every computed column j (exact)', 'exact', cols_in_rot),
              rl.check('Z1_lt_1', 'thm:radii', 'Z1 < 1', rl.dec_up(Z1), Z1 < 1)]
    out = dict(Z1=Z1, c_sigma=c_sigma, cblk=cb, cshell=cs_max, Z1_far=Z1_far, tau=tau)
    pkl = os.path.join(a.outdir, 's4_z1.pkl'); pickle.dump(out, open(pkl, 'wb'))
    res = dict(readme='Step 4 (rot/step4_z1.py), exact integer/rational arithmetic only. Upper bounds (rounded up) of c_sigma, '
               'max of the block column sums c_i, i in K (rows outside K; from step 3), max of the shell column sums c_i, '
               'Theta < theta_i <= Theta + rho0 (all rows), Z1_far and Z1 = max (eq:Z1-def). Every column D e_j is an exact trigonometric '
               'polynomial checked to lie in C_rot, so the column sums run over all its nonzero coefficients. tau_upper >= sigma_bar^(-1/2).'
               + rl.PROVENANCE_README,
               Theta=Th, rho0=rho0, rows=len(rows), shell_columns=len(shell),
               c_sigma=rl.dec_up(c_sigma), Z1_block_max=rl.dec_up(cb), Z1_block_argmax=list(l3['cblk_arg']),
               Z1_shell_max=rl.dec_up(cs_max), Z1_shell_argmax=list(cs_arg), Z1_far=rl.dec_up(Z1_far), Z1=rl.dec_up(Z1),
               tau_upper=rl.dec_up(tau), M_norm=[rl.dec_up(v) for v in Mn], m_tail=[rl.dec_up(v) for v in mt],
               seconds=round(time.time() - T0, 1), checks=checks)
    res.update(output_files=rl.records([pkl]), **rl.provenance([s2pkl, s3pkl]))
    json.dump(res, open(os.path.join(a.outdir, 'step4_z1.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))

if __name__ == '__main__':
    main()
