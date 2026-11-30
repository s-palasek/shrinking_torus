"""Step 3 (exact): DF_K, Z0 = ||I - A_K DF_K||, alpha_eta, alpha_i, alpha_max (with 1/Theta_+), alpha_tt (with 1/sigma_bar),
Y0 (eq:Y0-def), and the block column sums c_i, i in K, of (eq:columns).  Exact integer/rational arithmetic only.

A_K is the binary64 matrix s3_AK.npy computed by the earlier floating-point pipeline, used EXACTLY: every entry is
converted with float.as_integer_ratio, so A_K = A_int / 2^qA with an integer matrix A_int.  DF_K = DF_int / 2^S with an
integer matrix DF_int (all entries are dyadic rationals).  A_K DF_K is the exact FLINT fmpz_mat product.
vartheta is a fixed binary64 number (the definition of the norm), passed as a hex string.
usage: python step3_linear.py S2_DIR AK_NPY OUT_DIR [--vartheta-hex 0x1.a7408c011a023p+3] [--procs N]"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, time, pickle, argparse
from fractions import Fraction
import numpy as np
from flint import fmpz_mat, fmpz
import rotlib as rl
import columns as cl

L_BITS = 160

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('s2dir'); ap.add_argument('ak'); ap.add_argument('outdir')
    ap.add_argument('--vartheta-hex', default='0x1.a7408c011a023p+3'); ap.add_argument('--procs', type=int, default=1)
    a = ap.parse_args(); T0 = time.time()
    def tic(m): print(m, round(time.time() - T0, 1), flush=True)
    s2pkl = os.path.join(a.s2dir, 's2_exact.pkl')
    pk = pickle.load(open(s2pkl, 'rb'))
    geo = rl.Geo(pk['s'], pk['E']); sig = pk['sig']; Th = pk['Theta']
    K = pk['K']; nX = len(K); n = nX + 1; pos = {k: i for i, k in enumerate(K)}
    vth = rl.read_hex(a.vartheta_hex)
    if not (vth > 0):
        raise RuntimeError('check failed: vth > 0')
    checks = []
    # ---------------- columns D e_j, j in K (exact), block column sums over rows outside K
    res_cols = cl.run_columns(K, s2pkl, L_BITS, 3 * Th, procs=a.procs, want_K=True)
    tic('columns in K done')
    # ---------------- DF_K exactly
    ent = {}                        # (i, j) -> Fraction
    for key, S, sel, tot, LB, nnz, in_rot in res_cols:
        j = pos[key]
        for k, v in sel.items():
            ent[pos[k], j] = Fraction(-v, 1 << S)
    for j, key in enumerate(K):
        ent[j, j] = ent.get((j, j), Fraction(0)) - geo.theta2(key[1], key[2])
    for k, v in pk['G2'].items():
        if k in pos: ent[pos[k], nX] = v
    for k, v in pk['deta'].items():
        ent[nX, pos[k]] = v
    ent[nX, nX] = pk['deta_sigma']
    SDF = max(v.denominator.bit_length() - 1 for v in ent.values())
    for v in ent.values():
        if not ((1 << SDF) % v.denominator == 0):
            raise RuntimeError('check failed: (1 << SDF) % v.denominator == 0')
    DFi = fmpz_mat(n, n)
    for (i, j), v in ent.items():
        DFi[i, j] = int(v * (1 << SDF))
    tic('DF_K assembled, S = %d' % SDF)
    # ---------------- A_K exactly
    AK = np.load(a.ak)
    if not (AK.shape == (n, n) and np.all(np.isfinite(AK))):
        raise RuntimeError('check failed: AK.shape == (n, n) and np.all(np.isfinite(AK))')
    rat = [[x.as_integer_ratio() for x in row] for row in AK.tolist()]
    qA = max(d.bit_length() - 1 for row in rat for _, d in row)
    Ai = fmpz_mat(n, n)
    for i, row in enumerate(rat):
        for j, (nu, d) in enumerate(row):
            Ai[i, j] = nu * ((1 << qA) // d)
    tic('A_K converted exactly, qA = %d' % qA)
    P = Ai * DFi
    tic('exact product A_K DF_K')
    # ---------------- weights (dyadic bounds)
    keysX = K
    th_hi = [geo.theta_hi(k[1], k[2]) for k in keysX]; th_lo = [geo.theta_lo(k[1], k[2]) for k in keysX]
    w_hi = [rl.e1(k) * t for k, t in zip(keysX, th_hi)] + [vth]
    w_lo = [rl.e1(k) * t for k, t in zip(keysX, th_lo)] + [vth]
    Ew = max(v.denominator.bit_length() - 1 for v in w_hi)
    Wrow = fmpz_mat(1, n, [int(v * (1 << Ew)) for v in w_hi])
    for v in w_hi:
        if not ((v * (1 << Ew)).denominator == 1):
            raise RuntimeError('check failed: (v * (1 << Ew)).denominator == 1')
    # ---------------- alpha: colB_j = sum_i omega_i^hi |A_ij|  (upper bound of ||A_K (0, e_j)||_X resp. ||A_K (1,0)||_X)
    Aabs = fmpz_mat(n, n, [abs(int(x)) for x in Ai.entries()])
    cB = Wrow * Aabs
    colB = [Fraction(int(cB[0, j]), 1 << (Ew + qA)) for j in range(n)]
    alpha = {k: colB[i] / rl.e1(k) for i, k in enumerate(keysX)}
    alpha_eta = colB[nX]
    # Theta_+ = min theta over I_rot minus K (exact): candidates Theta < theta <= Theta + 3
    E_ = rl.rot_indices(geo, Th + 3, lo=Th)
    tp2 = min(geo.theta2(k[1], k[2]) for k in E_)
    kp = [k for k in E_ if geo.theta2(k[1], k[2]) == tp2][0]
    Tp_lo = geo.theta_lo(kp[1], kp[2]); inv_Tp = geo.inv_theta_hi(kp[1], kp[2], L_BITS)
    amax_K = max(alpha.values()); arg_amax = max(alpha, key=alpha.get)
    alpha_max = max(amax_K, inv_Tp)
    att_K = max(k[2] ** 2 * alpha[k] * geo.inv_theta_hi(k[1], k[2], L_BITS) for k in keysX)
    alpha_tt = max(att_K, 1 / sig)
    tic('alphas')
    # ---------------- Z0 = max_j (1/omega_j) sum_i omega_i |(I - A_K DF_K)_ij|
    D = 1 << (qA + SDF)
    Eabs = fmpz_mat(n, n, [abs((D if i == j else 0) - int(P[i, j])) for i in range(n) for j in range(n)])
    cZ = Wrow * Eabs
    Z0col = [Fraction(int(cZ[0, j]), 1 << (Ew + qA + SDF)) / w_lo[j] for j in range(n)]
    Z0 = max(Z0col); jZ0 = Z0col.index(Z0)
    tic('Z0 = %s' % rl.dec_up(Z0, 6))
    # ---------------- Y0 = alpha_eta |eta| + sum_{i in K} beta_i |N_i| + sum_{i not in K} |e_i|_1/theta_i |N_i|
    Y0_blk = alpha_eta * abs(pk['eta']) + sum(colB[pos[k]] * abs(v) for k, v in pk['N'].items() if k in pos)
    Y0_tail = sum(rl.e1(k) * geo.inv_theta_hi(k[1], k[2], L_BITS) * abs(v) for k, v in pk['N'].items() if k not in pos)
    Y0 = Y0_blk + Y0_tail
    # ---------------- block column sums c_i (i in K): (1/omega_i) sum_{i' not in K} beta_i' |D_i'i|
    cblk = {}
    for key, S, sel, tot, LB, nnz, in_rot in res_cols:
        cblk[key] = Fraction(tot, 1 << (S + LB)) / (rl.e1(key) * geo.theta_lo(key[1], key[2]))
    cb_max = max(cblk.values()); cb_arg = max(cblk, key=cblk.get)
    max_nnz = max(r[5] for r in res_cols)
    # ---------------- non-rigorous float sanity checks (not part of the proof)
    DFf = np.zeros((n, n))
    for (i, j), v in ent.items(): DFf[i, j] = float(v)
    resid_float = float(np.abs(AK @ DFf - np.eye(n)).max())
    checks.append(rl.check('Z0_lt_1', 'lem:A', 'Z0 = ||I - A_K DF_K|| < 1 (so A_rot is injective)', rl.dec_up(Z0), Z0 < 1))
    checks.append(rl.check('sigma_bar_ge_1', 'sec:functional', 'sigma_bar_rot >= 1', rl.dec_down(sig), sig >= 1))
    checks.append(rl.check('Theta_plus', 'tab:rot-bounds', 'Theta_+ >= 500.632', rl.dec_down(Tp_lo), Tp_lo >= Fraction('500.632')))
    checks.append(rl.check('unknowns', 'sec:rot-computation', '|K_rot| + 1 = 924', str(n), n == 924))
    out = dict(K=K, vth=vth, alpha=alpha, alpha_eta=alpha_eta, alpha_max=alpha_max, alpha_tt=alpha_tt, Z0=Z0, Y0=Y0,
               Y0_blk=Y0_blk, Y0_tail=Y0_tail, cblk_max=cb_max, cblk_arg=cb_arg, Theta_plus_lo=Tp_lo, inv_Theta_plus_hi=inv_Tp,
               colB=colB, qA=qA, SDF=SDF)
    pkl = os.path.join(a.outdir, 's3_linear.pkl'); pickle.dump(out, open(pkl, 'wb'))
    res = dict(readme='Step 3 (rot/step3_linear.py), exact integer/rational arithmetic only. DF_K = Pi DF(Ubar_rot) Pi exactly '
               '(columns D e_j computed as exact trigonometric polynomials, entries dyadic, common denominator 2^S_DF). A_K = the binary64 '
               'matrix AK_file used exactly (A_K = A_int/2^qA). Z0 = max_j (1/omega_j) sum_i omega_i |(I - A_K DF_K)_ij| with exact dyadic '
               'bounds omega^hi (numerator) and omega^lo (denominator) of omega_i = |e_i|_1 theta_i (integer square root). '
               'alpha_eta = ||A_K(1,0)||_X, alpha_i = ||A_K(0,e_i)||_X/|e_i|_1 (with omega^hi), alpha_max = max(max alpha_i, 1/Theta_+), '
               'alpha_tt = max(max k_2^2 alpha_i/theta_i, 1/sigma_bar), Y0 of (eq:Y0-def), and Z1_block_max = max_{i in K} c_i of '
               '(eq:columns). All values rounded up except lower bounds (rounded down).' + rl.PROVENANCE_README,
               Theta=Th, unknowns=n, AK_file=os.path.abspath(a.ak), AK_sha256=rl.sha256_file(a.ak), AK_exact_denominator_log2=qA,
               DF_denominator_log2=SDF, vartheta_hex=a.vartheta_hex, vartheta=repr(float(vth)),
               Z0=rl.dec_up(Z0), Z0_argmax=list(K[jZ0]) if jZ0 < nX else 'sigma',
               Y0=rl.dec_up(Y0), Y0_block=rl.dec_up(Y0_blk), Y0_tail=rl.dec_up(Y0_tail),
               alpha_max=rl.dec_up(alpha_max), alpha_max_K=rl.dec_up(amax_K), alpha_argmax=list(arg_amax), alpha_eta=rl.dec_up(alpha_eta),
               alpha_tt=rl.dec_up(alpha_tt), Theta_plus_lower=rl.dec_down(Tp_lo), Theta_plus_attained_at=list(kp),
               Z1_block_max=rl.dec_up(cb_max), Z1_block_argmax=list(cb_arg), max_nonzero_rows_per_column=max_nnz,
               float_check_nonrigorous=dict(max_abs_AK_DF_minus_I=resid_float),
               seconds=round(time.time() - T0, 1), checks=checks)
    res.update(output_files=rl.records([pkl]), **rl.provenance([s2pkl, a.ak]))
    json.dump(res, open(os.path.join(a.outdir, 'step3_linear.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))

if __name__ == '__main__':
    main()
