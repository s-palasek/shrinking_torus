"""Step 4: the counting test of prop:count (paper, sec:index-computation) in one or more symmetry sectors.

Matrices (eq:BV, eq:Apm; basis psi_k = c_x(k1 x) c_t(k2 t), k in the sector with k1^2 + sigma_bar k2^2 <= Omega^2, Omega = K):
  A^+(nu) = Lambda diag(k1^2 + sigma_bar k2^2 - nu) + B_V,
  A^-(nu) = A^+(nu) - d^{-1} (B_{V^2} - B_V Lambda^{-1} B_V),   d = d_lo a power of two with 0 < d_lo <= Omega^2 - |V_0|_1 - nu,
with B_V, B_{V^2} built from the exact dyadic Fourier coefficients of V_0 and V_0^2 (step 2).

CERTIFIED PART (Arb ball arithmetic, python-flint, ctx.prec = 200; no floating-point error analysis anywhere):
  The exact integer matrices of B_V, B_V Lambda^{-1} (exact integer column scaling), B_{V^2}, the exact rational diagonal
  and the matrix Y (binary64 entries, converted exactly) are turned into ball matrices.  A^-(nu_s) and T = Y^T A Y are
  evaluated in ball arithmetic.  The dominance lemma of sec:index-computation is applied with B = T and F = 0:
  for every row i, |T_ii| > sum_{j != i} |T_ij| is decided by Arb comparisons (True only if it holds for every point of
  the balls), and a row whose diagonal ball contains 0 fails.  The number of negative eigenvalues of A is then the
  number of i with T_ii < 0.  The dominance margin min_i (|T_ii| - sum_{j!=i}|T_ij|) is reported as the exact lower
  endpoint of its ball.

NON-RIGOROUS INPUTS (floating point; the proof treats them as arbitrary data):
  - Y = generalised eigenvectors of the pencil (A^mid, Lambda) from LAPACK, where A^mid is a binary64 approximation of A;
  - nu_s = floor(64 c_s)/64, c_s = min(-theta^-, theta^+)/2 from the binary64 spectrum of the same matrices at nu = 0
    (any dyadic nu_s > 0 is admissible; delta_s > 0 is then checked exactly).
  delta_s = (1 - varpi) nu_s - eps_V - varpi |V_0|_1 and eps_hat(delta_s) = nu_s - delta_s are exact rationals.

NON-RIGOROUS CROSS-CHECK (float_crosscheck): binary64 eigenvalue counts of the same matrices, and the spectrum at nu = 0
against the preflight values (the spectrum file passed as preflight_spectrum.json, K = 140).
STORED Y: the congruence matrices are written to out_dir/Y_<sector>_plus.npy (for A^+(-nu_s)) and Y_<sector>_minus.npy
(for A^-(nu_s)), float64, C order; their sha256 is recorded in the sector JSON (Y_files).  With the option --Y-from DIR the
matrices are read from DIR/Y_<sector>_{plus,minus}.npy instead of being computed (the binary64 eigenvalues of the
cross-check are still computed), so that the identical Arb computation can be replayed on another machine.
usage: s4_sectors.py s2_prefix s3_eps.pkl K preflight_spectrum.json out_dir sector [sector ...] [--Y-from DIR]"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, pickle, time, math
from fractions import Fraction as Fr
import numpy as np, scipy, scipy.linalg
from common_idx import (SECTORS, MULLIKEN, M_EXPECTED, Z_ROT, sector_modes, dec_up, dec_down, provenance, file_record,
                        sha256_file, PROV_README)
from flint import arb, arb_mat, ctx
PREC = 200
ctx.prec = PREC
T0 = time.time()
def tic(m): print(m, round(time.time() - T0, 1), flush=True)


def exact_B(G, Mx, Nx, n, j, sx, st):
    """integer matrix B_int with B = B_int / 2^S: Vhat(n-n',j-j') + e_x Vhat(n+n',j-j') + e_t Vhat(n-n',j+j') + e_x e_t Vhat(n+n',j+j')."""
    dn = n[:, None] - n[None, :]; pn = n[:, None] + n[None, :]
    dj = j[:, None] - j[None, :]; pj = j[:, None] + j[None, :]
    if not (np.abs(pn).max() <= Mx and np.abs(pj).max() <= Nx):  # the stored window contains every needed mode
        raise RuntimeError('check failed: np.abs(pn).max() <= Mx and np.abs(pj).max() <= Nx')
    s_x = 1 if sx == 0 else -1; s_t = 1 if st == 0 else -1
    return (G[Mx + dn, Nx + dj] + s_x * G[Mx + pn, Nx + dj] + s_t * G[Mx + dn, Nx + pj] + (s_x * s_t) * G[Mx + pn, Nx + pj])


def to_float(Bint, S):
    """binary64 approximation (non-rigorous use only)."""
    D = 1 << S
    return np.array([int(v) / D for v in Bint.ravel()], dtype=np.float64).reshape(Bint.shape)


def pow2_floor(fr):
    """largest power of two <= fr (exact; the float log2 is only a starting guess)."""
    k = math.floor(math.log2(float(fr)))
    while Fr(2) ** (k + 1) <= fr: k += 1
    while Fr(2) ** k > fr: k -= 1
    return Fr(2) ** k


def arb_to_fr(x):
    """exact value of an exact arb (e.g. a ball endpoint) as a Fraction."""
    m, e = x.man_exp()
    m, e = int(m), int(e)
    return Fr(m) * (Fr(2) ** e)


def arb_from_fr(q):
    q = Fr(q)
    return arb(q.numerator) / arb(q.denominator)


def inertia_arb(Aarb, Y):
    """dominance lemma with B = Y^T A Y in Arb, F = 0. returns (ok, n_neg, margin_lower (Fraction or None), n_fail)."""
    n = Y.shape[0]
    Ya = arb_mat([[float(v) for v in row] for row in Y])                 # exact conversion of binary64 entries
    T = Ya.transpose() * (Aarb * Ya)
    ok = True; nneg = 0; nfail = 0; margin = None
    for i in range(n):
        s = arb(0)
        for k in range(n):
            if k != i:
                s += abs(T[i, k])
        di = T[i, i]
        good = bool(abs(di) > s) and (bool(di < 0) or bool(di > 0))
        if not good:
            ok = False; nfail += 1
        if di < 0:
            nneg += 1
        lo = arb_to_fr((abs(di) - s).lower())
        margin = lo if margin is None else min(margin, lo)
    return ok, nneg, margin, nfail


def arb_from_int(Bint, S, scale_cols=None):
    """arb matrix of Bint / 2^S; scale_cols: integer column multipliers applied exactly before conversion."""
    M = Bint if scale_cols is None else Bint * scale_cols[None, :]
    A = arb_mat([[int(v) for v in row] for row in M])
    return A * (arb(2) ** (-S))


def y_name(key, which):
    return f'Y_{key}_{which}.npy'


def load_Y(path, N):
    """a stored congruence matrix: float64, shape (N, N), finite entries."""
    Y = np.load(path, allow_pickle=False)
    if not (Y.dtype == np.float64 and Y.shape == (N, N) and np.all(np.isfinite(Y))):
        raise RuntimeError(f'{path}: not a finite float64 {N}x{N} matrix')
    return Y


def run_sector(key, P, Q, K, PRE, odir, ydir=None):
    t0 = time.time()
    sig = P['sig']
    eps, eta, Vl1 = Q['eps'], Q['eta'], Q['Vtrig_l1']
    Vmin = -Vl1
    VG, VS, VMx, VNx = P['Vtrig']['G'], P['Vtrig']['S'], P['Vtrig']['Mx'], P['Vtrig']['Nx']
    WG, WS, WMx, WNx = P['V2']['G'], P['V2']['S'], P['V2']['Mx'], P['V2']['Nx']
    cls, sx, st = SECTORS[key]
    m_s, z_s = M_EXPECTED[key], Z_ROT[key]
    modes = sector_modes(key, sig, K)
    n = np.array([a for a, b in modes], dtype=np.int64); j = np.array([b for a, b in modes], dtype=np.int64)
    N = len(modes)
    mu = np.where(n == 0, 2, 1) * np.where(j == 0, 2, 1)        # Lambda = diag(1, 2, 4)
    Bi = exact_B(VG, VMx, VNx, n, j, sx, st)
    B2i = exact_B(WG, WMx, WNx, n, j, sx, st)
    if not (np.array_equal(Bi, Bi.T) and np.array_equal(B2i, B2i.T)):
        raise RuntimeError('check failed: np.array_equal(Bi, Bi.T) and np.array_equal(B2i, B2i.T)')
    theta2 = [n_ * n_ + sig * j_ * j_ for n_, j_ in zip(n.tolist(), j.tolist())]   # exact Fractions
    checks = []
    def chk(name, ref, statement, value, ok):
        checks.append(dict(name=name, paper_ref=ref, statement=statement, value=value, **{'pass': bool(ok)}))

    # ---------- binary64 approximations: used only to choose nu_s and Y
    Bf = to_float(Bi, VS); B2f = to_float(B2i, WS)
    Dinv = 1.0 / mu
    C = (Bf * Dinv[None, :]) @ Bf
    def Aup_f(nu):
        Am = Bf.copy()
        for i in range(N):
            Am[i, i] = float(Fr(int(Bi[i, i]), 1 << VS) + int(mu[i]) * (theta2[i] - nu))
        return Am
    def Alow_f(nu, dlo):
        return Aup_f(nu) - (B2f - C) / float(dlo)
    M0 = np.diag(mu.astype(np.float64))
    d0 = Fr(K * K) + Vmin
    ev_up = scipy.linalg.eigh(Aup_f(Fr(0)), M0, eigvals_only=True)
    ev_low = scipy.linalg.eigh(Alow_f(Fr(0), pow2_floor(d0)), M0, eigvals_only=True)
    th_m = ev_up[m_s - 1] if m_s > 0 else -np.inf
    th_p = ev_low[m_s + z_s]
    c_s = 0.5 * min(-th_m, th_p)
    nu = Fr(math.floor(64 * c_s), 64)
    # ---------- exact shift arithmetic
    delta = (1 - eta) * nu - eps - eta * Vl1
    eps_hat = nu - delta
    chk('nu_positive', 'sec:index-computation', f'nu_s = {nu} > 0 (dyadic)', str(nu), nu > 0)
    chk('delta_positive', 'sec:index-computation', 'delta_s = (1-varpi) nu_s - eps_V - varpi |V_0|_1 > 0 (exact)',
        dec_down(delta, 17), delta > 0)
    chk('eps_hat_identity', 'eq:epshat', 'nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(|V_0|_1+delta))/(1-varpi)',
        dec_up(eps_hat, 17), eps_hat == (eps + eta * (Vl1 + delta)) / (1 - eta))
    dnu = Fr(K * K) + Vmin - nu
    dlo = pow2_floor(dnu) if dnu > 0 else Fr(0)
    chk('d_condition', 'prop:updown', f'0 < d = {dlo} <= Omega^2 - |V_0|_1 - nu_s', dec_down(dnu, 17), 0 < dlo <= dnu)
    if not (all(c['pass'] for c in checks)):
        raise RuntimeError('checks failed: %r' % ([c['name'] for c in checks if not c['pass']],))
    if not (dlo.denominator == 1):
        raise RuntimeError('check failed: dlo.denominator == 1')
    tic(f'{key}: dim {N}, c_s {c_s:.6f}, nu {nu}')
    # ---------- (i) n_-(A^+(-nu)) >= m   [Rayleigh-Ritz]
    num = -nu
    Am = Aup_f(num)
    if ydir is None:
        ev_m, Y = scipy.linalg.eigh(Am, M0)
    else:
        ev_m = scipy.linalg.eigh(Am, M0, eigvals_only=True)
        Y = load_Y(os.path.join(ydir, y_name(key, 'plus')), N)
    Aarb = arb_from_int(Bi, VS)
    for i in range(N):
        Aarb[i, i] = Aarb[i, i] + arb_from_fr(int(mu[i]) * (theta2[i] - num))
    ok_up, cnt_up, marg_up, fail_up = inertia_arb(Aarb, Y)
    tic(f'{key}: upper test')
    # ---------- (ii) n_-(A^-(nu)) <= m + z   [Schur complement]
    Al = Alow_f(nu, dlo)
    if ydir is None:
        ev_p, Y2 = scipy.linalg.eigh(Al, M0)
    else:
        ev_p = scipy.linalg.eigh(Al, M0, eigvals_only=True)
        Y2 = load_Y(os.path.join(ydir, y_name(key, 'minus')), N)
    # store Y (C order) so that the Arb computation below can be replayed with the identical matrices
    Y_files = {}
    for which, Ym in (('plus', Y), ('minus', Y2)):
        Ym = np.ascontiguousarray(Ym, dtype=np.float64)
        fp = os.path.join(odir, y_name(key, which))
        src = None if ydir is None else os.path.join(ydir, y_name(key, which))
        if src is None or os.path.abspath(src) != os.path.abspath(fp):
            np.save(fp, Ym, allow_pickle=False)
        Y_files[y_name(key, which)] = file_record(fp)
        if src is not None:
            if not (sha256_file(src) == sha256_file(fp) or np.array_equal(load_Y(fp, N), load_Y(src, N))):
                raise RuntimeError('check failed: sha256_file(src) == sha256_file(fp) or np.array_equal(load_Y(fp, N), load_Y(src, N))')
    Y_source = 'computed (LAPACK, scipy.linalg.eigh)' if ydir is None else 'read from stored files (--Y-from)'
    Barb = arb_from_int(Bi, VS)
    BDarb = arb_from_int(Bi, VS + 2, scale_cols=(4 // mu).astype(object))      # B_V Lambda^{-1}, exact
    B2arb = arb_from_int(B2i, WS)
    Larb = arb_from_int(Bi, VS)
    for i in range(N):
        Larb[i, i] = Larb[i, i] + arb_from_fr(int(mu[i]) * (theta2[i] - nu))
    Larb = Larb - (B2arb - BDarb * Barb) * (arb(1) / arb(int(dlo)))
    ok_low, cnt_low, marg_low, fail_low = inertia_arb(Larb, Y2)
    tic(f'{key}: lower test')
    lab = MULLIKEN[key]
    chk('dominance_upper', 'eq:dominance', f"Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb ({lab})",
        dec_down(marg_up, 12), ok_up)
    chk('count_upper', 'eq:tests', f"n_-(A^+(-nu_s)) = {cnt_up} >= m_s = {m_s} in {lab}", cnt_up, ok_up and cnt_up >= m_s)
    chk('dominance_lower', 'eq:dominance', f"Y^T A^-(nu_s) Y strictly diagonally dominant in Arb ({lab})",
        dec_down(marg_low, 12), ok_low)
    chk('count_lower', 'eq:tests', f"n_-(A^-(nu_s)) = {cnt_low} <= m_s + z_s = {m_s + z_s} in {lab}", cnt_low,
        ok_low and cnt_low <= m_s + z_s)
    passed = all(c['pass'] for c in checks)
    pre = PRE['galerkin']['140.0'][key]['flat']
    nz = PRE['summary'][key]
    cross = dict(readme='NOT rigorous: binary64 LAPACK eigenvalues of binary64 approximations of the same matrices.',
                 float_count_upper=int((ev_m < 0).sum()), float_count_lower=int((ev_p < 0).sum()),
                 float_counts_agree_with_arb=bool(int((ev_m < 0).sum()) == cnt_up and int((ev_p < 0).sum()) == cnt_low),
                 min_abs_eig_upper=float(np.abs(ev_m).min()), min_abs_eig_lower=float(np.abs(ev_p).min()),
                 ritz_K_up_nu0_lowest=[float(v) for v in ev_up[:8]], schur_low_nu0_lowest=[float(v) for v in ev_low[:8]],
                 preflight_flat_K140=[float(v) for v in pre[:8]],
                 max_abs_diff_lowest6_vs_preflight=float(np.max(np.abs(ev_up[:6] - np.array(pre[:6])))),
                 preflight_counts=dict(n_negative=nz['n_negative'], n_zero=nz['n_zero']),
                 shift_choice=dict(c_s=float(c_s), theta_minus=(None if m_s == 0 else float(th_m)), theta_plus=float(th_p)))
    res = dict(
        readme=("Counting test of prop:count (paper, sec:index-computation) in one symmetry sector (index/s4_sectors.py). "
                "Basis c_x(k1 x) c_t(k2 t), k in the sector, k1^2 + sigma_bar k2^2 <= Omega^2 (Omega = K). nu = nu_s (dyadic), "
                "delta = delta_s, eps_hat = nu - delta (exact rationals; decimals rounded down for delta, up for eps_hat). "
                "count_upper = n_-(A^+(-nu_s)) (Rayleigh-Ritz), count_lower = n_-(A^-(nu_s)) (Schur), both certified by the "
                "dominance lemma applied to Y^T A Y evaluated in Arb ball arithmetic at prec_bits bits with F = 0; "
                "margin_*_lower is the exact lower endpoint of min_i(|T_ii| - sum_{j!=i}|T_ij|), rounded down. No floating-point "
                "error analysis is used; Y and nu_s come from binary64 computations and are arbitrary data for the proof. "
                "Y_files gives path, sha256 and size of the stored congruence matrices Y (float64 .npy, plus = A^+(-nu_s), "
                "minus = A^-(nu_s)); Y_source says whether they were computed in this run or read from such files. "
                "If passed: S_* restricted to the sector has exactly m eigenvalues below -delta, the eigenvalue 0 with "
                "multiplicity exactly z, and no other eigenvalue in [-delta, delta). float_crosscheck is NOT rigorous." + PROV_README),
        sector=key, mulliken=lab,
        basis=dict(n_mod3=('0' if cls == 'A' else 'nonzero'), x=('cos' if sx == 0 else 'sin'), t=('cos' if st == 0 else 'sin')),
        multiplicity_in_full_problem=(1 if cls == 'A' else 2), m=m_s, z=z_s, K=K, dim=N, prec_bits=PREC,
        eps=dec_up(eps, 17), eta=dec_up(eta, 17), Vtrig_l1=dec_up(Vl1, 17),
        nu=str(nu), delta_lower=dec_down(delta, 17), eps_hat=dec_up(eps_hat, 17),
        d_nu_plus_lower=dec_down(dnu, 17), d_lo=str(dlo),
        count_upper=cnt_up, count_lower=cnt_low,
        arb_dominance_upper=ok_up, arb_dominance_lower=ok_low, arb_rows_failing=[fail_up, fail_low],
        margin_upper_lower=dec_down(marg_up, 12), margin_lower_lower=dec_down(marg_low, 12),
        Y_files=Y_files, Y_source=Y_source,
        checks=checks, passed=bool(passed), float_crosscheck=cross, seconds=time.time() - t0)
    return res


if __name__ == '__main__':
    argv = sys.argv[1:]
    ydir = None
    if '--Y-from' in argv:
        i = argv.index('--Y-from'); ydir = argv[i + 1]; del argv[i:i + 2]
        if not (os.path.isdir(ydir)):
            raise RuntimeError(f'--Y-from {ydir}: not a directory')
    p2, p3, K, prefl, odir = argv[0], argv[1], int(argv[2]), argv[3], argv[4]
    keys = argv[5:]
    if not (keys and all(k in SECTORS for k in keys)):
        raise RuntimeError(f'unknown sector in {keys}')
    os.makedirs(odir, exist_ok=True)
    P = pickle.load(open(p2 + '_exact.pkl', 'rb')); Q = pickle.load(open(p3, 'rb'))
    if not (Q['sigma_bar'] == P['sig'] and Q['Vtrig_l1'] == P['E']['Vtrig_l1']):
        raise RuntimeError("check failed: Q['sigma_bar'] == P['sig'] and Q['Vtrig_l1'] == P['E']['Vtrig_l1']")
    PRE = json.load(open(prefl))
    summary = {}
    for key in keys:
        res = run_sector(key, P, Q, K, PRE, odir, ydir)
        res.update(**provenance([p2 + '_exact.pkl', p3, prefl]))
        json.dump(res, open(os.path.join(odir, f'sector_{key}.json'), 'w'), indent=1)
        summary[key] = dict(dim=res['dim'], nu=res['nu'], counts=(res['count_upper'], res['count_lower']),
                            margins=(res['margin_upper_lower'], res['margin_lower_lower']), passed=res['passed'])
        tic(f"{key}: passed={res['passed']} counts {res['count_upper']} {res['count_lower']}")
    print(json.dumps(summary, indent=1))
