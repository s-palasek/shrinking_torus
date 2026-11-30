"""Float-free post-processing certificate (replaces step 6 of the earlier floating-point pipeline).  Driver; the
mathematics is in postlib.py.  All bounds are exact rationals or Arb balls (see postlib.py); floats appear only in the
optional, non-rigorous cross-check fields named *_float_nonrigorous.

usage:
  python post.py --ubar UBAR.json --radii RADII.json --out OUT.json [--quantities Q.json] [--case auto|d3|rot]
                 [--grid Lx,Lt] [--nodes Nx,Nt] [--strip 1/20] [--prec 128] [--threads N] [--r0 S] [--vartheta S]

RADII is the existence certificate (JSON with keys r_min, vartheta, ubar_sha256; or an s5.pkl of the earlier pipeline with exact
Fractions rmin, vth).  r0 is taken to be the value of r_min_exact, or of r_min if there is no r_min_exact.  A decimal
string is read as the exact decimal it denotes, and [num, den] and {"num": .., "den": ..} are exact fractions.  Existence
certificates either round r_min upward or give the exact point at which p(r) < 0 was verified, so r0 is a valid radius,
which is all that is used.  The output field r0_used records the key, the exact value and the radii at which p < 0 was
verified.  vartheta: 'vartheta_exact' (p/q) or 'vartheta_hex' are exact; a decimal 'vartheta' is enclosed in
d(1 -+ 2^-52), which contains d and the binary64 number nearest to d, so either reading of the certificate is covered.
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import argparse, glob, hashlib, json, os, pickle, sys, time
from fractions import Fraction as Fr
from flint import arb, ctx
import postlib as L

T0 = time.time()
def tic(m):
    print('[%7.1f s] %s' % (time.time() - T0, m), flush=True)

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()

def file_record(path):
    return dict(path=path, sha256=sha256_file(path), bytes=os.path.getsize(path))

def code_sha256():
    d = os.path.dirname(os.path.abspath(__file__))
    fs = sorted(glob.glob(os.path.join(d, '*.py')) + glob.glob(os.path.join(d, '*.slurm')) + glob.glob(os.path.join(d, '*.sh')))
    return {os.path.basename(f): sha256_file(f) for f in fs}

def load_radii(path, r0_cli=None, vth_cli=None):
    """returns (r0, vartheta lower bound, vartheta upper bound, record dict, ubar_sha256 or None); all exact."""
    rec = {}
    if path.endswith('.pkl'):
        rr = pickle.load(open(path, 'rb'))
        r0 = Fr(rr['rmin']); vlo = vhi = Fr(rr['vth']); ush = None
        rec.update(r0_key='rmin', r0_source='pickle rmin (exact Fraction)', vartheta_source='pickle vth (exact Fraction)')
    else:
        R = json.load(open(path)); ush = R.get('ubar_sha256')
        for k in ('r_min_exact', 'r_min'):
            if k in R:
                r0 = L.parse_number(R[k]); rec['r0_source'] = 'key %s = %s (exact reading)' % (k, R[k]); rec['r0_key'] = k; break
        else:
            raise KeyError('no r_min in ' + path)
        if 'vartheta_exact' in R or 'vartheta_hex' in R:
            k = 'vartheta_exact' if 'vartheta_exact' in R else 'vartheta_hex'
            vlo = vhi = L.parse_number(R[k]); rec['vartheta_source'] = 'key %s = %s (exact)' % (k, R[k])
        else:
            s = str(R['vartheta']).strip()
            v = L.parse_number(s)
            if 'x' in s.lower() or '/' in s:
                vlo = vhi = v; rec['vartheta_source'] = 'key vartheta = %s (exact)' % s
            else:
                vlo, vhi = v * (1 - Fr(1, 2 ** 52)), v * (1 + Fr(1, 2 ** 52))
                rec['vartheta_source'] = 'key vartheta = %s (decimal; enclosed in d(1 -+ 2^-52))' % s
    if r0_cli is not None:
        r0 = L.parse_number(r0_cli); rec['r0_source'] = 'command line %s' % r0_cli; rec['r0_key'] = '--r0'
    if vth_cli is not None:
        vlo = vhi = L.parse_number(vth_cli); rec['vartheta_source'] = 'command line %s (exact)' % vth_cli
    if not (r0 > 0 and vlo > 0):
        raise RuntimeError('check failed: r0 > 0 and vlo > 0')
    return r0, vlo, vhi, rec, ush

def r0_record(path, r0, rec, case):
    """description of the radius r0 at which lem:perturbation is evaluated: the key it was read from, its exact value
    [num, den], an upper decimal, and the checks of the radii certificate at r_min (p(r) < 0), with a readme sentence."""
    out = dict(key=rec.get('r0_key'), exact=[str(r0.numerator), str(r0.denominator)], decimal_upper=L.dec_up(r0))
    R = None
    if not path.endswith('.pkl'):
        R = json.load(open(path))
    if R is None or out['key'] == '--r0':
        out['readme'] = 'r0 was read from %s; the radii certificate was not consulted for it.' % out['key']
        return out
    pub = R.get('r_min')
    pchecks = [c for c in R.get('checks', []) if c.get('name', '').startswith(('p_r_min', 'p_at_r_min'))]
    out['radii_certificate_r_min_checks'] = pchecks
    ok = lambda nm: any(c['name'] == nm and c.get('pass') is True for c in pchecks)
    if pub is not None:
        P = L.parse_number(pub)
        out['published_r_min'] = str(pub); out['r0_vs_published_r_min'] = '<' if r0 < P else ('=' if r0 == P else '>')
        if out['key'] == 'r_min_exact' and r0 < P and ok('p_r_min') and ok('p_r_min_decimal'):
            out['readme'] = ('r0 is the exact bisection point r_min_exact of the radii certificate (exact value above). '
                             'p(r) < 0 was verified in exact arithmetic (by step 5) both at this exact radius (check p_r_min) '
                             'and at the published decimal r_min = %s (check p_r_min_decimal), which is larger.' % pub)
        elif r0 == P and (ok('p_at_r_min') or ok('p_r_min')):
            out['readme'] = ('r0 equals the published decimal r_min = %s of the radii certificate (read exactly from key %s); '
                             'p(r_min) < 0 was verified there in exact arithmetic (see radii_certificate_r_min_checks).'
                             % (pub, out['key']))
        else:
            out['readme'] = ('r0 was read from key %s of the radii certificate; see radii_certificate_r_min_checks for the '
                             'radii at which p < 0 was verified.' % out['key'])
    else:
        out['readme'] = 'r0 was read from key %s of the radii certificate.' % out['key']
    return out

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ubar', required=True); ap.add_argument('--radii', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--quantities', default=None)
    ap.add_argument('--case', default='auto', choices=['auto', 'd3', 'rot'])
    ap.add_argument('--grid', default=None, help='Lx,Lt (default: the formula of the earlier floating-point step 6, in Arb)')
    ap.add_argument('--nodes', default='2304,2048'); ap.add_argument('--strip', default='1/20')
    ap.add_argument('--prec', type=int, default=128); ap.add_argument('--threads', type=int, default=1)
    ap.add_argument('--r0', default=None); ap.add_argument('--vartheta', default=None)
    ap.add_argument('--no-float-check', action='store_true')
    A = ap.parse_args(argv)
    ctx.prec = A.prec; ctx.threads = A.threads
    Ud = json.load(open(A.ubar)); U = L.Ubar(Ud); ush = sha256_file(A.ubar)
    r0, vlo, vhi, rrec, ush_cert = load_radii(A.radii, A.r0, A.vartheta)
    if ush_cert is not None:
        if not (ush_cert == ush):
            raise RuntimeError('ubar sha256 differs from the one recorded in the radii certificate')
    case = A.case
    if case == 'auto':
        case = 'rot' if (all(p == 1 for p, n in U.z) and all(p == 0 for p, n in U.w)) else 'd3'
    r0_used = r0_record(A.radii, r0, rrec, case)
    sig = U.sigma
    tic('read Ubar (P=%d, N=%d, %d z-, %d w-modes), case %s, r0 = %s' % (U.P, U.N, len(U.z), len(U.w), case, L.dec_up(r0, 6)))
    wn = U.wiener()
    # ---------------- (a) immersion and sup bounds
    if A.grid:
        Lx, Lt = [int(s) for s in A.grid.split(',')]
    else:
        Lx, Lt = L.grid_size(wn['bxx'], wn['bxt'])
    im = L.immersion_bounds(U, wn, Lx, Lt)
    minXs = im['min_Xbar_x'] - r0
    tic('immersion: grid %s, min|Xbar_x| >= %s, sup|Xbar| <= %s, sup|Xbar_x| <= %s' % (
        im['grid'], L.dec_down(im['min_Xbar_x'], 8), L.dec_up(im['sup_Xbar'], 8), L.dec_up(im['sup_Xbar_x'], 8)))
    # ---------------- (b), (c) quadrature
    Nx, Nt = [int(s) for s in A.nodes.split(',')]
    a = Fr(A.strip)
    Q = L.quadrature(U, Nx, Nt, a)
    S = L.fr_to_arb(sig)
    E_bar = Q['IE'] / (4 * arb.pi() * S.sqrt())
    J_bar = Q['IJ'] / S.sqrt()
    errE_n = L.hi(L.fr_to_arb(Q['errE']) / (4 * arb.pi() * S.sqrt())); errJ_n = L.hi(L.fr_to_arb(Q['errJ']) / S.sqrt())
    tic('quadrature: E(Ubar) in %s, J3(Ubar) in %s' % (L.enclosure(E_bar), L.enclosure(J_bar)))
    # ---------------- perturbation lemma
    Pt = L.perturbation(sig, r0, vlo, im['sup_Xbar'], im['sup_Xbar_x'], E_bar, J_bar)
    # cross-check (also rigorous): the method of the earlier floating-point step 6, integral ball divided by the sigma ball
    R = L.fr_to_arb(r0); A0 = L.fr_to_arb(im['sup_Xbar']); A1 = L.fr_to_arb(im['sup_Xbar_x'])
    dJint = (2 * A0 + R) * R / 4 * (A1 + R) ** 2 + (2 * A1 + R) * R
    dIint = 3 * (A0 + R) ** 2 * R * (A1 + R) ** 2 + A0 ** 3 * dJint
    sig_ball = S + arb(0, 1) * L.fr_to_arb(Pt['delta'])
    F_direct = (Q['IE'] + arb(0, 1) * 4 * arb.pi() ** 2 * dJint) / (4 * arb.pi() * sig_ball.sqrt())
    J_direct = (Q['IJ'] + arb(0, 1) * 4 * arb.pi() ** 2 * dIint) / sig_ball.sqrt()
    Es, Js = Pt['E_star'], Pt['J_star']
    if not (not (L.hi(F_direct) < Es[0] or L.lo(F_direct) > Es[1]) and not (L.hi(J_direct) < Js[0] or L.lo(J_direct) > Js[1])):
        raise RuntimeError('the direct enclosures of E(U*), J3(U*) are disjoint from those of lem:perturbation')
    tic('perturbation: kappa <= %s, dE <= %s, dJ <= %s' % (L.dec_up(Pt['kappa'], 8), L.dec_up(Pt['dE'], 6), L.dec_up(Pt['dJ'], 6)))
    # ---------------- output
    immersion_ok = minXs > 0
    F_lt_2 = Es[1] < 2
    J_nonzero = Js[1] < 0 or Js[0] > 0
    E_label = 'eq:ball-enclosures' if case == 'd3' else 'eq:rot-entropy'
    checks = [
        dict(name='delta_lt_sigma_bar', paper_ref='lem:perturbation',
             statement='delta = r0/vartheta < sigma_bar (hypothesis of the lemma; then sigma_* > 0)',
             value=L.dec_up(Pt['delta']), **{'pass': bool(Pt['delta'] < sig)}),
        dict(name='immersion', paper_ref='tab:post' if case == 'd3' else 'sec:rot-computation',
             statement='min |X*_x| >= min|Xbar_x| - r0 > 0', value=L.dec_down(minXs), **{'pass': bool(immersion_ok)}),
        dict(name='entropy_lt_2', paper_ref=E_label, statement='E(U*) < 2',
             value=L.interval(*Es), **{'pass': bool(F_lt_2)}),
    ]
    if case == 'd3':
        checks.append(dict(name='J3_nonzero', paper_ref='eq:ball-enclosures', statement='J3(U*) != 0',
                           value=L.interval(*Js), **{'pass': bool(J_nonzero)}))
    res = dict(
        readme="Float-free post-processing certificate (post/post.py, postlib.py) on the ball of radius r0 of the "
               "existence certificate.  Every bound is an exact rational or an Arb ball endpoint, converted to decimal strings "
               "by exact directed rounding (17 significant digits); enclosures are [lower, upper] rounded outward.  Keys as in "
               "step 6 of the earlier floating-point pipeline: F_Ubar, F_Sigma = E(Ubar), E(U*) (Gaussian area, eq:FJ); I3_Ubar, I3_Sigma = J3(Ubar), "
               "J3(U*); sigma_star = [sigma_bar - delta, sigma_bar + delta], delta = r0/vartheta; c_star = sigma_star^(-1/2); "
               "min_Xstar_x_lower = min|Xbar_x| - r0.  F_Sigma and I3_Sigma are E(Ubar), J3(Ubar) -+ the bounds of "
               "lem:perturbation evaluated literally; F_Sigma_direct, I3_Sigma_direct are the (also rigorous) enclosures of the "
               "method of the earlier floating-point pipeline (integral ball divided by the sigma ball).  'checks' lists the inequalities used in the paper.  "
               "input_files: path, sha256, size of every input; code_sha256: sha256 of every file (*.py, *.sh, *.slurm) of the package post; flint_versions: the versions of FLINT and python-flint, required to be exactly 3.6.0 and 0.9.0.  r0_used: the key of the radii "
               "certificate r0 was read from, its exact value [num, den] and an upper decimal, and a statement of where p < 0 was "
               "verified (see r0_used.readme).",
        case=case, ubar_sha256=ush, r0=L.dec_up(r0), r0_exact=L.fr_str(r0), r0_used=r0_used, radii_reading=rrec,
        vartheta_lower=L.dec_down(vlo), sigma_bar_exact=L.fr_str(sig),
        immersion=dict(grid=im['grid'], L=im['L'], spacing=dict(hx='2*pi/%d' % Lx, ht='2*pi/%d' % Lt, hx_enclosure=im['hx'],
                                                               ht_enclosure=im['ht']),
                       min_grid_lower=L.dec_down(im['min_grid_lower']), lipschitz=L.dec_up(im['lip_Xx']),
                       max_grid_Xbar_x_upper=L.dec_up(im['max_grid_x_upper']), max_grid_Xbar_upper=L.dec_up(im['max_grid_upper']),
                       lipschitz_Xbar=L.dec_up(im['lip_X']),
                       min_Xbar_x_lower=L.dec_down(im['min_Xbar_x']), min_Xstar_x_lower=L.dec_down(minXs),
                       verified_min_gt_r0=bool(immersion_ok),
                       sup_Xbar_upper=L.dec_up(im['sup_Xbar']), sup_Xbar_x_upper=L.dec_up(im['sup_Xbar_x'])),
        sigma_star=L.interval(*Pt['sigma_star']), c_star=L.interval(*Pt['c_star']),
        entropy=dict(F_Ubar=L.enclosure(E_bar), F_Sigma=L.interval(*Es), F_Sigma_direct=L.enclosure(F_direct), F_lt_2=bool(F_lt_2),
                     trapezoid=[Nx, Nt], strip_a=L.fr_str(a), trapezoid_error=L.dec_up(errE_n, 6),
                     trapezoid_error_integral=L.dec_up(Q['errE'], 6), perturbation_bound=L.dec_up(Pt['dE'], 6)),
        I3=dict(I3_Ubar=L.enclosure(J_bar), I3_Sigma=L.interval(*Js), I3_Sigma_direct=L.enclosure(J_direct),
                nonzero=bool(J_nonzero), trapezoid_error=L.dec_up(errJ_n, 6),
                trapezoid_error_integral=L.dec_up(Q['errJ'], 6), perturbation_bound=L.dec_up(Pt['dJ'], 6)),
        checks=checks)
    quant = dict(
        readme="Exact quantities for the displays of sec:post, lem:perturbation and sec:rot-computation (post/post.py). "
               "Upper bounds rounded up, lower bounds down (decimal strings, 17 digits unless stated); *_exact are exact rationals p/q. "
               "Wiener norms b0=|Xbar|_1, b1=|Xbar_x|_1, b2=|Xbar_t|_1, bxx=|Xbar_xx|_1, bxt=|Xbar_xt|_1 (sums over components). "
               "Quadrature on Nx x Nt nodes, strip half-width a: B_j = sum over components and modes of |coef of d_x^j Xbar| "
               "e^{a(p+n)}; M_E = e^{B0^2/4} B1^2 bounds |e^{-X.X/4} X_x.X_x| and M_J = B0^3 M_E bounds |(X1^3-3X1X2^2) e^{-X.X/4} "
               "X_x.X_x| when one variable lies in the strip |Im| <= a and the other is real; TW = 8 pi^2 [(e^{a Nx}-1)^-1 + "
               "(e^{a Nt}-1)^-1]; err_int_E = TW M_E, err_int_J = TW M_J bound the trapezoid errors of the integrals over T^2; "
               "err_E = err_int_E/(4 pi sigma_bar^{1/2}), err_J = err_int_J/sigma_bar^{1/2} those of E(Ubar), J3(Ubar). "
               "Perturbation (lem:perturbation): a0 = sup|Xbar|, a1 = sup|Xbar_x| bounds, delta = r0/vartheta, kappa, dE, dJ the "
               "two right-hand sides, dc = delta/(2(sigma_bar-delta)^{3/2}) >= |c_* - sigma_bar^{-1/2}|.",
        case=case, r0_used=r0_used,
        wiener={k: L.dec_up(v) for k, v in wn.items()}, wiener_exact={k: L.fr_str(v) for k, v in wn.items()},
        grid=dict(L=[Lx, Lt], nodes=im['grid'], min_grid_lower=L.dec_down(im['min_grid_lower']), lip_Xx=L.dec_up(im['lip_Xx']),
                  max_grid_Xbar_x=L.dec_up(im['max_grid_x_upper']), max_grid_Xbar=L.dec_up(im['max_grid_upper']),
                  lip_X=L.dec_up(im['lip_X'])),
        quadrature=dict(nodes=[Nx, Nt], fundamental_domain_nodes=Q['fd_nodes'], a=L.fr_str(a),
                        B0=L.enclosure(Q['B0']), B1=L.enclosure(Q['B1']), M_E=L.dec_up(Q['ME'], 6), M_J=L.dec_up(Q['MJ'], 6),
                        TW=L.enclosure(Q['tw'], 6), err_int_E=L.dec_up(Q['errE'], 6), err_int_J=L.dec_up(Q['errJ'], 6),
                        err_E=L.dec_up(errE_n, 6), err_J=L.dec_up(errJ_n, 6),
                        trapezoid_integral_E_without_error=L.enclosure(Q['QE']), trapezoid_integral_J_without_error=L.enclosure(Q['QJ']),
                        E_Ubar=L.enclosure(E_bar), J3_Ubar=L.enclosure(J_bar)),
        perturbation=dict(r0=L.dec_up(r0), a0=L.dec_up(im['sup_Xbar']), a1=L.dec_up(im['sup_Xbar_x']),
                          delta=L.dec_up(Pt['delta']), kappa=L.dec_up(Pt['kappa']), dE=L.dec_up(Pt['dE']), dJ=L.dec_up(Pt['dJ']),
                          dc=L.dec_up(Pt['dc']), sigma_bar=L.dec_down(sig, 20) + ' (lower, 20 digits)',
                          sigma_bar_rsqrt=L.enclosure(Pt['sigbar_rsqrt'], 20),
                          E_star=L.interval(*Es), J3_star=L.interval(*Js), c_star=L.interval(*Pt['c_star'], 15),
                          min_Xstar_x_lower=L.dec_down(minXs)),
        checks=checks)
    if not A.no_float_check:      # NON-RIGOROUS float cross-check of E(Ubar) on a coarse grid (numpy), not used in any bound
        try:
            res['float_crosscheck_nonrigorous'] = float_check(U, 768, 512, float(sig))
        except Exception as e:
            res['float_crosscheck_nonrigorous'] = 'skipped: %r' % (e,)
    res['all_checks_pass'] = all(c['pass'] for c in checks)
    res['seconds'] = time.time() - T0
    res['arb_prec'] = A.prec; res['threads'] = A.threads
    res['input_files'] = {'ubar': file_record(A.ubar), 'radii': file_record(A.radii)}
    res['code_sha256'] = code_sha256()
    res['flint_versions'] = L.flint_versions()
    quant['input_files'] = res['input_files']; quant['code_sha256'] = res['code_sha256']; quant['flint_versions'] = res['flint_versions']
    json.dump(res, open(A.out, 'w'), indent=1)
    if A.quantities:
        json.dump(quant, open(A.quantities, 'w'), indent=1)
    tic('done; all checks pass: %s' % res['all_checks_pass'])
    print(json.dumps(checks, indent=1))
    return 0 if res['all_checks_pass'] else 1

def float_check(U, Nx, Nt, sigf):
    """NON-RIGOROUS: full-torus float trapezoid of E(Ubar), J3(Ubar) (independent of the fundamental-domain reduction)."""
    import numpy as np
    P, N = U.P, U.N
    C = np.zeros((P + 1, N + 1)); D = np.zeros((P + 1, N + 1))
    for (p, n), v in U.z.items():
        C[p, n] = float(v)
    for (p, n), v in U.w.items():
        D[p, n] = float(v)
    x = 2 * np.pi * np.arange(Nx) / Nx; t = 2 * np.pi * np.arange(Nt) / Nt
    pp = np.arange(P + 1); nn = np.arange(N + 1)
    eps = np.where(pp % 3 == 1, 1.0, -1.0)
    cx, sx = np.cos(np.outer(x, pp)), np.sin(np.outer(x, pp)); ct, st = np.cos(np.outer(t, nn)), np.sin(np.outer(t, nn))
    A_ = C @ ct.T; B_ = D @ st.T
    X1, X2, X3 = cx @ A_, (sx * eps) @ A_, cx @ B_
    Y1, Y2, Y3 = (sx * -pp) @ A_, (cx * (pp * eps)) @ A_, (sx * -pp) @ B_
    g = (Y1**2 + Y2**2 + Y3**2) * np.exp(-(X1**2 + X2**2 + X3**2) / 4)
    h = (2 * np.pi / Nx) * (2 * np.pi / Nt)
    return dict(nodes=[Nx, Nt], E_Ubar=repr(float(g.sum() * h / (4 * np.pi * np.sqrt(sigf)))),
                J3_Ubar=repr(float(((X1**3 - 3 * X1 * X2**2) * g).sum() * h / np.sqrt(sigf))),
                min_grid_Xbar_x=repr(float(np.sqrt((Y1**2 + Y2**2 + Y3**2).min()))))

if __name__ == '__main__':
    sys.exit(main())
