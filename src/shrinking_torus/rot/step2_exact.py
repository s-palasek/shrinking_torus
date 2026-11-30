"""Step 2 (exact): residual F(Ubar_rot), multipliers M_p of (eq:M), their norms ||M_p|| and tails m_p, b0, b1, b2,
the eta row and the sigma column of DF(Ubar_rot).  Exact integer/rational arithmetic only.
usage: python step2_exact.py UBAR_JSON OUT_DIR [--rho0 400]
writes OUT_DIR/s2_exact.pkl and OUT_DIR/step2_exact.json"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, time, pickle, argparse
from fractions import Fraction
import exactlib as ex
import rotlib as rl

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('ubar'); ap.add_argument('outdir'); ap.add_argument('--rho0', type=int, default=400)
    a = ap.parse_args(); T0 = time.time()
    os.makedirs(a.outdir, exist_ok=True)
    ub = rl.load_ubar(a.ubar); sig = ub['sig']; Th = ub['Theta']; geo = rl.Geo(ub['s'], ub['E'])
    checks = []
    checks.append(rl.check('sigma_bar_ge_1', 'sec:functional', 'sigma_bar_rot >= 1', rl.dec_down(sig), sig >= 1))
    if not (sig >= 1):
        raise RuntimeError('check failed: sig >= 1')
    K = rl.rot_indices(geo, Th)
    Kz = [k for k in K if k[0] == 'z']; Kw = [k for k in K if k[0] == 'w']
    if not (len(Kz) == ub['raw']['nz'] and len(Kw) == ub['raw']['nw']):
        raise RuntimeError("check failed: len(Kz) == ub['raw']['nz'] and len(Kw) == ub['raw']['nw']")
    if not (set((p, n) for _, p, n in Kz) == set(ub['zc']) and set((p, n) for _, p, n in Kw) == set(ub['wc'])):
        raise RuntimeError("check failed: set((p, n) for _, p, n in Kz) == set(ub['zc']) and set((p, n) for _, p, n in Kw) == set(ub['wc'])")
    X, SA = rl.xbar_fields(ub)
    Xx = [ex.dx(f) for f in X]; Xt = [ex.dt(f) for f in X]
    M, sc = rl.multipliers(X, Xx, Xt, sig)
    Aa, Bb, Cc, Dd = sc['Aa'], sc['Bb'], sc['Cc'], sc['Dd']
    eta = ex.mean(Cc) - sig * ex.mean(Dd); mD = ex.mean(Dd)
    N1 = [ex.lin((Fraction(1, 2), ex.mul(Aa, Xx[k])), (Fraction(-1, 4), ex.mul(Cc, X[k]))) for k in range(3)]
    N2 = [ex.lin((Fraction(1, 2), ex.mul(Bb, Xt[k])), (Fraction(-1, 4), ex.mul(Dd, X[k]))) for k in range(3)]
    Nf = [ex.lin((1, ex.dx(Xx[k])), (sig, ex.dt(Xt[k])), (-1, N1[k]), (-sig, N2[k])) for k in range(3)]
    G2f = [ex.lin((1, ex.dt(Xt[k])), (-1, N2[k])) for k in range(3)]
    in_rot = all([rl.rot_field_ok(F) for F in (X, Nf, N2, G2f)])
    if not in_rot:
        raise RuntimeError('N(Ubar_rot), N_2(Xbar_rot), Xbar_tt - N_2(Xbar_rot) or Xbar_rot does not lie in C_rot')
    checks.append(rl.check('residual_in_C_rot', 'lem:rot-system', 'N(Ubar_rot), N_2(Xbar_rot), Xbar_tt - N_2(Xbar_rot) and Xbar_rot lie in C_rot '
                           '(components 1,2 only at x-frequency +-1, component 2 = component 1, component 3 only at x-frequency 0; exact)', 'exact', in_rot))
    SN, Nc = rl.rot_coefficients(Nf); S2, N2c = rl.rot_coefficients(N2); SG, G2c = rl.rot_coefficients(G2f)
    # support of the residual: theta <= 3 Theta (exact)
    supp_ok = all(geo.theta_le(p, n, 3 * Th) for (_, p, n) in Nc) and all(geo.theta_le(p, n, 3 * Th) for (_, p, n) in N2c)
    if not (supp_ok):
        raise RuntimeError('check failed: supp_ok')
    checks.append(rl.check('residual_support', 'sec:rot-computation', 'N(Ubar_rot) and N_2(Xbar_rot) vanish outside theta_k <= 3 Theta_rot (exact)',
                           str(len(Nc)) + ' nonzero coefficients', supp_ok))
    checks.append(rl.check('eta_enclosure', 'sec:rot-computation', '2.1823e-16 <= eta(Ubar_rot) <= 2.1824e-16',
                           '[%s, %s]' % (rl.dec_down(eta, 20), rl.dec_up(eta, 20)), Fraction('2.1823e-16') <= eta <= Fraction('2.1824e-16')))
    Nfr = {k: Fraction(v, 1 << SN) for k, v in Nc.items()}
    N2fr = {k: Fraction(v, 1 << S2) for k, v in N2c.items()}
    G2fr = {k: Fraction(v, 1 << SG) for k, v in G2c.items()}
    # eta row of DF (closed form, as in step 2 of the earlier floating-point pipeline): D eta[e_j] = 2<Xbar_x.(e_j)_x> - 2 sigma <Xbar_t.(e_j)_t>
    deta = {}
    for k in Kz:
        p, n = k[1], k[2]; av = ub['zc'][(p, n)]; nu = Fraction(1) if n == 0 else Fraction(1, 2)
        deta[k] = (2 * p * p * nu - (sig * n * n if n > 0 else 0)) * av
    for k in Kw:
        p, n = k[1], k[2]; bv = ub['wc'][(p, n)]
        deta[k] = -sig * n * n * bv
    # same row from the exact fields (independent check of the closed form)
    for k in [Kz[0], Kz[1], Kz[200], Kz[-1], Kw[0], Kw[300], Kw[-1]]:
        e = rl.basis_field(k)
        tot = Fraction(0)
        for c in range(3):
            if e[c] is None: continue
            tot += 2 * ex.mean(ex.mul(Xx[c], ex.dx(e[c]))) - 2 * sig * ex.mean(ex.mul(Xt[c], ex.dt(e[c])))
        if not (tot == deta[k]):
            raise RuntimeError('check failed: tot == deta[k]: %r' % (k,))
    deta_sigma = -mD
    # norms
    def mnorm(dk, tail=None):
        best = Fraction(0)
        for b in range(3):
            s_ = Fraction(0)
            for a_ in range(3):
                f = M[dk, a_, b]
                if rl.is_zero(f): continue
                s_ += ex.wiener(f) if tail is None else rl.wiener_tail_exact(f, geo, tail)
            best = max(best, s_)
        return best
    Mnorm = [mnorm(dk) for dk in range(3)]
    mtail = [mnorm(dk, a.rho0) for dk in range(3)]
    zc, wc = ub['zc'], ub['wc']
    def wsum(fn):
        return sum(2 * abs(v) * fn(p, n) for (p, n), v in zc.items()) + sum(abs(v) * fn(p, n) for (p, n), v in wc.items())
    b0 = wsum(lambda p, n: 1); b1 = wsum(lambda p, n: p); b2 = wsum(lambda p, n: n)
    # cross-check b0 with the exact Wiener norm of the fields
    if not (b0 == sum(ex.wiener(f) for f in X) and b1 == sum(ex.wiener(f) for f in Xx) and b2 == sum(ex.wiener(f) for f in Xt)):
        raise RuntimeError('check failed: b0 == sum(ex.wiener(f) for f in X) and b1 == sum(ex.wiener(f) for f in Xx) and b2 == sum(ex.wiener(f) for f in Xt)')
    Mser = {k: (f.G, f.ss, f.st, f.S) for k, f in M.items()}
    pk = dict(sig=sig, s=ub['s'], E=ub['E'], Theta=Th, rho0=a.rho0, K=K, SA=SA, eta=eta, mD=mD, N=Nfr, N2=N2fr, G2=G2fr,
              deta=deta, deta_sigma=deta_sigma, Mnorm=Mnorm, mtail=mtail, b0=b0, b1=b1, b2=b2, M=Mser)
    pkl = os.path.join(a.outdir, 's2_exact.pkl')
    pickle.dump(pk, open(pkl, 'wb'))
    res = dict(readme='Step 2 (rot/step2_exact.py), exact rational arithmetic only. eta = eta(Ubar_rot) (exact value rounded down/up); '
               'b0, b1, b2 = |Xbar|_1, |Xbar_x|_1, |Xbar_t|_1; M_norm[p] = ||M_p|| = max_b sum_a |M_p^{ab}|_1; m_tail[p] = m_p, the same norm of the '
               'part of M_p with theta_l > rho0 (exact comparison); all bounds rounded up. Residual and multipliers computed as exact '
               'trigonometric polynomials (exactlib.py, a copy of the exact-arithmetic module of the earlier floating-point pipeline with its asserts made explicit raises).' + rl.PROVENANCE_README,
               Theta=Th, rho0=a.rho0, sigma_bar=ub['raw']['sigma_bar'], sigma_bar_hex=ub['raw']['sigma_bar_hex'], unknowns=len(K) + 1,
               eta=[rl.dec_down(eta, 25), rl.dec_up(eta, 25)], mean_Xt2=[rl.dec_down(mD, 25), rl.dec_up(mD, 25)],
               b0=rl.dec_up(b0), b1=rl.dec_up(b1), b2=rl.dec_up(b2),
               M_norm=[rl.dec_up(v) for v in Mnorm], m_tail=[rl.dec_up(v) for v in mtail],
               N_nonzero_coefficients=len(Nc), seconds=round(time.time() - T0, 2), checks=checks)
    res.update(output_files=rl.records([pkl]), **rl.provenance([a.ubar]))
    json.dump(res, open(os.path.join(a.outdir, 'step2_exact.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))

if __name__ == '__main__':
    main()
