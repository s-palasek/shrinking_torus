"""Step 5 (exact): Z2(r) of (eq:Z2-def) and the radii polynomial (eq:radii) of thm:radii, in exact rational arithmetic.
All inputs are exact rational upper bounds from steps 2-4.
usage: python step5_radii.py UBAR_JSON S2_DIR S3_DIR S4_DIR OUT_DIR
writes OUT_DIR/s5.pkl and OUT_DIR/step5_radii_certificate.json (same keys as the radii certificate of the earlier
floating-point pipeline, not part of this package, plus r_min_exact, r_max_exact, vartheta_hex, checks)."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, pickle, argparse
from fractions import Fraction as Fr
import rotlib as rl

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('ubar'); ap.add_argument('s2dir'); ap.add_argument('s3dir'); ap.add_argument('s4dir'); ap.add_argument('outdir')
    a = ap.parse_args()
    p2 = os.path.join(a.s2dir, 's2_exact.pkl'); p3 = os.path.join(a.s3dir, 's3_linear.pkl'); p4 = os.path.join(a.s4dir, 's4_z1.pkl')
    ex = pickle.load(open(p2, 'rb')); l3 = pickle.load(open(p3, 'rb')); z1 = pickle.load(open(p4, 'rb'))
    ub = rl.load_ubar(a.ubar); sig = ub['sig']
    if not (sig == ex['sig']):
        raise RuntimeError("check failed: sig == ex['sig']")
    geo = rl.Geo(ex['s'], ex['E'])
    tau = geo.tau_hi()
    if not (tau * tau * sig >= 1):
        raise RuntimeError('check failed: tau * tau * sig >= 1')
    rs = geo.sqrt_sigma_hi()
    if not (rs * rs >= sig):
        raise RuntimeError('check failed: rs * rs >= sig')
    b0, b1, b2 = ex['b0'], ex['b1'], ex['b2']
    Y0, Z0, Z1 = l3['Y0'], l3['Z0'], z1['Z1']
    am, att, aeta, vth = l3['alpha_max'], l3['alpha_tt'], l3['alpha_eta'], l3['vth']
    def Gam2(r): return Fr(3, 4) * ((b2 + tau * r) ** 2 + 2 * tau * (b0 + r) * (b2 + tau * r))
    def Z2(r): return am * (3 * b0 + 3 * b1 + 3 * rs * b2 + Fr(9, 2) * r) + (am * Gam2(r) + att) / vth + aeta * (4 + (2 * tau / vth) * (b2 + tau * r))
    def p(r): return Z2(r) * r * r - (1 - Z0 - Z1) * r + Y0
    ok = Z0 + Z1 < 1
    res = dict(readme="Radii-polynomial certificate (thm:radii) for the rotational torus (rot/step5_radii.py). All quantities are exact "
               "rational upper bounds computed without floating point (decimal strings rounded up; r_max rounded down). "
               "p(r) = Z2(r) r^2 - (1 - Z0 - Z1) r + Y0 is evaluated in exact rational arithmetic. If p(r) < 0 then F has a unique zero in "
               "the closed X-ball of radius r about Ubar_rot. r_min: a radius with p(r_min) < 0 within 0.1% of the smallest such radius "
               "(existence ball); r_max: a radius with p(r_max) < 0 within 0.1% of the largest one (uniqueness ball). r_min_exact, r_max_exact: "
               "the exact rationals used (r_min = r_min_exact rounded up, r_max = r_max_exact rounded down). a = alpha_max, a2 = alpha_tt. "
               "vartheta: the binary64 weight of the norm (exact value vartheta_hex)." + rl.PROVENANCE_README,
               ubar_sha256=rl.sha256_file(a.ubar), Y0=rl.dec_up(Y0), Z0=rl.dec_up(Z0), Z1=rl.dec_up(Z1), Z0_plus_Z1_lt_1=bool(ok),
               a=rl.dec_up(am), a2=rl.dec_up(att), alpha_eta=rl.dec_up(aeta), vartheta=repr(float(vth)), vartheta_hex=float(vth).hex(),
               b0=rl.dec_up(b0), b1=rl.dec_up(b1), b2=rl.dec_up(b2), tau=rl.dec_up(tau), sqrt_sigma=rl.dec_up(rs), Z2_at_0=rl.dec_up(Z2(Fr(0))))
    if not (Fr(float(vth)) == vth):
        raise RuntimeError('check failed: Fr(float(vth)) == vth')
    checks = [rl.check('Z0_plus_Z1_lt_1', 'thm:radii', 'Z0 + Z1 < 1', rl.dec_up(Z0 + Z1), ok)]
    outs = []
    if ok:
        g = 1 - Z0 - Z1
        r = 2 * Y0 / g
        if p(r) < 0:
            lo, hi = Fr(0), r
            for _ in range(60):
                mid = (lo + hi) / 2
                if p(mid) < 0: hi = mid
                else: lo = mid
                if hi - lo < hi / 2000: break
            rmin = hi
            hi2 = r
            while p(hi2) < 0: hi2 *= 2
            lo2 = hi2 / 2
            for _ in range(80):
                mid = (lo2 + hi2) / 2
                if p(mid) < 0: lo2 = mid
                else: hi2 = mid
                if hi2 - lo2 < lo2 / 2000: break
            rmax = lo2
            # the decimal values written are used as the radii: r_min rounded up, r_max rounded down; check p < 0 there exactly
            rmin_d = Fr(rl.dec_up(rmin)); rmax_d = Fr(rl.dec_down(rmax))
            radii_ok = p(rmin) < 0 and p(rmax) < 0 and p(rmin_d) < 0 and p(rmax_d) < 0 and rmin_d <= rmax_d
            if not radii_ok:
                raise RuntimeError('p(r) < 0 fails at r_min or r_max, or r_min > r_max')
            res.update(verified=bool(radii_ok), r_min=rl.dec_up(rmin), r_max=rl.dec_down(rmax), p_at_r_min=rl.dec_up(p(rmin)), p_at_r_max=rl.dec_up(p(rmax)),
                       Z2_at_r_min=rl.dec_up(Z2(rmin)), Z2_at_r_max=rl.dec_up(Z2(rmax)), r_min_exact=rl.frac_str(rmin), r_max_exact=rl.frac_str(rmax),
                       p_at_r_min_decimal=rl.dec_up(p(rmin_d)), p_at_r_max_decimal=rl.dec_up(p(rmax_d)))
            checks += [rl.check('p_r_min', 'eq:radii', 'p(r_min) < 0', rl.dec_up(p(rmin)), p(rmin) < 0),
                       rl.check('p_r_max', 'eq:radii', 'p(r_max) < 0', rl.dec_up(p(rmax)), p(rmax) < 0),
                       rl.check('p_r_min_decimal', 'eq:radii', 'p(r) < 0 at the decimal r_min (rounded up)', rl.dec_up(p(rmin_d)), p(rmin_d) < 0),
                       rl.check('p_r_max_decimal', 'eq:radii', 'p(r) < 0 at the decimal r_max (rounded down)', rl.dec_up(p(rmax_d)), p(rmax_d) < 0)]
            pk = os.path.join(a.outdir, 's5.pkl')
            pickle.dump(dict(rmin=rmin, rmax=rmax, vth=vth, tau=tau), open(pk, 'wb'))
            outs = [pk]
        else:
            res.update(verified=False, note='p(2 Y0/(1-Z0-Z1)) >= 0')
    else:
        res.update(verified=False)
    res['checks'] = checks
    res.update(output_files=rl.records(outs), **rl.provenance([a.ubar, p2, p3, p4]))
    json.dump(res, open(os.path.join(a.outdir, 'step5_radii_certificate.json'), 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))

if __name__ == '__main__':
    main()
