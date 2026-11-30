"""Step 7 (exact): comparison of the certified entropy enclosures of Sigma_rot and of the D3 x Z2 torus Sigma.
F_rot = enclosure of E(U_rot) from the rotational step-6 certificate, F_Sigma = enclosure of E(U_*) from the D3 step-6
certificate (key entropy.F_Sigma in both).  The endpoints are decimal strings rounded outward by the code that wrote
them, hence exact rational bounds; comparison and gap are computed in exact rational arithmetic.
usage: python step7_compare.py ROT_STEP6_JSON D3_STEP6_JSON OUT_JSON"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, argparse
from fractions import Fraction
import rotlib as rl

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('rot6'); ap.add_argument('d3s6'); ap.add_argument('out')
    a = ap.parse_args()
    R = json.load(open(a.rot6)); S = json.load(open(a.d3s6))
    Frot = [Fraction(v) for v in R['entropy']['F_Sigma']]
    Fsig = [Fraction(v) for v in S['entropy']['F_Sigma']]
    if not (Frot[0] <= Frot[1] and Fsig[0] <= Fsig[1]):
        raise RuntimeError('check failed: Frot[0] <= Frot[1] and Fsig[0] <= Fsig[1]')
    gap_lo = Fsig[0] - Frot[1]; gap_hi = Fsig[1] - Frot[0]
    checks = [rl.check('rot_entropy_lt_D3', 'thm:rot', 'E(U_rot) upper bound < E(U_*) lower bound (lambda(Sigma_rot) < lambda(Sigma))',
                       rl.dec_down(gap_lo), Frot[1] < Fsig[0]),
              rl.check('rot_entropy_lt_2', 'lem:embedded', 'E(U_rot) < 2', rl.dec_up(Frot[1]), Frot[1] < 2),
              rl.check('gap_lower_display', 'sec:rot', 'lambda(Sigma) - lambda(Sigma_rot) > 1.35064e-3', rl.dec_down(gap_lo), gap_lo > Fraction('1.35064e-3')),
              rl.check('gap_upper_display', 'sec:rot', 'lambda(Sigma) - lambda(Sigma_rot) <= 1.36287e-3', rl.dec_up(gap_hi), gap_hi <= Fraction('1.36287e-3'))]
    res = dict(readme="Exact comparison (rot/step7_compare.py) of the certified entropy enclosures. F_rot = enclosure of E(U_rot) "
               "(rotational torus, step 6 certificate), F_Sigma_D3 = enclosure of E(U_*) for the D3 x Z2 torus (its step 6 certificate). "
               "certified_gap_lower = F_Sigma_lo - F_rot_hi rounded down, certified_gap_upper = F_Sigma_hi - F_rot_lo rounded up."
               + rl.PROVENANCE_README,
               F_rot=R['entropy']['F_Sigma'], F_Sigma_D3=S['entropy']['F_Sigma'], F_rot_hi_lt_F_Sigma_lo=bool(Frot[1] < Fsig[0]),
               certified_gap_lower=rl.dec_down(gap_lo), certified_gap_upper=rl.dec_up(gap_hi),
               rot_ubar_sha256=R.get('ubar_sha256'), d3_ubar_sha256=S.get('ubar_sha256'), checks=checks)
    res.update(**rl.provenance([a.rot6, a.d3s6]))
    json.dump(res, open(a.out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files')}, indent=1))
    sys.exit(0 if all(c['pass'] for c in checks) else 1)

if __name__ == '__main__':
    main()
