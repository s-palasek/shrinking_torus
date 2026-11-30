"""Development aid, not part of the proof: compare a run of this chain with the certificate of the earlier floating-point
pipeline (not part of this package), key by key (pure Python, json only).
usage: compare_old.py new_cert_dir old_cert_dir"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, json, os
new, old = sys.argv[1], sys.argv[2]
L = lambda d, f: json.load(open(os.path.join(d, f)))
bad = 0
for f, key in (('s2_exact.json', 'values'), ('s3_eps.json', 'values')):
    a, b = L(new, f)[key], L(old, f)[key]
    for k in sorted(set(a) | set(b)):
        if k not in b:
            continue                                           # new keys (b_j, M_p in s3)
        same = a.get(k) == b[k]
        bad += not same
        if not same:
            print(f, k, a.get(k), b[k])
for s in ('A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o'):
    a, b = L(new, f'sector_{s}.json'), L(old, f'sector_{s}.json')
    pairs = dict(dim=(a['dim'], b['dim']), nu=(a['nu'], b['nu']), delta=(a['delta_lower'], b['delta'][0]),
                 eps_hat=(a['eps_hat'], b['eps_hat']), d_lo=(a['d_lo'], b['d_lo']), d_nu=(a['d_nu_plus_lower'], b['d_nu_plus_lower']),
                 count_upper=(a['count_upper'], b['count_upper_arb']), count_lower=(a['count_lower'], b['count_lower_arb']),
                 passed=(a['passed'], b['passed']))
    diff = {k: v for k, v in pairs.items() if v[0] != v[1]}
    bad += len(diff)
    print(s, 'dim', a['dim'], 'nu', a['nu'], 'delta>=', a['delta_lower'][:10], 'counts', a['count_upper'], a['count_lower'],
          'arb margins >=', a['margin_upper_lower'][:8], a['margin_lower_lower'][:8],
          '(old float margins', round(b['inertia_upper']['min_dominance_margin_approx'], 6),
          round(b['inertia_lower']['min_dominance_margin_approx'], 6), ')', 'DIFF ' + str(diff) if diff else 'same')
a, b = L(new, 'index_certificate.json'), L(old, 'index_certificate.json')
print('index', a['index'], b['index'], 'nullity', a['nullity'], b['nullity'], 'all_checks_passed', a['all_checks_passed'])
bad += (a['index'], a['nullity']) != (b['index'], b['nullity'])
print('mismatches:', bad)
