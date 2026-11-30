"""Assemble the step certificates into one certificate (CERTIFICATE.json and CERTIFICATE.md).

    python -m shrinking_torus.verify --mode assemble --certs DIR [--out DIR]

DIR has the subdirectories existence/, rot/, post/, index/ with the step JSONs (the layout of certificates/ and of a
run directory of `verify --mode quick`).  Every step JSON contains a list "checks" of entries
{name, paper_ref, statement, value, pass}.  This module groups them by the statement of the paper that they prove,
adds derived checks in exact rational arithmetic from the certified decimal bounds (the constants displayed in the
theorems, and the decisive inequalities such as p(r_min) < 0 and Z0 + Z1 < 1, recomputed from the reported values rather
than read from the 'pass' flags), compares the sha256 of the step files with the MANIFEST.json of each part, and records
checksums of the inputs, the certificate files, the code and the environment.  The verdict is the return value of
main(); the command line exits with status 1 unless everything is certified.
Standard library only.
"""
import glob, json, os, platform, sys, time
from fractions import Fraction as Fr

from .hashes import PKG, check_all, code_inventory, sha256_file
from . import quantities

ROOT = os.path.dirname(os.path.dirname(PKG))

# Constants displayed in the statements of the paper (shrinking_torus.tex).  Derived checks verify them from the
# certified enclosures; scripts/check_paper_numbers.py checks the remaining numbers of the paper.
CLAIMS = {
    'entropy_center': '1.8525734', 'entropy_radius': '6.2e-6',            # thm:main (2)
    'c_center': '0.93006727552', 'c_radius': '8e-11',                     # thm:main (3)
    'gap': '1.07e-3',                                                     # cor:gap
    'rot_entropy': ('1.85121667167', '1.85121667169'),                    # thm:rot
    'entropy_gap': '1.35064e-3',                                          # display after thm:rot
    'index': 10, 'nullity': 3,                                            # thm:index
}

THEOREMS = [
    ('prop:existence', 'Existence and local uniqueness of the zero U_* (D3 x Z2 torus)',
     'The map F has a zero U_* in the closed ball of radius r_min about Ubar in X; it is the only zero in the ball of '
     'radius r_max, and DF(U_*) is injective. Checked: the radii-polynomial inequalities p(r_min) < 0, p(r_max) < 0 at the '
     'published decimal radii, Z0 + Z1 < 1, and the exactness conditions of the bounds Y0, Z0, Z1, Z2.'),
    ('thm:main (1)', 'Sigma is a closed embedded shrinking torus with symmetry group G',
     'X_* is an immersion (min |X_*,x| > 0), its Gaussian area is < 2 (so it is an embedding, lem:embedded), and '
     'J3(U_*) != 0 (excludes rotations about the X3-axis, hence the symmetry group is exactly G).'),
    ('thm:main (2)', 'Entropy of Sigma', 'lambda(Sigma) = E(U_*) satisfies |lambda(Sigma) - 1.8525734| <= 6.2e-6.'),
    ('thm:main (3)', 'Conformal type of Sigma',
     'Sigma is conformal to R^2/(2 pi Z x 2 pi c Z) with |c - 0.93006727552| <= 8e-11, c = sigma_*^(-1/2).'),
    ('thm:index', 'Morse index and nullity of Sigma',
     'The Jacobi operator L has exactly 10 negative eigenvalues and a three-dimensional kernel spanned by the rotation '
     'fields <e_a x X, n>; on G-invariant functions it has 3 negative eigenvalues and trivial kernel (sector A1\').'),
    ('cor:gap', 'Spectral gap', 'Every nonzero eigenvalue of L has modulus at least 1.07e-3.'),
    ('prop:rot-existence', 'Existence for the rotational torus',
     'The rotational system has a zero U_rot within r_min of Ubar_rot, unique within r_max.'),
    ('thm:rot', 'The torus of revolution Sigma_rot',
     'Sigma_rot is a closed embedded shrinking torus of revolution with 1.85121667167 <= lambda(Sigma_rot) <= 1.85121667169.'),
    ('cor:least', 'Sigma does not minimize entropy among genus-one shrinkers',
     'lambda(Sigma) - lambda(Sigma_rot) >= 1.35064e-3 > 0.'),
]

# which step JSON proves which statement
ASSIGN = [
    ('prop:existence', 'existence', ['ex_s2.json', 'z1prep_prep.json', 'aprime_aprime.json', 'ex_alpha.json', 'ex_z0.json',
                                     'z1_z1.json', 'ex_radii.json']),
    ('thm:main (1)', 'post', ['d3_step6_postprocessing.json']),
    ('thm:index', 'index', ['s2_exact.json', 's3_eps.json'] + ['sector_%s.json' % s for s in
                                                               ('A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o')]
     + ['index_certificate.json']),
    ('prop:rot-existence', 'rot', ['step2_exact.json', 'step3_linear.json', 'step4_z1.json', 'step5_radii_certificate.json']),
    ('thm:rot', 'post', ['rot_step6_postprocessing.json']),
    ('cor:least', 'post', ['step7_entropy_comparison.json']),
]
DUPLICATES = [('post', 'd3_post_quantities.json', 'd3_step6_postprocessing.json'),
              ('post', 'rot_post_quantities.json', 'rot_step6_postprocessing.json')]
NONRIGOROUS = [('index', 's5_float_checks.json')]

# checks that must be present (and pass) for each statement: (source, names); source 'derived' = derived_checks().
# A statement is certified only if every required check is present and passes and every other check present passes.
_SECTOR = ['nu_positive', 'delta_positive', 'eps_hat_identity', 'd_condition', 'dominance_upper', 'count_upper',
           'dominance_lower', 'count_lower']
REQUIRED = {
    'prop:existence': [
        ('derived', ['values_Z0_plus_Z1', 'values_p_r_min', 'values_p_r_max', 'recomputed_p_r_min', 'recomputed_p_r_max']),
        ('existence/ex_s2.json', ['residual_support', 'residual_in_CG', 'K_inside_R3']),
        ('existence/z1prep_prep.json', ['multiplier_support', 'grid_overflow']),
        ('existence/aprime_aprime.json', ['Ahat_small_fmpz']),
        ('existence/ex_alpha.json', ['alpha_eta', 'alpha_max', 'alpha_tt', 'Theta_plus', 'Y0']),
        ('existence/ex_z0.json', ['Z0', 'Z0_lt_1', 'tiles_consistent', 'V_matches_alpha', 'tiles_provenance']),
        ('existence/z1_z1.json', ['c_sigma', 'Z1_block', 'Z1_shell', 'Z1_far', 'Z1', 'tau', 'row_weights']),
        ('existence/ex_radii.json', ['Z0_plus_Z1', 'tau', 'sqrt_sigma', 'Z1_alpha_consistent', 'p_at_r_min', 'p_at_r_max'])],
    'thm:main (1)': [('post/d3_step6_postprocessing.json', ['delta_lt_sigma_bar', 'immersion', 'entropy_lt_2', 'J3_nonzero']),
                     ('derived', ['values_delta_lt_sigma_bar', 'values_immersion', 'values_entropy_lt_2', 'values_J3_nonzero'])],
    'thm:main (2)': [('derived', ['entropy_display', 'entropy_lt_2'])],
    'thm:main (3)': [('derived', ['c_display'])],
    'thm:index': [
        ('index/s2_exact.json', ['Vpoly_even_and_3_divides_a', 'g_symmetric', 'Vtrig_window']),
        ('index/s3_eps.json', ['existence_verified', 'tau', 'b0_dominates_exact', 'b1_dominates_exact', 'b2_dominates_exact',
                               'sqrt_sigma_cert', 'rho_lt_1', 'varpi_lt_1']),
        ('derived', ['values_rho_lt_1', 'values_varpi_lt_1'])]
        + [('index/sector_%s.json' % s_, _SECTOR) for s_ in ('A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o')]
        + [('index/index_certificate.json', ['sector_A_ee', 'sector_A_oe', 'sector_A_eo', 'sector_A_oo', 'sector_E_e',
                                             'sector_E_o', 'common_eps', 's3_checks', 's2_checks', 'index', 'nullity']),
           ('derived', ['index_value', 'G_invariant'])],
    'cor:gap': [('derived', ['ell_max', 'delta_min', 'gap'])],
    'prop:rot-existence': [
        ('rot/step2_exact.json', ['sigma_bar_ge_1', 'residual_in_C_rot', 'residual_support', 'eta_enclosure']),
        ('rot/step3_linear.json', ['Z0_lt_1', 'sigma_bar_ge_1', 'Theta_plus', 'unknowns']),
        ('rot/step4_z1.json', ['rows', 'shell_columns', 'block_columns', 'columns_in_C_rot', 'Z1_lt_1']),
        ('rot/step5_radii_certificate.json', ['Z0_plus_Z1_lt_1', 'p_r_min', 'p_r_max', 'p_r_min_decimal', 'p_r_max_decimal']),
        ('derived', ['values_Z0_plus_Z1', 'values_p_r_min', 'values_p_r_max', 'recomputed_p_r_min', 'recomputed_p_r_max'])],
    'thm:rot': [('post/rot_step6_postprocessing.json', ['delta_lt_sigma_bar', 'immersion', 'entropy_lt_2']),
                ('derived', ['rot_entropy_display', 'values_delta_lt_sigma_bar', 'values_immersion', 'values_entropy_lt_2'])],
    'cor:least': [('post/step7_entropy_comparison.json', ['rot_entropy_lt_D3', 'rot_entropy_lt_2', 'gap_lower_display',
                                                          'gap_upper_display']),
                  ('derived', ['gap_recomputed', 'step7_inputs'])],
}
# flags of the step JSONs that must have exactly these values: (file, key, value, statement)
REQUIRED_FLAGS = [
    ('prop:existence', 'existence/ex_radii.json', 'verified', True, 'the radii certificate is verified'),
    ('prop:existence', 'existence/ex_radii.json', 'Z1_provisional', False, 'Z1 is not provisional'),
    ('prop:existence', 'existence/z1_z1.json', 'provisional', False, 'Z1 is not provisional'),
    ('prop:rot-existence', 'rot/step5_radii_certificate.json', 'verified', True, 'the rotational radii certificate is verified'),
    ('thm:index', 'index/index_certificate.json', 'all_checks_passed', True, 'the index certificate passed all its checks'),
] + [('thm:index', 'index/sector_%s.json' % s_, 'passed', True, 'sector %s passed' % s_)
     for s_ in ('A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o')]
# sha256 of the published A' (archive); any A' is admissible, so a different A' (--regenerate-ak) is reported, not failed
PUBLISHED_SHA256 = {'aprime_Ahat.npy': '840069883a0cecc92e4aa80d2e62b093aacd66d013c21863f50f0ee2d31721aa',
                    'aprime_S.npy': '2947a839ad1452766fb6c3d17ede96dc98244ad4310424bd21c35916a695dbae'}
# a run of rot/run_chain.sh also writes steps 6 and 7 into rot/; verify.py copies them to post/ (names below)
ROT_COPIES = {('rot', 'step6_postprocessing.json'): 'rot_step6_postprocessing.json',
              ('rot', 'post_quantities.json'): 'rot_post_quantities.json',
              ('rot', 'step7_entropy_comparison.json'): 'step7_entropy_comparison.json'}


def fr(v):
    """exact rational value of a certified decimal string ('1.23E-4'), 'p/q', or [num, den]."""
    if isinstance(v, (list, tuple)) and len(v) == 2 and all(isinstance(x, (int, str)) for x in v):
        try:
            return Fr(int(v[0]), int(v[1]))
        except ValueError:
            pass
    return Fr(str(v).strip())


def dec(x, digits=12):
    return '%.*g' % (digits, float(x))


def dec_out(x, up, digits=17):
    """decimal string of the rational x rounded upward (up=True) or downward to the given number of significant digits."""
    x = Fr(x)
    if x == 0:
        return '0'
    a = abs(x); e = len(str(a.numerator)) - len(str(a.denominator))
    while Fr(10) ** e > a:
        e -= 1
    while Fr(10) ** (e + 1) <= a:
        e += 1
    m = a * Fr(10) ** (digits - 1 - e)
    m = -((-m.numerator) // m.denominator) if up == (x > 0) else m.numerator // m.denominator
    t = str(m); e += len(t) - digits; t = t[:digits]        # carry: 99..9 -> 100..0
    return '%s%s.%sE%d' % ('-' if x < 0 else '', t[0], t[1:], e)


def load(d, group, name):
    p = os.path.join(d, group, name)
    return json.load(open(p)) if os.path.exists(p) else None


def as_bool(v):
    return v is True or v == 'True' or v == 'true'


def derived_checks(d):
    """checks computed here from certified decimals, in exact rational arithmetic (decimal strings are exact rationals)."""
    out = {}
    s6 = load(d, 'post', 'd3_step6_postprocessing.json')
    r6 = load(d, 'post', 'rot_step6_postprocessing.json')
    s7 = load(d, 'post', 'step7_entropy_comparison.json')
    ic = load(d, 'index', 'index_certificate.json')

    def add(thm, name, ref, statement, value, ok):
        out.setdefault(thm, []).append(dict(name=name, paper_ref=ref, statement=statement, value=value, **{'pass': bool(ok)},
                                            derived=True))
    if s6:
        lo, hi = map(fr, s6['entropy']['F_Sigma'])
        c0, rad = fr(CLAIMS['entropy_center']), fr(CLAIMS['entropy_radius'])
        add('thm:main (2)', 'entropy_display', 'thm:main, eq:FI',
            f"lambda(Sigma) = E(U_*) in [{s6['entropy']['F_Sigma'][0]}, {s6['entropy']['F_Sigma'][1]}] (step 6), and this "
            f"interval lies in {CLAIMS['entropy_center']} +- {CLAIMS['entropy_radius']}",
            'max deviation %s' % dec(max(c0 - lo, hi - c0), 6), c0 - rad <= lo and hi <= c0 + rad)
        add('thm:main (2)', 'entropy_lt_2', 'lem:embedded', 'E(U_*) < 2 (Gaussian area < 2, so lambda(Sigma) = E(U_*))',
            s6['entropy']['F_Sigma'][1], hi < 2)
        clo, chi = map(fr, s6['c_star'])
        c0, rad = fr(CLAIMS['c_center']), fr(CLAIMS['c_radius'])
        add('thm:main (3)', 'c_display', 'thm:main',
            f"c = sigma_*^(-1/2) in [{s6['c_star'][0]}, {s6['c_star'][1]}] (step 6), contained in "
            f"{CLAIMS['c_center']} +- {CLAIMS['c_radius']}", 'max deviation %s' % dec(max(c0 - clo, chi - c0), 6),
            c0 - rad <= clo and chi <= c0 + rad)
    if s6 and ic:
        sup = fr(s6['immersion']['sup_Xbar_x_upper']); r0 = fr(s6['r0_exact'] if 'r0_exact' in s6 else s6['r0'])
        ell = (sup + r0) ** 2
        dmin = min(fr(v['delta_lower']) for v in ic['sectors'].values())
        add('cor:gap', 'ell_max', 'cor:gap', 'ell_max = (sup|Xbar_x| + r0)^2 (exact, from step 6 and r0 = r_min)',
            dec(ell), True)
        add('cor:gap', 'delta_min', 'tab:sectors', 'min over the six sectors of the certified lower bounds of delta_s',
            dec(dmin), dmin > 0)
        add('cor:gap', 'gap', 'cor:gap', f"delta_min / ell_max >= {CLAIMS['gap']} (every nonzero eigenvalue of L)",
            dec(dmin / ell), dmin / ell >= fr(CLAIMS['gap']))
    if ic:
        add('thm:index', 'index_value', 'thm:index', f"index = {CLAIMS['index']} and nullity = {CLAIMS['nullity']} as stated",
            [ic.get('index'), ic.get('nullity')],
            ic.get('all_checks_passed') is True and ic.get('index') == CLAIMS['index'] and ic.get('nullity') == CLAIMS['nullity'])
        a = ic['sectors'].get('A_ee', {})
        add('thm:index', 'G_invariant', 'thm:index (3)', 'sector A1\' (G-invariant functions): m = 3 negative eigenvalues, z = 0',
            [a.get('m'), a.get('z')], a.get('m') == 3 and a.get('z') == 0 and a.get('passed') is True)
    if r6:
        lo, hi = map(fr, r6['entropy']['F_Sigma'])
        a, b = map(fr, CLAIMS['rot_entropy'])
        add('thm:rot', 'rot_entropy_display', 'thm:rot',
            f"lambda(Sigma_rot) in [{r6['entropy']['F_Sigma'][0]}, {r6['entropy']['F_Sigma'][1]}] (step 6), contained in "
            f"[{CLAIMS['rot_entropy'][0]}, {CLAIMS['rot_entropy'][1]}]", r6['entropy']['F_Sigma'], a <= lo and hi <= b)
    if s7 and s6 and r6:
        g = fr(s6['entropy']['F_Sigma'][0]) - fr(r6['entropy']['F_Sigma'][1])
        add('cor:least', 'gap_recomputed', 'thm:rot',
            f"lambda(Sigma) - lambda(Sigma_rot) >= lower(E(U_*)) - upper(E(U_rot)) >= {CLAIMS['entropy_gap']}, from the two "
            f"step-6 certificates", dec(g), g >= fr(CLAIMS['entropy_gap']))
        add('cor:least', 'step7_inputs', 'thm:rot', 'step 7 compared the same enclosures as the two step-6 certificates',
            'equal', s7['F_rot'] == r6['entropy']['F_Sigma'] and s7['F_Sigma_D3'] == s6['entropy']['F_Sigma'])
    return out


def _step_check(j, name):
    for c in (j or {}).get('checks', []):
        if c.get('name') == name:
            return c
    return None


def value_checks(d):
    """the decisive inequalities, recomputed in exact rational arithmetic from the values reported by the step JSONs
    (never from their 'pass' flags).  Each check also requires that the stored checks and flags of the step JSON that
    assert the same inequality are present and agree with the recomputed result."""
    out = {}
    ex, al = load(d, 'existence', 'ex_radii.json'), load(d, 'existence', 'ex_alpha.json')
    z0, z1 = load(d, 'existence', 'ex_z0.json'), load(d, 'existence', 'z1_z1.json')
    r5, r3, r4 = (load(d, 'rot', 'step5_radii_certificate.json'), load(d, 'rot', 'step3_linear.json'),
                  load(d, 'rot', 'step4_z1.json'))
    s3 = load(d, 'index', 's3_eps.json')
    s6, r6 = load(d, 'post', 'd3_step6_postprocessing.json'), load(d, 'post', 'rot_step6_postprocessing.json')

    def add(thm, name, ref, statement, fn):
        """fn() -> (value, inequality holds, [(label, stored pass flag or None if absent)])."""
        try:
            value, ineq, stored = fn()
            missing = [lab for lab, v in stored if v is None]
            disagree = [lab for lab, v in stored if v is not None and as_bool(v) != bool(ineq)]
            ok = bool(ineq) and not missing and not disagree
            if missing or disagree:
                value = '%s; stored flags missing %s, disagreeing %s' % (value, missing, disagree)
        except Exception as e:              # noqa: BLE001  (a missing or malformed value fails the check)
            value, ok = 'error: %s: %s' % (type(e).__name__, e), False
        out.setdefault(thm, []).append(dict(name=name, paper_ref=ref, statement=statement, value=value,
                                            **{'pass': bool(ok)}, derived=True))

    def flag(j, f, name):
        c = _step_check(j, name)
        return ('%s:%s' % (f, name), None if c is None else c.get('pass'))

    def topflag(j, f, key):
        return ('%s:%s' % (f, key), (j or {}).get(key))

    def radii(thm, j, f, Y0, Z0, Z1, checks_min, checks_max, decimal_keys):
        """Z0 + Z1 < 1 and p(r) < 0 for the radii certificate j (file f); checks_*: names of the stored checks of p."""
        zz = _step_check(j, 'Z0_plus_Z1' if thm == 'prop:existence' else 'Z0_plus_Z1_lt_1')
        add(thm, 'values_Z0_plus_Z1', 'eq:radii',
            'Z0 + Z1 < 1, with Z0 and Z1 the largest of the upper bounds reported by the step JSONs, and the value of the '
            'stored check < 1',
            lambda: (dec_out(Z0() + Z1(), True), Z0() + Z1() < 1 and fr(zz['value']) < 1,
                     [(f + ':' + zz['name'], zz.get('pass')), topflag(j, f, 'Z0_plus_Z1_lt_1')]))
        for w, names in (('min', checks_min), ('max', checks_max)):
            keys = ['p_at_r_' + w] + [k % w for k in decimal_keys]
            add(thm, 'values_p_r_' + w, 'eq:radii',
                'p(r_%s) < 0: the reported upper bounds %s and the values of the stored checks %s are negative'
                % (w, ', '.join(keys), ', '.join(names)),
                lambda keys=keys, names=names: (
                    j[keys[0]], all(fr(j[k]) < 0 for k in keys) and all(fr(_step_check(j, n)['value']) < 0 for n in names),
                    [flag(j, f, n) for n in names]))

            def rec(w=w, names=names):
                r, Z2 = fr(j['r_%s_exact' % w]), fr(j['Z2_at_r_%s' % w])
                p = Z2 * r * r - (1 - Z0() - Z1()) * r + Y0()
                return dec_out(p, True), r > 0 and p < 0, [flag(j, f, n) for n in names]
            add(thm, 'recomputed_p_r_' + w, 'eq:radii',
                'p(r_%s) = Z2(r_%s) r_%s^2 - (1 - Z0 - Z1) r_%s + Y0 < 0, recomputed exactly at the exact radius r_%s_exact '
                'from the reported upper bounds Y0, Z0, Z1 (largest over the step JSONs) and Z2_at_r_%s' % ((w,) * 6), rec)

    if ex:
        radii('prop:existence', ex, 'existence/ex_radii.json',
              lambda: max(fr(ex['Y0']), fr(al['Y0'])), lambda: max(fr(ex['Z0']), fr(z0['Z0'])),
              lambda: max(fr(ex['Z1']), fr(z1['Z1'])), ['p_at_r_min'], ['p_at_r_max'], [])
    if r5:
        radii('prop:rot-existence', r5, 'rot/step5_radii_certificate.json',
              lambda: max(fr(r5['Y0']), fr(r3['Y0'])), lambda: max(fr(r5['Z0']), fr(r3['Z0'])),
              lambda: max(fr(r5['Z1']), fr(r4['Z1'])), ['p_r_min', 'p_r_min_decimal'], ['p_r_max', 'p_r_max_decimal'],
              ['p_at_r_%s_decimal'])
    if s3:
        f = 'index/s3_eps.json'
        add('thm:index', 'values_rho_lt_1', 'lem:neumann', 'varrho < 1: the reported upper bound values.rho and the value of '
            'the stored check rho_lt_1 are < 1',
            lambda: (s3['values']['rho'], fr(s3['values']['rho']) < 1 and fr(_step_check(s3, 'rho_lt_1')['value']) < 1,
                     [flag(s3, f, 'rho_lt_1')]))

        def varpi():
            v = s3['values']
            rec = fr(v['r']) / (fr(v['vartheta']) * fr(v['sigma_bar']))
            return (v['eta'], fr(v['eta']) < 1 and fr(_step_check(s3, 'varpi_lt_1')['value']) < 1 and rec < 1,
                    [flag(s3, f, 'varpi_lt_1')])
        add('thm:index', 'values_varpi_lt_1', 'eq:varpi', 'varpi < 1: the reported upper bound values.eta, the value of the '
            'stored check varpi_lt_1, and r/(vartheta sigma_bar) recomputed from values.r, values.vartheta, '
            'values.sigma_bar are < 1', varpi)
    for thm, j, f in (('thm:main (1)', s6, 'post/d3_step6_postprocessing.json'),
                      ('thm:rot', r6, 'post/rot_step6_postprocessing.json')):
        if not j:
            continue

        def delta(j=j, f=f):
            dl = fr(j['r0_exact']) / fr(j['vartheta_lower']); sb = fr(j['sigma_bar_exact'])
            return (dec_out(dl, True), dl < sb and fr(_step_check(j, 'delta_lt_sigma_bar')['value']) < sb,
                    [flag(j, f, 'delta_lt_sigma_bar')])
        add(thm, 'values_delta_lt_sigma_bar', 'lem:perturbation', 'delta = r0_exact/vartheta_lower < sigma_bar_exact, and the '
            'value of the stored check delta_lt_sigma_bar < sigma_bar_exact', delta)

        def imm(j=j, f=f):
            m = fr(j['immersion']['min_Xbar_x_lower']) - fr(j['r0_exact'])
            return (dec_out(m, False), m > 0 and fr(_step_check(j, 'immersion')['value']) > 0
                    and fr(j['immersion']['min_Xstar_x_lower']) > 0,
                    [flag(j, f, 'immersion'), ('%s:immersion.verified_min_gt_r0' % f, j['immersion'].get('verified_min_gt_r0'))])
        add(thm, 'values_immersion', 'lem:embedded', 'min|X_*,x| >= min|Xbar_x| - r0 > 0, recomputed from '
            'immersion.min_Xbar_x_lower and r0_exact; the stored lower bounds of min|X_*,x| are > 0', imm)

        def ent(j=j, f=f):
            encs = [j['entropy']['F_Sigma'], _step_check(j, 'entropy_lt_2')['value']]
            st = [flag(j, f, 'entropy_lt_2')]
            if 'F_lt_2' in j['entropy']:
                st.append(('%s:entropy.F_lt_2' % f, j['entropy']['F_lt_2']))
            return (j['entropy']['F_Sigma'][1], all(fr(a) <= fr(b) < 2 for a, b in encs), st)
        add(thm, 'values_entropy_lt_2', 'lem:embedded', 'E(U_*) < 2 (hence Sigma is embedded): the upper ends of the '
            'enclosure entropy.F_Sigma and of the stored check entropy_lt_2 are < 2', ent)
        if thm == 'thm:main (1)':
            def j3(j=j, f=f):
                encs = [j['I3']['I3_Sigma'], _step_check(j, 'J3_nonzero')['value']]
                return (j['I3']['I3_Sigma'], all(fr(a) <= fr(b) and (fr(a) > 0 or fr(b) < 0) for a, b in encs),
                        [flag(j, f, 'J3_nonzero')])
            add(thm, 'values_J3_nonzero', 'eq:ball-enclosures', 'J3(U_*) != 0: the enclosure I3.I3_Sigma and the value of '
                'the stored check J3_nonzero do not contain 0', j3)
    return out


MANIFEST_PARTS = ('existence', 'rot', 'index', 'post')
MANIFEST_SECTIONS = ('certificates', 'outputs', 'files')     # sections of MANIFEST.json keyed by the path in the part


def manifest_checks(d):
    """compare the sha256 of the files of each part with its MANIFEST.json.  Every file listed in one of the sections
    MANIFEST_SECTIONS that is present must have the recorded sha256, and every step JSON of the part must be listed.
    Files that are not listed (README files, subdirectories of further tests) are ignored."""
    out = []
    for part in MANIFEST_PARTS:
        pdir = os.path.join(d, part)
        st = (f'every file of {part}/ listed in {part}/MANIFEST.json has the recorded sha256, and every step JSON of '
              f'{part}/ is listed')
        try:
            man = json.load(open(os.path.join(pdir, 'MANIFEST.json')))
            rec = {}
            for sec in MANIFEST_SECTIONS:
                for k, v in (man.get(sec) or {}).items():
                    if isinstance(v, dict) and isinstance(v.get('sha256'), str):
                        rec.setdefault(k, v['sha256'])
            bad, n = [], 0
            for k, h in sorted(rec.items()):
                p = os.path.join(pdir, k)
                if os.path.isfile(p):
                    n += 1
                    if sha256_file(p) != h:
                        bad.append(k + ' (sha256 differs)')
            for p in sorted(glob.glob(os.path.join(pdir, '*.json'))):
                nm = os.path.basename(p)
                if nm != 'MANIFEST.json' and nm not in rec:
                    bad.append(nm + ' (not in MANIFEST.json)')
            value, ok = ('%d files match' % n if not bad else 'MISMATCH: ' + ', '.join(bad)), not bad and n > 0
        except Exception as e:              # noqa: BLE001
            value, ok = 'error: %s: %s' % (type(e).__name__, e), False
        out.append(dict(name='manifest_' + part, paper_ref='-', statement=st, value=value, **{'pass': bool(ok)}))
    return out


def consistency_checks(d):
    out = []
    def add(name, statement, value, ok):
        out.append(dict(name=name, paper_ref='-', statement=statement, value=value, **{'pass': bool(ok)}))
    ex = load(d, 'existence', 'ex_radii.json'); s6 = load(d, 'post', 'd3_step6_postprocessing.json')
    r5 = load(d, 'rot', 'step5_radii_certificate.json'); r6 = load(d, 'post', 'rot_step6_postprocessing.json')
    s3 = load(d, 'index', 's3_eps.json')
    if ex and s6:
        add('d3_r0', 'step 6 (D3) used r0 = r_min of the existence certificate (exactly)',
            s6['r0'], fr(s6['r0_exact']) == fr(ex['r_min_exact']))
        add('d3_ubar', 'existence certificate and step 6 refer to the same Ubar (sha256)', ex['ubar_sha256'][:16],
            ex['ubar_sha256'] == s6['ubar_sha256'])
    if r5 and r6:
        add('rot_r0', 'step 6 (rot) used r0 >= r_min of the rotational existence certificate', r6['r0'],
            fr(r6['r0_exact']) >= fr(r5['r_min_exact']))
        add('rot_ubar', 'rotational existence certificate and step 6 refer to the same Ubar_rot', r5['ubar_sha256'][:16],
            r5['ubar_sha256'] == r6['ubar_sha256'])
    if ex and s3:
        add('index_r', 'the index chain used r = r_min of the existence certificate', s3['values']['r'],
            fr(s3['values']['r']) >= fr(ex['r_min_exact']) and s3['ubar_sha256'] == ex['ubar_sha256'])
    for (group, a), b in ROT_COPIES.items():
        pa, pb = os.path.join(d, group, a), os.path.join(d, 'post', b)
        if os.path.exists(pa):
            add(f'rot_{a}_copy', f'rot/{a} is identical to post/{b}', 'sha256',
                os.path.exists(pb) and sha256_file(pa) == sha256_file(pb))
    for group, a, b in DUPLICATES:
        A, B = load(d, group, a), load(d, group, b)
        if A and B:
            add(f'{a}_consistent', f'{a} has the same checks as {b}', len(A.get('checks', [])),
                [(c['name'], c['value'], c['pass']) for c in A.get('checks', [])] ==
                [(c['name'], c['value'], c['pass']) for c in B.get('checks', [])])
    return out


def inputs_record(d):
    """sha256 of the inputs; compared with the hashes recorded in the certificates where available."""
    rec = {}
    ex = load(d, 'existence', 'ex_radii.json') or {}
    man = load(d, 'existence', 'MANIFEST.json') or {}
    r5 = load(d, 'rot', 'step5_radii_certificate.json') or {}
    rman = load(d, 'rot', 'MANIFEST.json') or {}
    iman = load(d, 'index', 'MANIFEST.json') or {}

    def one(key, path, recorded, note):
        e = dict(path=os.path.relpath(path, ROOT) if os.path.exists(path) else None, note=note, recorded_sha256=recorded)
        if os.path.exists(path):
            e['sha256'] = sha256_file(path); e['bytes'] = os.path.getsize(path)
            e['matches_record'] = (e['sha256'] == recorded) if recorded else None
        rec[key] = e
    one('ubar_T250.json', os.path.join(ROOT, 'data', 'existence', 'ubar_T250.json'), ex.get('ubar_sha256'),
        'approximate zero Ubar of the D3 x Z2 problem (binary64 coefficients, read as exact dyadic rationals)')
    one('ubar_T500.json', os.path.join(ROOT, 'data', 'rot', 'ubar_T500.json'), r5.get('ubar_sha256'),
        'approximate zero Ubar_rot of the rotational problem')
    one('s3_AK.npy', os.path.join(ROOT, 'data', 'rot', 's3_AK.npy'),
        (rman.get('inputs', {}).get('s3_AK.npy') or {}).get('sha256'),
        'approximate inverse A_K of the rotational problem (binary64, used exactly)')
    one('g_K200.json', os.path.join(ROOT, 'data', 'index', 'g_K200.json'),
        (iman.get('certificates', {}).get('g_K200.json') or {}).get('sha256'),
        'trigonometric polynomial g ~ 1/|Xbar_x|^2 of the index computation (any g is admissible)')
    rf = man.get('run_files', {})
    for k, note in (('aprime_Ahat.npy', "integer matrix Ahat of the approximate inverse A' = diag(2^-S) Ahat (16.8 GB, "
                                        "archive; not in the repository)"),
                    ('aprime_S.npy', "row exponents S of A' (archive)")):
        rec[k] = dict(path=None, note=note, recorded_sha256=(rf.get(k) or {}).get('sha256'),
                      bytes=(rf.get(k) or {}).get('bytes'), published_sha256=PUBLISHED_SHA256[k],
                      is_published=(rf.get(k) or {}).get('sha256') == PUBLISHED_SHA256[k])
    return rec


def required_checks(groups, d, cons=()):
    """one entry per required check and flag: present and passing, or the reason why not (never raises)."""
    out = []
    for part in MANIFEST_PARTS:             # sha256 of the step files against the manifests (manifest_checks)
        cs = [c for c in cons if c.get('name') == 'manifest_' + part]
        out.append(dict(theorem='-', source='%s/MANIFEST.json' % part, name='manifest_' + part,
                        status='missing' if not cs else ('pass' if all(c['pass'] for c in cs) else 'FAIL')))
    for thm, items in REQUIRED.items():
        have = {}
        for c in groups.get(thm, []):
            have.setdefault(('derived' if c.get('derived') else c.get('source'), c.get('name')), []).append(c)
        for src, names in items:
            for nm in names:
                cs = have.get((src, nm), [])
                st = 'missing' if not cs else ('pass' if all(c['pass'] for c in cs) else 'FAIL')
                out.append(dict(theorem=thm, source=src, name=nm, status=st))
    for thm, f, key, val, statement in REQUIRED_FLAGS:
        group, nm = f.split('/')
        try:
            j = load(d, group, nm)
        except Exception:
            j = None
        if not isinstance(j, dict) or key not in j:
            st = 'missing'
        else:
            st = 'pass' if j[key] is val else 'FAIL'
        out.append(dict(theorem=thm, source=f, name='%s = %s' % (key, val), statement=statement, status=st))
    # no step JSON may carry a top-level key ending in 'provisional' with a value other than False
    for p in sorted(glob.glob(os.path.join(d, '*', '*.json'))):
        try:
            j = json.load(open(p))
        except Exception:
            continue
        if isinstance(j, dict):
            for k, v in j.items():
                if k.lower().endswith('provisional') and v is not False:
                    out.append(dict(theorem='-', source=os.path.relpath(p, d), name='%s = False' % k,
                                    statement='no provisional input', status='FAIL'))
    return out


def _safe(name, fn, *args, default=None):
    """run fn; on an exception return (default, failing check) so that assembly reports NOT CERTIFIED instead of crashing."""
    try:
        return fn(*args), None
    except Exception as e:                  # noqa: BLE001  (any error makes the certificate fail)
        return default, dict(name=name + '_error', paper_ref='-', statement='%s raised %s: %s' % (name, type(e).__name__, e),
                             value='error', **{'pass': False})


def environment(d):
    env = dict(assembled_with=dict(python=sys.version.split()[0], platform=platform.platform()))
    for mod, name in (('flint', 'python_flint'), ('numpy', 'numpy'), ('scipy', 'scipy'), ('mpmath', 'mpmath'), ('numba', 'numba')):
        try:
            m = __import__(mod); env['assembled_with'][name] = getattr(m, '__version__', '?')
        except Exception:
            env['assembled_with'][name] = None
    e = load(d, 'index', 'envinfo.json')
    if e:
        env['index_run'] = {k: v for k, v in e.items() if k in ('python', 'platform', 'numpy', 'scipy', 'mpmath', 'python_flint',
                                                                'flint_versions', 'cpu')}
    # FLINT / python-flint versions recorded by the step JSONs (each step requires FLINT 3.6.0, python-flint 0.9.0)
    fv = {}
    for p in sorted(glob.glob(os.path.join(d, '*', '*.json'))):
        try:
            j = json.load(open(p))
        except Exception:
            continue
        if isinstance(j, dict) and isinstance(j.get('flint_versions'), dict):
            fv.setdefault(json.dumps(j['flint_versions'], sort_keys=True), []).append(os.path.relpath(p, d))
    env['step_flint_versions'] = {k: len(v) for k, v in fv.items()}
    return env


def main(d, out):
    d = os.path.abspath(d); out = os.path.abspath(out); os.makedirs(out, exist_ok=True)
    groups = {t[0]: [] for t in THEOREMS}
    files, missing, seen = {}, [], set()
    for thm, group, names in ASSIGN:
        for nm in names:
            j = load(d, group, nm)
            if j is None:
                missing.append(f'{group}/{nm}'); continue
            seen.add((group, nm))
            files[f'{group}/{nm}'] = sha256_file(os.path.join(d, group, nm))
            for c in j.get('checks', []):
                if c.get('rigorous') in (False, 'False'):
                    continue
                groups[thm].append(dict(c, source=f'{group}/{nm}', **{'pass': as_bool(c['pass'])}))
    other = []
    nonrig = []
    for f in sorted(glob.glob(os.path.join(d, '*', '*.json'))):
        group, nm = os.path.basename(os.path.dirname(f)), os.path.basename(f)
        if group not in ('existence', 'rot', 'post', 'index') or (group, nm) in seen:
            continue
        if (group, nm) in ROT_COPIES:          # byte copies of post/rot_*; checked in consistency_checks
            continue
        files[f'{group}/{nm}'] = sha256_file(f)
        try:
            j = json.load(open(f))
        except Exception:
            continue
        if not isinstance(j, dict):
            continue
        for c in j.get('checks', []):
            c = dict(c, source=f'{group}/{nm}', **{'pass': as_bool(c['pass'])})
            if (group, nm) in NONRIGOROUS or c.get('rigorous') in (False, 'False'):
                nonrig.append(c)
            elif not any((group, nm) == (g, a) for g, a, _ in DUPLICATES):
                other.append(c)
    errors = []
    der, err = _safe('derived_checks', derived_checks, d, default={})
    errors += [err] if err else []
    for thm, cs in der.items():
        groups[thm].extend(cs)
    val, err = _safe('value_checks', value_checks, d, default={})
    errors += [err] if err else []
    for thm, cs in val.items():
        groups[thm].extend(cs)
    # thm:main (1) rests on prop:existence; thm:rot on prop:rot-existence; cor:gap on thm:index and step 6
    cons, err = _safe('consistency_checks', consistency_checks, d, default=[])
    cons = cons + ([err] if err else [])
    man, err = _safe('manifest_checks', manifest_checks, d, default=[])
    cons = cons + man + ([err] if err else [])
    hashes, err = _safe('code_hashes', check_all, d, default=dict(ok=False, serious=['check_all failed'], results=[]))
    errors += [err] if err else []
    inputs, err = _safe('inputs_record', inputs_record, d, default={})
    errors += [err] if err else []
    inputs_ok = not err and all(v.get('matches_record') is not False for v in inputs.values())
    quants, err = _safe('quantities', quantities.collect, d, default={})
    errors += [err] if err else []
    required = required_checks(groups, d, cons)
    req_bad = [r for r in required if r['status'] != 'pass']
    other = other + errors
    all_rig = [c for cs in groups.values() for c in cs] + other
    n_fail = sum(not c['pass'] for c in all_rig) + sum(not c['pass'] for c in cons)
    empty = [t for t, cs in groups.items() if not cs]
    verdict_ok = n_fail == 0 and not missing and not empty and not req_bad and hashes['ok'] and inputs_ok
    verdict = ('ALL %d CHECKS PASS: prop:existence, thm:main (1)-(3), thm:index, cor:gap, prop:rot-existence, thm:rot and '
               'cor:least are certified by the computation.' % (len(all_rig) + len(cons))) if verdict_ok else (
        'NOT CERTIFIED: %d failing checks, missing files %s, statements without checks %s, required checks missing or '
        'failing %s, code hashes %s, inputs %s'
        % (n_fail, missing, empty, ['%s/%s: %s' % (r['source'], r['name'], r['status']) for r in req_bad],
           'ok' if hashes['ok'] else '%d mismatches %s%s' % (len(hashes['serious']), hashes['serious'][:4],
                                                             ' ...' if len(hashes['serious']) > 4 else ''),
           'ok' if inputs_ok else 'MISMATCH'))
    cert = dict(
        readme=("Assembled certificate of the computer-assisted proofs of 'A shrinking torus without rotational symmetry' "
                "(shrinking_torus.assemble). theorems: for each statement of the paper (by LaTeX label) the checks that "
                "prove it; each check has name, paper_ref (LaTeX label of the inequality or table), statement, value (the "
                "certified bound, an outward-rounded decimal or exact integer), pass, and source (the step JSON). Checks with "
                "derived = true are computed by this module in exact rational arithmetic from certified decimals. "
                "quantities: the named certified bounds (kind upper/lower/enclosure/exact/string, value, source), used by "
                "scripts/check_paper_numbers.py. required_checks: the checks and flags that must be present and pass for each "
                "statement (assemble.REQUIRED, REQUIRED_FLAGS), with status pass/FAIL/missing. "
                "consistency: cross-checks between the step certificates, and the comparison of the sha256 of the step files with "
                "the MANIFEST.json of each part (manifest_*, required). nonrigorous_crosschecks: floating-point "
                "cross-checks that the proof does not use. inputs, certificate_files, code: sha256 checksums; "
                "code_hash_consistency: comparison of the code hashes recorded in the step JSONs with the files of this "
                "package. verdict: one line."),
        created=time.strftime('%Y-%m-%d %H:%M:%S %Z'),
        source_dir=os.path.relpath(d, ROOT) if d.startswith(ROOT + os.sep) else d, claims=CLAIMS,
        theorems=[dict(label=t, title=title, statement=st, checks=groups[t],
                       all_pass=(bool(groups[t]) and all(c['pass'] for c in groups[t])
                                 and not any(r['theorem'] == t for r in req_bad))) for t, title, st in THEOREMS],
        required_checks=required,
        quantities=quants,
        other_checks=other, consistency=cons, nonrigorous_crosschecks=nonrig, missing_files=missing,
        inputs=inputs, certificate_files=files, code=code_inventory(),
        code_hash_consistency=dict(ok=hashes['ok'], serious=hashes['serious'],
                                   differences=[dict(file=r['file'], mismatches=r['mismatches']) for r in hashes['results']
                                                if r['mismatches']]),
        environment=environment(d), all_checks_pass=verdict_ok, verdict=verdict)
    if os.path.exists(os.path.join(d, 'SOURCES.json')):
        cert['sources'] = json.load(open(os.path.join(d, 'SOURCES.json')))
    json.dump(cert, open(os.path.join(out, 'CERTIFICATE.json'), 'w'), indent=1)
    open(os.path.join(out, 'CERTIFICATE.md'), 'w').write(markdown(cert))
    print(verdict)
    return verdict_ok


def _cell(x, n=60):
    s = x if isinstance(x, str) else json.dumps(x)
    s = s.replace('|', '\\|').replace('\n', ' ')
    return s if len(s) <= n else s[:n - 3] + '...'


def markdown(c):
    L = ['# Certificate: A shrinking torus without rotational symmetry', '',
         f"Assembled {c['created']} from `{c['source_dir']}`.", '']
    if c.get('sources'):
        L += ['Sources of the step certificates:', ''] + ['- %s: %s' % kv for kv in c['sources'].items()] + ['']
    L += [
         'Each row is one inequality or exact condition verified by the computation. *value* is the certified bound '
         '(outward-rounded decimal) or exact integer; *derived* rows are computed by `shrinking_torus.assemble` in exact '
         'rational arithmetic from certified decimals.', '']
    for t in c['theorems']:
        L += [f"## {t['label']}: {t['title']}", '', t['statement'], '',
              '| check | paper | statement | certified value | pass | source |', '|---|---|---|---|---|---|']
        for k in t['checks']:
            L.append('| %s | %s | %s | %s | %s | %s |' % (k['name'], k['paper_ref'], _cell(k['statement'], 110),
                                                         _cell(k['value'], 40), 'PASS' if k['pass'] else '**FAIL**',
                                                         'derived' if k.get('derived') else k['source']))
        L.append('')
    if c['other_checks']:
        L += ['## Other checks', '', '| check | paper | statement | value | pass | source |', '|---|---|---|---|---|---|']
        L += ['| %s | %s | %s | %s | %s | %s |' % (k['name'], k['paper_ref'], _cell(k['statement'], 110), _cell(k['value'], 40),
                                                 'PASS' if k['pass'] else '**FAIL**', k['source']) for k in c['other_checks']]
        L.append('')
    L += ['## Consistency between the step certificates', '', '| check | statement | value | pass |', '|---|---|---|---|']
    L += ['| %s | %s | %s | %s |' % (k['name'], _cell(k['statement'], 110), _cell(k['value'], 30),
                                     'PASS' if k['pass'] else '**FAIL**') for k in c['consistency']]
    L += ['', '## Non-rigorous cross-checks (not used by the proof)', '']
    L += ['- %s (%s): %s -> %s' % (k['name'], k['source'], k['statement'], _cell(k['value'], 40)) for k in c['nonrigorous_crosschecks']]
    L += ['', '## Inputs', '', '| file | sha256 | recorded in certificate | note |', '|---|---|---|---|']
    for k, v in c['inputs'].items():
        L.append('| %s | %s | %s | %s |' % (k, (v.get('sha256') or '(not in repository)')[:16] + ('...' if v.get('sha256') else ''),
                                           ((v.get('recorded_sha256') or '-')[:16] + '...' if v.get('recorded_sha256') else '-')
                                           + {True: ' (match)', False: ' **(MISMATCH)**', None: ''}[v.get('matches_record')],
                                           v['note']))
    rq = c.get('required_checks', [])
    bad = [r for r in rq if r['status'] != 'pass']
    L += ['', '## Required checks', '',
          '%d checks and flags are required (`assemble.REQUIRED`, `REQUIRED_FLAGS`); %s.' % (
              len(rq), 'all are present and pass' if not bad else '%d are missing or fail' % len(bad))]
    L += ['- %s `%s` (%s): **%s**' % (r['theorem'], r['name'], r['source'], r['status']) for r in bad]
    L += ['', '## Code', '',
          'The step JSONs record the sha256 of the code files of their directory at run time. Comparison with this '
          'package: **%s**.' % ('consistent' if c['code_hash_consistency']['ok'] else 'INCONSISTENT'), '']
    for r in c['code_hash_consistency']['differences']:
        for m in r['mismatches']:
            L.append('- `%s`: recorded `%s` %s (%s)%s' % (r['file'], m['key'], m['status'],
                                                         {True: 'USED by the writing step', False: 'not imported by the writing step',
                                                          None: 'n/a'}[m['used']], (': ' + m['note']) if m.get('note') else ''))
    L += ['', '<details><summary>sha256 of every code file</summary>', '', '```']
    L += ['%s  %s' % (v, k) for k, v in c['code'].items()]
    L += ['```', '</details>', '', '## Environment', '', '```', json.dumps(c['environment'], indent=1), '```', '',
          '## Verdict', '', '**' + c['verdict'] + '**', '']
    return '\n'.join(L)


if __name__ == '__main__':
    sys.exit(0 if main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else sys.argv[1]) else 1)
