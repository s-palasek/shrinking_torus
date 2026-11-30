"""Step 6: final certificate and manifest.

Reads the sector JSONs of step 4 and the results of steps 2, 3, 5; states index = sum mult*m_s and nullity =
sum mult*z_s if and only if every check passed (prop:count in the six sectors, by the Arb dominance test; the doubling
of E', E'' by lem:sectors; rho < 1, varpi < 1, one common eps_V), copies the result JSONs to the certificate directory
unchanged and writes MANIFEST.json (path, sha256, size of every run file, including the stored congruence matrices Y,
every certificate file, every code file, and the sha256 of the existence MANIFEST.json recorded by s3).
usage: s6_final.py run_dir cert_dir"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, shutil, time
from common_idx import TESTED, MULLIKEN, M_EXPECTED, Z_ROT, MULT, file_record, code_sha256, flint_versions, PROV_README
run, cert = sys.argv[1], sys.argv[2]
os.makedirs(cert, exist_ok=True)
S = {k: json.load(open(os.path.join(run, 'sectors', f'sector_{k}.json'))) for k in TESTED}
e3 = json.load(open(os.path.join(run, 's3_eps.json')))
e2 = json.load(open(os.path.join(run, 's2_exact.json')))
EX = e3['existence_certificate']
if not (EX.get('manifest_sha256') and EX.get('files')):
    raise RuntimeError('s3_eps.json does not record the existence MANIFEST and files')
if EX['format'] == 'exact':
    if not (all(f in EX['files'] for f in ('MANIFEST.json', 'ex_z0.json', 'z1_z1.json'))):
        raise RuntimeError('s3_eps.json: existence files missing')
for k in TESTED:
    if not (S[k].get('Y_files') and len(S[k]['Y_files']) == 2):
        raise RuntimeError(f'sector_{k}.json records no stored Y')
checks = []
def chk(name, ref, statement, value, ok):
    checks.append(dict(name=name, paper_ref=ref, statement=statement, value=value, **{'pass': bool(ok)}))
for k in TESTED:
    chk(f'sector_{k}', 'prop:count', f"counting test in {MULLIKEN[k]}: m_s = {S[k]['m']}, z_s = {S[k]['z']} "
        f"(n_-(A^+(-nu_s)) = {S[k]['count_upper']}, n_-(A^-(nu_s)) = {S[k]['count_lower']})",
        [S[k]['count_upper'], S[k]['count_lower']], S[k]['passed'] and all(c['pass'] for c in S[k]['checks']))
chk('common_eps', 'prop:eps', 'all sectors use the same eps_V and varpi (from s3_eps)', sorted({S[k]['eps'] for k in TESTED}),
    len({(S[k]['eps'], S[k]['eta']) for k in TESTED}) == 1)
chk('s3_checks', 'lem:neumann, eq:varpi', 'all checks of s3 passed (rho < 1, varpi < 1, tau, b_j, existence verified)',
    [c['name'] for c in e3['checks']], all(c['pass'] for c in e3['checks']))
chk('s2_checks', 'eq:V0', 'all exact checks of s2 passed', [c['name'] for c in e2['checks']], all(c['pass'] for c in e2['checks']))
ok = all(c['pass'] for c in checks)
N = sum(MULT[k] * S[k]['m'] for k in TESTED)
nul = sum(MULT[k] * S[k]['z'] for k in TESTED)
chk('index', 'thm:index', f'index(L) = {N}', N, ok)
chk('nullity', 'thm:index', f'dim ker L = {nul}', nul, ok)
table = {k: dict(mulliken=MULLIKEN[k], multiplicity=MULT[k], dim=S[k]['dim'], K=S[k]['K'], m=S[k]['m'], z=S[k]['z'],
                 nu=S[k]['nu'], delta_lower=S[k]['delta_lower'], eps_hat=S[k]['eps_hat'], d_lo=S[k]['d_lo'],
                 d_nu_plus_lower=S[k]['d_nu_plus_lower'],
                 count_upper_at_nu_minus=S[k]['count_upper'], count_lower_at_nu_plus=S[k]['count_lower'],
                 arb_margin_upper_lower=S[k]['margin_upper_lower'], arb_margin_lower_lower=S[k]['margin_lower_lower'],
                 passed=S[k]['passed'])
         for k in TESTED}
fin = dict(readme=("Final certificate of the Morse index and nullity of the shrinking torus Sigma = X_*(T) (index/s6_final.py). "
                   "all_checks_passed is True iff in each of the six sectors A1', A2', A2'', A1'', E'_c, E''_c the counting test of "
                   "prop:count passed, both inertias being certified by the dominance lemma applied to Y^T A Y in 200-bit Arb ball "
                   "arithmetic (no floating-point error analysis), with one common eps_V, rho < 1 and varpi < 1 from s3_eps.json, "
                   "whose inputs come from the existence certificate named in existence_certificate. Then index(L) = sum mult*m "
                   "and dim ker L = sum mult*z, and ker L is spanned by the three rotation fields. The statements index and "
                   "nullity are made only if all_checks_passed. arb_margin_* are rigorous lower bounds of "
                   "min_i(|T_ii| - sum_{j!=i}|T_ij|)." + PROV_README),
           all_checks_passed=bool(ok),
           index=(N if ok else None), nullity=(nul if ok else None),
           statement=(f"L = -Delta_Sigma + 1/2<X^T, grad> - (|A|^2 + 1/2) on L^2(Sigma, e^(-|X|^2/4) dA) has exactly {N} negative "
                      f"eigenvalues (with multiplicity) and kernel of dimension {nul}, spanned by <e_a x X, n>, a = 1,2,3."
                      if ok else "NOT CERTIFIED"),
           existence_certificate=EX, existence_manifest_sha256=EX['manifest_sha256'],
           eps=e3['values']['eps'], eps_parts={k: e3['values'][k] for k in ('eps1', 'eps2', 'eps3', 'eps4', 't_V', 'eps_Delta', 'rho')},
           eta=e3['values']['eta'], K_V=e2['K_V'], K_g=e2['K_g'], sectors=table, checks=checks,
           flint_versions=flint_versions())
json.dump(fin, open(os.path.join(run, 'index_certificate.json'), 'w'), indent=1)
import glob
GF = sorted(os.path.basename(f) for f in glob.glob(os.path.join(run, 'g_K*.json')))
CERTS = ['index_certificate.json', 's2_exact.json', 's3_eps.json', 's5_float_checks.json', 'envinfo.json'] + GF + \
        [os.path.join('sectors', f'sector_{k}.json') for k in TESTED]
for c in CERTS:
    shutil.copyfile(os.path.join(run, c), os.path.join(cert, os.path.basename(c)))
run_files = sorted(os.path.relpath(os.path.join(d, f), run) for d, _, fs in os.walk(run) for f in fs)
run_rec = {f: file_record(os.path.join(run, f)) for f in run_files}
for k in TESTED:                       # the stored congruence matrices Y are run files with the sha256 of the sector JSON
    for nm, rec in S[k]['Y_files'].items():
        rel = os.path.join('sectors', nm)
        if not (rel in run_rec and run_rec[rel]['sha256'] == rec['sha256']):
            raise RuntimeError(f'stored {nm} missing or changed')
man = dict(readme="Manifest of the float-free Morse-index computation (index/s6_final.py): run_files = path, sha256, size of "
           "every file of the run directory (Ubar copy, g, exact pickles, result JSONs, the congruence matrices "
           "sectors/Y_<sector>_{plus,minus}.npy); certificates = the same for the copies in this directory (byte copies of the "
           "run files); code_sha256 = every code file of the package index and the two imported files rigorous/exact.py, "
           "rigorous/common.py; flint_versions = the versions of FLINT and python-flint (required exactly: 3.6.0, 0.9.0); existence_certificate = the directory, format, keys and file hashes of the existence certificate "
           "read by s3; existence_manifest_sha256 = sha256 of the MANIFEST.json of that certificate.",
           created=time.strftime('%Y-%m-%d %H:%M:%S %Z'), run_dir=os.path.abspath(run),
           existence_certificate=EX, existence_manifest_sha256=EX['manifest_sha256'],
           all_checks_passed=bool(ok), index=fin['index'], nullity=fin['nullity'],
           run_files=run_rec,
           certificates={os.path.basename(c): file_record(os.path.join(cert, os.path.basename(c))) for c in CERTS},
           code_sha256=code_sha256(), flint_versions=flint_versions())
json.dump(man, open(os.path.join(cert, 'MANIFEST.json'), 'w'), indent=1)
print(json.dumps({k: v for k, v in fin.items() if k != 'readme'}, indent=1))
