"""Tests of the release (pytest).  The fast tests use only the standard library; test_rot_chain and
the existence tests need python-flint, numpy, scipy and numba (they are skipped otherwise)."""
import importlib.util, json, os, subprocess, sys
import pytest

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(R, 'src'))
sys.path.insert(0, os.path.join(R, 'scripts'))
sys.path.insert(0, os.path.join(R, 'tests'))
HAVE_FLINT = all(importlib.util.find_spec(m) for m in ('flint', 'numpy', 'scipy', 'numba'))


def test_code_hashes_consistent():
    from shrinking_torus.hashes import check_all
    res = check_all(os.path.join(R, 'certificates'))
    assert res['ok'], res['serious']


def test_assemble_shipped_certificates(tmp_path):
    from shrinking_torus import assemble
    assert assemble.main(os.path.join(R, 'certificates'), str(tmp_path))
    c = json.load(open(tmp_path / 'CERTIFICATE.json'))
    labels = [t['label'] for t in c['theorems']]
    for lab in ('prop:existence', 'thm:main (1)', 'thm:main (2)', 'thm:main (3)', 'thm:index', 'cor:gap',
                'prop:rot-existence', 'thm:rot', 'cor:least'):
        assert lab in labels
    assert all(t['all_pass'] for t in c['theorems'])
    assert c['quantities']['I.index']['value'] == 10 and c['quantities']['I.nullity']['value'] == 3


def test_assemble_detects_failure(tmp_path):
    """a certificate with one failing check must not be certified."""
    import shutil
    from shrinking_torus import assemble
    d = tmp_path / 'c'; shutil.copytree(os.path.join(R, 'certificates'), d)
    p = d / 'existence' / 'ex_radii.json'; j = json.load(open(p))
    j['checks'][0]['pass'] = False; json.dump(j, open(p, 'w'))
    assert not assemble.main(str(d), str(tmp_path / 'out'))


def _assemble_modified(tmp_path, modify):
    """copy certificates/, apply modify(dir), assemble; returns (verdict_ok, CERTIFICATE.json)."""
    import shutil
    from shrinking_torus import assemble
    d = tmp_path / 'c'; shutil.copytree(os.path.join(R, 'certificates'), d)
    modify(d)
    ok = assemble.main(str(d), str(tmp_path / 'out'))
    return ok, json.load(open(tmp_path / 'out' / 'CERTIFICATE.json'))


def _edit(path, fn):
    j = json.load(open(path)); fn(j); json.dump(j, open(path, 'w'), indent=1)


def _req_status(c, source, name, theorem=None):
    return [r['status'] for r in c['required_checks'] if r['source'] == source and r['name'] == name
            and theorem in (None, r['theorem'])]


def test_assemble_provisional_flag(tmp_path):
    """Z1 marked provisional: NOT CERTIFIED (required flags), even if every check passes."""
    def mod(d):
        _edit(d / 'existence' / 'z1_z1.json', lambda j: j.update(provisional=True))
    ok, c = _assemble_modified(tmp_path, mod)
    assert not ok and c['verdict'].startswith('NOT CERTIFIED')
    st = _req_status(c, 'existence/z1_z1.json', 'provisional = False'); assert st and set(st) == {'FAIL'}


def test_assemble_missing_p_check(tmp_path):
    """the radii certificate without the check p(r_min) < 0 (and verified false): NOT CERTIFIED, no crash."""
    def mod(d):
        def f(j):
            j['checks'] = [x for x in j['checks'] if x['name'] != 'p_at_r_min']; j['verified'] = False
        _edit(d / 'existence' / 'ex_radii.json', f)
    ok, c = _assemble_modified(tmp_path, mod)
    assert not ok and c['verdict'].startswith('NOT CERTIFIED')
    assert _req_status(c, 'existence/ex_radii.json', 'p_at_r_min') == ['missing']
    assert _req_status(c, 'existence/ex_radii.json', 'verified = True') == ['FAIL']


def test_assemble_missing_radii_keys(tmp_path):
    """a radii certificate without r_min (no radius found) must give NOT CERTIFIED, not an exception."""
    def mod(d):
        def f(j):
            for k in ('r_min', 'r_min_exact', 'r_max', 'r_max_exact'):
                j.pop(k, None)
            j['checks'] = [x for x in j['checks'] if not x['name'].startswith('p_at')]; j['verified'] = False
        _edit(d / 'existence' / 'ex_radii.json', f)
    ok, c = _assemble_modified(tmp_path, mod)
    assert not ok and c['verdict'].startswith('NOT CERTIFIED')


def test_assemble_code_hash_mismatch(tmp_path):
    """a step JSON that records another version of the code of its own step: NOT CERTIFIED."""
    def mod(d):
        _edit(d / 'existence' / 'ex_radii.json', lambda j: j['code_sha256'].update({'ex_radii.py': '0' * 64}))
    ok, c = _assemble_modified(tmp_path, mod)
    assert not ok
    assert ['existence/ex_radii.json', 'ex_radii.py'] in [list(x) for x in c['code_hash_consistency']['serious']]


def test_assemble_failing_check(tmp_path):
    """one failing check of the index chain: NOT CERTIFIED and the theorem is not all_pass."""
    def mod(d):
        def f(j):
            j['checks'][0]['pass'] = False
        _edit(d / 'index' / 'sector_E_o.json', f)
    ok, c = _assemble_modified(tmp_path, mod)
    assert not ok
    t = [t for t in c['theorems'] if t['label'] == 'thm:index'][0]
    assert not t['all_pass']
    first = json.load(open(os.path.join(R, 'certificates', 'index', 'sector_E_o.json')))['checks'][0]['name']
    assert _req_status(c, 'index/sector_E_o.json', first) == ['FAIL']


def _sha256(path):
    import hashlib
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def _verify_assemble(d, out):
    """run `python -m shrinking_torus.verify --mode assemble` on d; returns (exit status, stdout)."""
    r = subprocess.run([sys.executable, '-m', 'shrinking_torus.verify', '--mode', 'assemble', '--certs', str(d), '--out', str(out)],
                       capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=os.path.join(R, 'src'), PYTHONDONTWRITEBYTECODE='1'))
    return r.returncode, r.stdout


def test_verify_exit_status_shipped(tmp_path):
    """the shipped certificates: exit status 0 and ALL ... CHECKS PASS."""
    rc, out = _verify_assemble(os.path.join(R, 'certificates'), tmp_path)
    assert rc == 0 and 'CHECKS PASS' in out, out


def test_assemble_contradictory_p_value(tmp_path):
    """p_at_r_min set to +1 with every pass flag left true: NOT CERTIFIED and a nonzero exit status, also when the
    manifest is updated to the new sha256 (the value check alone detects it)."""
    import shutil
    for update_manifest in (False, True):
        d = tmp_path / ('c%d' % update_manifest); shutil.copytree(os.path.join(R, 'certificates'), d)
        p = d / 'existence' / 'ex_radii.json'
        _edit(p, lambda j: j.update(p_at_r_min='1'))
        if update_manifest:
            _edit(d / 'existence' / 'MANIFEST.json', lambda m: m['certificates']['ex_radii.json'].update(sha256=_sha256(p)))
        rc, out = _verify_assemble(d, tmp_path / ('out%d' % update_manifest))
        assert rc != 0 and out.startswith('NOT CERTIFIED'), out
        c = json.load(open(tmp_path / ('out%d' % update_manifest) / 'CERTIFICATE.json'))
        assert _req_status(c, 'derived', 'values_p_r_min', 'prop:existence') == ['FAIL']
        assert (_req_status(c, 'existence/MANIFEST.json', 'manifest_existence') == ['pass']) == update_manifest


def test_assemble_contradictory_bounds_recomputed(tmp_path):
    """a stored check value p(r_max) > 0, or a Y0 so large that p(r_min) > 0, with the manifests updated: NOT CERTIFIED."""
    def mod_check(d):
        p = d / 'rot' / 'step5_radii_certificate.json'
        _edit(p, lambda j: [c for c in j['checks'] if c['name'] == 'p_r_max'][0].update(value='3E-8'))
        _edit(d / 'rot' / 'MANIFEST.json', lambda m: m['outputs']['step5_radii_certificate.json'].update(sha256=_sha256(p)))
    ok, c = _assemble_modified(tmp_path / 'a', mod_check)
    assert not ok and _req_status(c, 'derived', 'values_p_r_max', 'prop:rot-existence') == ['FAIL']

    def mod_y0(d):
        p = d / 'existence' / 'ex_alpha.json'
        _edit(p, lambda j: j.update(Y0='1E-8'))
        _edit(d / 'existence' / 'MANIFEST.json', lambda m: m['certificates']['ex_alpha.json'].update(sha256=_sha256(p)))
    ok, c = _assemble_modified(tmp_path / 'b', mod_y0)
    assert not ok and _req_status(c, 'derived', 'recomputed_p_r_min', 'prop:existence') == ['FAIL']
    assert _req_status(c, 'existence/MANIFEST.json', 'manifest_existence') == ['pass']


def test_verify_exit_status_failing_check(tmp_path):
    """a required check set to false: NOT CERTIFIED and a nonzero exit status of the verify command."""
    import shutil
    d = tmp_path / 'c'; shutil.copytree(os.path.join(R, 'certificates'), d)
    _edit(d / 'index' / 's3_eps.json', lambda j: [c for c in j['checks'] if c['name'] == 'varpi_lt_1'][0].update({'pass': False}))
    rc, out = _verify_assemble(d, tmp_path / 'out')
    assert rc != 0 and out.startswith('NOT CERTIFIED'), out


def test_assemble_manifest_digest(tmp_path):
    """a step file edited without updating its manifest, or missing from its manifest: NOT CERTIFIED; files that the
    manifest does not list (README, a subdirectory of tests) are ignored."""
    ok, c = _assemble_modified(tmp_path / 'a', lambda d: _edit(d / 'rot' / 'step4_z1.json', lambda j: j.update(seconds=1.0)))
    assert not ok and _req_status(c, 'rot/MANIFEST.json', 'manifest_rot') == ['FAIL']

    def drop(d):
        _edit(d / 'index' / 'MANIFEST.json', lambda m: m['certificates'].pop('s3_eps.json'))
    ok, c = _assemble_modified(tmp_path / 'b', drop)
    assert not ok and _req_status(c, 'index/MANIFEST.json', 'manifest_index') == ['FAIL']

    def extra(d):
        os.makedirs(d / 'existence' / 'extra_tests', exist_ok=True)
        json.dump(dict(checks=[]), open(d / 'existence' / 'extra_tests' / 'x.json', 'w'))
        open(d / 'post' / 'README.md', 'w').write('notes\n')
    ok, c = _assemble_modified(tmp_path / 'c', extra)
    assert ok, c['verdict']


@pytest.mark.skipif(not HAVE_FLINT, reason='needs python-flint, numpy, scipy, numba')
def test_optimize_refused():
    """every library refuses to run under python -O (the assertions are part of the verification)."""
    pkg = os.path.join(R, 'src', 'shrinking_torus')
    for sub, mod in (('existence', 'exlin'), ('existence', 'flintmat'), ('existence', 'z1_lib'), ('post', 'postlib'),
                     ('rot', 'rotlib'), ('index', 'common_idx')):
        r = subprocess.run([sys.executable, '-O', '-c', 'import ' + mod], cwd=os.path.join(pkg, sub), capture_output=True,
                           text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
        assert r.returncode != 0 and 'do not run with python -O' in r.stderr, (sub, mod, r.stderr[-300:])


@pytest.mark.skipif(not HAVE_FLINT, reason='needs python-flint')
def test_flint_versions_pinned():
    """the libraries require FLINT 3.6.0 and python-flint 0.9.0 exactly and report them."""
    code = ("import flintmat as fm, exlin; assert fm.FLINT_VERSIONS == exlin.FLINT_VERSIONS == "
            "dict(flint='3.6.0', python_flint='0.9.0'); print('ok')")
    r = subprocess.run([sys.executable, '-c', code], cwd=os.path.join(R, 'src', 'shrinking_torus', 'existence'),
                       capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
    assert r.returncode == 0 and 'ok' in r.stdout, r.stderr


def test_paper_number_directions():
    import check_paper_numbers as cpn
    q_up = dict(kind='upper', value='1.23456E-3')
    n = lambda s: [cpn.tex_number(s)]
    assert cpn.compare(n('1.25\\cdot10^{-3}'), q_up, 'ub')[0] == 'TIGHTEN'
    assert cpn.compare(n('1.235\\cdot10^{-3}'), q_up, 'ub')[0] == 'OK'
    assert cpn.compare(n('1.234\\cdot10^{-3}'), q_up, 'ub')[0] == 'FAIL'
    q_lo = dict(kind='lower', value='0.108593790')
    assert cpn.compare(n('0.108593'), q_lo, 'lb')[0] == 'OK'
    assert cpn.compare(n('0.108594'), q_lo, 'lb')[0] == 'FAIL'
    q_enc = dict(kind='enclosure', value=['1.85121667167716', '1.85121667168723'])
    assert cpn.compare(n('1.85121667167') + n('1.85121667169'), q_enc, 'enc')[0] == 'OK'
    assert cpn.compare(n('1.85121667168') + n('1.85121667169'), q_enc, 'enc')[0] == 'FAIL'
    assert cpn.tex_number('45\\,812')[0] == 45812


@pytest.mark.skipif(not HAVE_FLINT, reason='needs python-flint, numpy, scipy, numba')
def test_rot_chain(tmp_path):
    """the full certification of the torus of revolution (about 20 s): every check passes and agrees with certificates/."""
    out = tmp_path / 'run'
    subprocess.run([sys.executable, '-m', 'shrinking_torus.verify', '--mode', 'quick', '--parts', 'rot', '--out', str(out),
                    '--threads', '2'], check=True, cwd=R, env=dict(os.environ, PYTHONPATH=os.path.join(R, 'src')))
    c = json.load(open(out / 'CERTIFICATE.json'))
    assert c['all_checks_pass']
    cmp = open(out / 'COMPARISON.txt').read()
    assert 'differ' not in cmp.split('Note:')[0]


EX = os.path.join(R, 'src', 'shrinking_torus', 'existence')


@pytest.fixture(scope='module')
def small_rot(tmp_path_factory):
    """the existence chain (the published scripts) for the torus of revolution, written in the D3 x Z2 basis and truncated to
    theta <= 60, with Theta_0 = 40 (2646 unknowns, about 20 s)."""
    import small_existence
    out = tmp_path_factory.mktemp('small_rot')
    return str(out), small_existence.main(str(out), 60, 40, 'rot')


@pytest.mark.skipif(not HAVE_FLINT, reason='needs python-flint, numpy, scipy, numba')
def test_small_existence_rot(small_rot):
    """end to end: every exact check passes, and the radii polynomial is negative at the published radii."""
    out, s = small_rot
    assert not s['failed_checks'] and s['radii_verified'] is True
    r = json.load(open(os.path.join(out, 'ex_radii.json')))
    assert r['verified'] and all(c['pass'] for c in r['checks']) and not r['Z1_provisional']


@pytest.mark.skipif(not HAVE_FLINT, reason='needs python-flint, numpy, scipy, numba')
def test_kernel_exact(small_rot):
    """integer kernel and grid of the small run against exact arithmetic: test_kernel_int.py (grid and multipliers for every
    coefficient, kernel against exact convolutions on columns of K and of the shell, integer helpers) and
    test_kernel_cols.py (colsums_int against a Python-integer recomputation over all rows)."""
    out, _ = small_rot
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', NUMBA_CACHE_DIR=os.path.join(out, 'numba_cache'))
    U, P = os.path.join(out, 'ubar_small.json'), os.path.join(out, 'z1prep')
    for argv, res in ((['test_kernel_int.py', U, P, '-', '-', os.path.join(out, 'tk_int.json'), 'full', 'rho0=40'], 'tk_int.json'),
                      (['test_kernel_cols.py', U, P, 'exact:' + os.path.join(out, 'ex_alpha.pkl'), os.path.join(out, 'tk_cols.json'),
                        '40'], 'tk_cols.json')):
        subprocess.run([sys.executable, '-u'] + argv, cwd=EX, check=True, env=env, capture_output=True)
        j = json.load(open(os.path.join(out, res)))
        assert j['all_ok'] and all(c['pass'] for c in j['checks'])


@pytest.mark.skipif(not HAVE_FLINT or not os.environ.get('ST_SLOW'), reason='set ST_SLOW=1')
def test_small_existence_d3(tmp_path):
    """the existence chain on the D3 x Z2 approximate solution truncated to theta <= 30 (Theta_0 = 20): every step runs and
    its exact checks pass.  The radii test is not expected to pass: Z1^far >= (||M_1|| + tau ||M_2||)/Theta is about 3.7."""
    import small_existence
    s = small_existence.main(str(tmp_path / 'small'), 30, 20, 'd3')
    assert not s['failed_checks']


@pytest.mark.skipif(not HAVE_FLINT, reason='needs python-flint and numpy')
def test_flintmat_selftest():
    """the ctypes interface to FLINT's fmpz_mat (existence/flintmat.py) against Python integer arithmetic."""
    code = ("import flintmat as fm; fm._check_representation(); "
            "assert fm.selftest(seed=1) and fm.selftest(seed=2, r=64, k=100, c=33); "
            "assert fm.selftest(seed=3, r=1024, k=1024, c=1024, bits=(61, 61), samples=64); print('ok')")
    r = subprocess.run([sys.executable, '-c', code], cwd=os.path.join(R, 'src', 'shrinking_torus', 'existence'),
                       capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE='1'))
    assert r.returncode == 0 and 'ok' in r.stdout, r.stderr
