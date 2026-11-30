"""Compare the code hashes recorded in the certificates with the code files of this repository (standard library only).

Every step of the computation records, in its output JSON, the sha256 of the code files of its directory at run time
(key `code_sha256`; the manifest of the rotational torus uses the key `code`).  The four chains are the subdirectories
existence/, post/, rot/ and index/ of the package (byte-identical copies of the development directories).  The index
chain also imports rigorous/exact.py and rigorous/common.py (recorded as ../rigorous/...).

A recorded file whose hash differs from the file here is classified as
  * USED: the file is imported (transitively) by the script that wrote the JSON, so the JSON was produced by other code;
  * not used: the file belongs to the same directory but is not imported by that script (it was edited after the step
    ran, e.g. a later refactoring of another step); this does not affect the JSON.
"""
import ast, glob, hashlib, json, os

PKG = os.path.dirname(os.path.abspath(__file__))

# certificate file -> script that wrote it (relative to the code directory of its group)
WRITER = {
    'existence': {'aprime_aprime.json': 'make_aprime.py', 'ex_alpha.json': 'ex_alpha.py', 'ex_s2.json': 'ex_step2.py',
                  'ex_z0.json': 'ex_z0_reduce.py', 'ex_radii.json': 'ex_radii.py', 'z1_z1.json': 'z1_final.py',
                  'z1prep_prep.json': 'prep_as.py', 'MANIFEST.json': 'make_manifest_exact.py'},
    'rot': {'step2_exact.json': 'step2_exact.py', 'step3_linear.json': 'step3_linear.py', 'step4_z1.json': 'step4_z1.py',
            'step5_radii_certificate.json': 'step5_radii.py', 'MANIFEST.json': 'make_manifest.py'},
    'post': {'d3_step6_postprocessing.json': 'post.py', 'd3_post_quantities.json': 'post.py',
             'rot_step6_postprocessing.json': 'post.py', 'rot_post_quantities.json': 'post.py',
             'step7_entropy_comparison.json': 'step7_compare.py'},
    'index': {'s2_exact.json': 's2_exact.py', 's3_eps.json': 's3_eps.py', 's5_float_checks.json': 's5_float_checks.py',
              'MANIFEST.json': 's6_final.py', 'index_certificate.json': 's6_final.py'},
}
NOTES = {}
# aprime_aprime.json describes the published A' = diag(2^-S) Ahat (archived with Ahat and S); it is an input of the
# existence proof that is reused, not recomputed, by `verify --mode full --aprime-dir`, and it records the code of the run
# that constructed A'.  Any A' is admissible; the proof identifies A' by the sha256 of Ahat and S.
INPUT_FILES_NOTE = {('existence', 'aprime_aprime.json'):
                    "aprime_aprime.json was written when the published A' was constructed (an input of this run)"}


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def code_dir(group, recorded):
    if 'post.py' in recorded:
        return 'post'
    if 'rotlib.py' in recorded:
        return 'rot'
    return {'existence': 'existence', 'rot': 'rot', 'post': 'post', 'index': 'index'}[group]


def resolve(base, key):
    for pre, d in (('exact_rot/', 'rot'), ('exact_post/', 'post'), ('rot/', 'rot'), ('post/', 'post'), ('../rigorous/', 'rigorous')):
        if key.startswith(pre):
            return os.path.join(PKG, d, key[len(pre):])
    return os.path.join(PKG, base, key)


def imports_of(path, seen=None):
    """local modules imported (transitively) by a script, as file paths in the same directory (plus ../rigorous)."""
    seen = set() if seen is None else seen
    if path in seen or not os.path.exists(path):
        return seen
    seen.add(path)
    d = os.path.dirname(path)
    try:
        tree = ast.parse(open(path).read())
    except SyntaxError:
        return seen
    names = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names.update(a.name.split('.')[0] for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            names.add(node.module.split('.')[0])
    for nm in names:
        for cand in (os.path.join(d, nm + '.py'), os.path.join(PKG, 'rigorous', nm + '.py')):
            if os.path.exists(cand) and (cand.startswith(d) or os.path.basename(d) == 'index'):
                imports_of(cand, seen)
                break
    return seen


def check_file(group, path):
    d = json.load(open(path))
    rec = d.get('code_sha256', d.get('code'))
    name = os.path.basename(path)
    if not isinstance(rec, dict):
        return dict(file=f'{group}/{name}', recorded=0, matched=0, mismatches=[], note='no code hashes recorded')
    base = code_dir(group, rec)
    writer = WRITER.get(group, {}).get(name) or WRITER['post'].get(name) or WRITER['post'].get('rot_' + name)
    if name.startswith('sector_'):
        writer = 's4_sectors.py'
    used = imports_of(os.path.join(PKG, base, writer)) if writer else set()
    mism, matched = [], 0
    for k, v in sorted(rec.items()):
        p = resolve(base, k)
        if not os.path.exists(p):
            mism.append(dict(key=k, status='missing', used=None))
        elif sha256_file(p) != v:
            mism.append(dict(key=k, status='differs', used=(p in used) if writer else None,
                             note=NOTES.get((group, name, k)) or INPUT_FILES_NOTE.get((group, name))))
        else:
            matched += 1
    return dict(file=f'{group}/{name}', writer=writer, recorded=len(rec), matched=matched, mismatches=mism)


def check_all(cert_root):
    out = []
    for group in ('existence', 'rot', 'post', 'index'):
        for f in sorted(glob.glob(os.path.join(cert_root, group, '*.json'))):
            if os.path.basename(f) in ('ubar_T250.json', 'ubar_T500.json', 'g_K200.json', 'envinfo.json'):
                continue
            out.append(check_file(group, f))
    serious = [(r['file'], m['key']) for r in out for m in r['mismatches']
               if m['status'] == 'missing' or (m['used'] is not False and not m.get('note'))]
    return dict(results=out, serious=serious, ok=not serious)


def code_inventory():
    """sha256 of every code file of the package (the verification code proper)."""
    inv = {}
    for sub in ('existence', 'post', 'rot', 'index', 'rigorous'):
        for f in sorted(glob.glob(os.path.join(PKG, sub, '**', '*'), recursive=True)):
            if os.path.isfile(f) and '__pycache__' not in f:
                inv[os.path.relpath(f, PKG)] = sha256_file(f)
    for f in sorted(glob.glob(os.path.join(PKG, '*.py'))):
        inv[os.path.relpath(f, PKG)] = sha256_file(f)
    return inv
