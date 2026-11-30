"""Copy the results of a run directory into a certificate directory and write MANIFEST.json (sha256 of inputs, outputs, code).
Compares every code hash recorded inside every step JSON with the file of the same name in the code directories
CODE_DIRS (normally the directory of the package rot and that of the package post, which step 6 records), and reports
MISMATCH for every recorded hash that differs from the file, or whose file is missing.  Exits with status 1 in that case.
usage: python make_manifest.py RUN_DIR CERT_DIR UBAR AK D3_STEP6 --code-dir ROT_DIR --code-dir POST_DIR [--note TEXT]
Paths are recorded as given on the command line."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, shutil, argparse, hashlib, glob, datetime

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for c in iter(lambda: f.read(1 << 24), b''): h.update(c)
    return h.hexdigest()

STEPS = ['step2_exact.json', 'step3_linear.json', 'step4_z1.json', 'step5_radii_certificate.json',
         'step6_postprocessing.json', 'post_quantities.json', 'step7_entropy_comparison.json']
BIN = ['s2_exact.pkl', 's3_linear.pkl', 's4_z1.pkl', 's5.pkl']
CODE_PATTERNS = ('*.py', '*.sh', '*.slurm')

def code_files(cd):
    """basename -> sha256 of the code files (*.py, *.sh, *.slurm) of the directory cd."""
    fs = sorted(f for pat in CODE_PATTERNS for f in glob.glob(os.path.join(cd, pat)))
    return {os.path.basename(f): sha(f) for f in fs}

def compare(recorded, dirs):
    """compare the recorded {basename: sha256} of one step JSON with the code directories.  The recorded files must all
    lie in one code directory (the one the step hashed at run time); every recorded hash is compared with that file."""
    cands = [cd for cd, files in dirs.items() if set(recorded) <= set(files)]
    if len(cands) != 1:
        missing = sorted(f for f in recorded if not any(f in files for files in dirs.values()))
        return dict(status='MISMATCH', code_dir=None,
                    detail='recorded files are not all contained in exactly one code directory '
                           '(%d candidate directories; files found in none: %s)' % (len(cands), ', '.join(missing) or '-'))
    cd = cands[0]; files = dirs[cd]
    bad = sorted(f for f, h in recorded.items() if files[f] != h)
    not_recorded = sorted(set(files) - set(recorded))
    if bad:
        return dict(status='MISMATCH', code_dir=cd, mismatched=bad, not_recorded=not_recorded,
                    detail='%d of %d recorded code hashes differ from the files in %s' % (len(bad), len(recorded), cd))
    return dict(status='MATCH', code_dir=cd, not_recorded=not_recorded,
                detail='all %d recorded code hashes equal the files in %s' % (len(recorded), cd))

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run'); ap.add_argument('cert'); ap.add_argument('ubar'); ap.add_argument('ak'); ap.add_argument('d3')
    ap.add_argument('--code-dir', action='append', default=[]); ap.add_argument('--note', default='')
    a = ap.parse_args()
    if not a.code_dir:
        ap.error('give the code directories with --code-dir (the rot and the post directories)')
    os.makedirs(a.cert, exist_ok=True)
    outs = {}
    for nm in STEPS + BIN + sorted(os.path.basename(p) for p in glob.glob(os.path.join(a.run, 'log_*.txt'))):
        src = os.path.join(a.run, nm)
        if os.path.exists(src):
            dst = os.path.join(a.cert, nm)
            if not (os.path.exists(dst) and os.path.samefile(src, dst)):      # RUN_DIR may equal CERT_DIR
                shutil.copy2(src, dst)
            outs[nm] = dict(sha256=sha(src), bytes=os.path.getsize(src))
    # code hashes recorded by the steps (steps 2-5 and 7 record the rot directory, step 6 the post directory)
    rec = {}
    for nm in STEPS:
        p = os.path.join(a.run, nm)
        if os.path.exists(p):
            d = json.load(open(p))
            if 'code_sha256' in d: rec[nm] = d['code_sha256']
    dirs, code = {}, {}
    for cd in a.code_dir:
        label = os.path.basename(os.path.normpath(cd))
        if not (label not in dirs):
            raise RuntimeError('two code directories with the same name ' + label)
        dirs[label] = code_files(cd)
        for f, h in dirs[label].items():
            code[label + '/' + f] = h
    consistency = {nm: compare(cs, dirs) for nm, cs in rec.items()}
    missing_steps = [nm for nm in STEPS if nm not in rec]
    all_ok = all(c['status'] == 'MATCH' for c in consistency.values()) and not missing_steps
    man = dict(readme='Certificate of the rotationally symmetric torus (paper sec:rot), float-free recertification (package rot, '
               'and package post for step 6). inputs: path (as given), sha256 and size of the input files; outputs: sha256 of the '
               'files copied here from the run directory; code: sha256 of the code files (*.py, *.sh, *.slurm) of the code '
               'directories, keyed by directory name; code_consistency: for every step JSON, the comparison of the code hashes it '
               'recorded at run time with these files (MATCH or MISMATCH; not_recorded lists code files the step did not hash); '
               'all_code_hashes_match: true iff every step JSON is present and MATCH. ' + a.note,
               created=datetime.datetime.now().isoformat(timespec='seconds'), run_dir=a.run,
               inputs={os.path.basename(p): dict(path=p, sha256=sha(p), bytes=os.path.getsize(p)) for p in (a.ubar, a.ak, a.d3)},
               outputs=outs, code=code, code_consistency=consistency, steps_without_code_record=missing_steps,
               all_code_hashes_match=all_ok)
    json.dump(man, open(os.path.join(a.cert, 'MANIFEST.json'), 'w'), indent=1)
    print(json.dumps(dict(consistency={k: v['status'] + ': ' + v['detail'] for k, v in consistency.items()},
                          steps_without_code_record=missing_steps, all_code_hashes_match=all_ok, n_outputs=len(outs)), indent=1))
    sys.exit(0 if all_ok else 1)

if __name__ == '__main__':
    main()
