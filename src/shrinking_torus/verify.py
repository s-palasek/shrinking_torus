"""Driver for the computer-assisted proofs of "A shrinking torus without rotational symmetry".

    python -m shrinking_torus.verify --mode quick    --out RUN [--threads N]
    python -m shrinking_torus.verify --mode full     --out RUN (--aprime-dir DIR | --regenerate-ak) [--executor local|slurm]
    python -m shrinking_torus.verify --mode assemble --certs DIR [--out DIR]

quick     reruns the rotational torus (steps 2-7), step 6 for both tori and the Morse-index chain, taking r_min and the
          other existence data from the shipped existence certificate (certificates/existence).  The outputs are compared
          with the shipped certificates, and CERTIFICATE.json / CERTIFICATE.md are assembled from the new run.
full      additionally reruns the existence proof for the D3 x Z2 torus (needs a cluster, see README.md), then everything
          that quick does, with the new existence certificate.
assemble  reads the step JSONs under DIR/{existence,rot,post,index} and writes CERTIFICATE.json and CERTIFICATE.md.

The exit status is 0 if and only if the assembled certificate is certified (ALL ... CHECKS PASS).

The scripts of the four chains (subdirectories existence/, post/, rot/, index/) are run unchanged as subprocesses with
their own directory as working directory, so that the code hashes they record refer to the files of this package.
"""
import argparse, glob, json, os, shutil, subprocess, sys, time

PKG = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(PKG))            # repository root (src/shrinking_torus -> .)
DATA = os.path.join(ROOT, 'data')
CERTS = os.path.join(ROOT, 'certificates')

UBAR = os.path.join(DATA, 'existence', 'ubar_T250.json')
UBAR_ROT = os.path.join(DATA, 'rot', 'ubar_T500.json')
AK_ROT = os.path.join(DATA, 'rot', 's3_AK.npy')
G_INDEX = os.path.join(DATA, 'index', 'g_K200.json')
PREFLIGHT = os.path.join(DATA, 'index', 'spectrum_sigma.json')
VARTHETA_HEX = '0x1.55d89a498cbc4p+5'                    # eq:vartheta (binary64 42.730763029677775)
SECTORS = ['A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o']
# parameters of the published runs
K_G, NG, K_V, K_MAT, NG_CHECK = 200, 2048, 300, 48, 1024
Z0_TASKS, Z1_JOBS, RHO0 = 12, 9, 200


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


class Local:
    """Runs steps as subprocesses, sequentially or in small parallel groups; logs to RUN/logs/NAME.log."""

    def __init__(self, run, threads):
        self.run, self.threads = run, threads
        os.makedirs(os.path.join(run, 'logs'), exist_ok=True)
        self.env = dict(os.environ, OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads),
                        NUMBA_NUM_THREADS=str(threads), SLURM_CPUS_PER_TASK=str(threads),
                        NUMBA_CACHE_DIR=os.path.join(run, 'numba_cache'), PYTHONDONTWRITEBYTECODE='1')

    def _popen(self, name, sub, argv, env):
        f = open(os.path.join(self.run, 'logs', name + '.log'), 'w')
        cmd = argv if argv[0] in ('bash',) else [sys.executable, '-u'] + argv
        f.write('# cwd %s\n# %s\n' % (os.path.join(PKG, sub), ' '.join(cmd))); f.flush()
        return subprocess.Popen(cmd, cwd=os.path.join(PKG, sub), stdout=f, stderr=subprocess.STDOUT, env=env), f

    def step(self, name, sub, argv, env=None):
        self.group([(name, sub, argv, env)])

    def group(self, items):
        t0 = time.time()
        log('run ' + ', '.join(i[0] for i in items))
        procs = [self._popen(n, s, a, dict(self.env, **(e or {}))) + (n,) for n, s, a, e in items]
        bad = []
        for p, f, n in procs:
            rc = p.wait(); f.close()
            if rc != 0:
                bad.append((n, rc))
        if bad:
            for n, rc in bad:
                log(f'FAILED {n} (exit {rc}); last lines of {self.run}/logs/{n}.log:')
                with open(os.path.join(self.run, 'logs', n + '.log')) as fh:
                    print(''.join(fh.readlines()[-15:]))
            sys.exit(1)
        log('done in %.0f s' % (time.time() - t0))


# ---------------------------------------------------------------------------------------------------------- quick
def run_post_d3(ex, run, exist_cert):
    out = os.path.join(run, 'post'); os.makedirs(out, exist_ok=True)
    ex.step('post_d3', 'post', ['post.py', '--case', 'd3', '--ubar', UBAR, '--radii', os.path.join(exist_cert, 'ex_radii.json'),
                                '--out', os.path.join(out, 'd3_step6_postprocessing.json'),
                                '--quantities', os.path.join(out, 'd3_post_quantities.json'), '--threads', str(ex.threads)])


def run_rot(ex, run):
    """rotational torus: rot/run_chain.sh (steps 2-5, step 6 by post/post.py, step 7 against the new D3 step 6)."""
    out = os.path.join(run, 'rot'); post = os.path.join(run, 'post'); os.makedirs(post, exist_ok=True)
    d3 = os.path.join(post, 'd3_step6_postprocessing.json')
    if not os.path.exists(d3):                # rot alone: compare with the shipped step-6 certificate of the D3 torus
        shutil.copyfile(os.path.join(CERTS, 'post', 'd3_step6_postprocessing.json'), d3)
    ex.step('rot_chain', 'rot', ['bash', 'run_chain.sh', UBAR_ROT, AK_ROT, d3,
                                 out, os.path.join(PKG, 'post', 'post.py')],
            env=dict(PYTHON=sys.executable, PROCS=str(ex.threads)))
    for a, b in (('step6_postprocessing.json', 'rot_step6_postprocessing.json'), ('post_quantities.json', 'rot_post_quantities.json'),
                 ('step7_entropy_comparison.json', 'step7_entropy_comparison.json')):
        shutil.copyfile(os.path.join(out, a), os.path.join(post, b))
    # MANIFEST of the rotational chain (copies of the step files and logs into RUN/rot, sha256 of inputs, outputs and code;
    # the code hashes recorded by every step are compared with rot/ and post/, and the step fails on a mismatch)
    ex.step('rot_manifest', 'rot', ['make_manifest.py', out, out, UBAR_ROT, AK_ROT, d3,
                                    '--code-dir', os.path.join(PKG, 'rot'), '--code-dir', os.path.join(PKG, 'post'),
                                    '--note', 'Steps 6 and 7 of this chain are also stored as post/rot_step6_postprocessing.json, '
                                    'post/rot_post_quantities.json and post/step7_entropy_comparison.json (byte copies).'])


def write_manifest(run, part, note=''):
    """RUN/PART/MANIFEST.json for a part whose steps do not write one (post): sha256 and size of every file of RUN/PART and
    of the logs of its steps (copied to RUN/PART/logs)."""
    import hashlib
    d = os.path.join(run, part); ld = os.path.join(d, 'logs'); os.makedirs(ld, exist_ok=True)
    pre = {'post': ('post_', 'rot_chain')}.get(part, (part + '_',))
    for f in sorted(glob.glob(os.path.join(run, 'logs', '*.log'))):
        if os.path.basename(f).startswith(pre):
            shutil.copyfile(f, os.path.join(ld, os.path.basename(f)))
    def sha(p):
        h = hashlib.sha256()
        with open(p, 'rb') as fh:
            for b in iter(lambda: fh.read(1 << 20), b''):
                h.update(b)
        return h.hexdigest()
    files = {os.path.relpath(p, d): dict(sha256=sha(p), bytes=os.path.getsize(p))
             for p in sorted(glob.glob(os.path.join(d, '**', '*'), recursive=True))
             if os.path.isfile(p) and os.path.basename(p) != 'MANIFEST.json'}
    json.dump(dict(readme=f'Manifest of {part}/ written by shrinking_torus.verify: sha256 and size of every file of this '
                   'directory (step JSONs and the logs of the steps). Each step JSON records its own inputs and code hashes. ' + note,
                   created=time.strftime('%Y-%m-%d %H:%M:%S %Z'), files=files),
              open(os.path.join(d, 'MANIFEST.json'), 'w'), indent=1)


def run_index(ex, run, exist_cert, regenerate_g=False):
    rb = os.path.join(run, 'index_run'); out = os.path.join(run, 'index')
    os.makedirs(os.path.join(rb, 'sectors'), exist_ok=True); os.makedirs(out, exist_ok=True)
    g = os.path.join(rb, f'g_K{K_G}.json')
    ex.step('index_envinfo', 'index', ['envinfo.py', os.path.join(rb, 'envinfo.json')])
    if regenerate_g:
        ex.step('index_s1', 'index', ['s1_g.py', UBAR, str(K_G), str(NG), g])
    else:
        shutil.copyfile(G_INDEX, g)          # any g is admissible; the shipped g makes the run reproduce the certificate
    s2 = os.path.join(rb, 's2')
    ex.step('index_s2', 'index', ['s2_exact.py', UBAR, g, str(K_V), str(K_MAT), s2])
    ex.step('index_s3', 'index', ['s3_eps.py', UBAR, s2, exist_cert, 'exact', os.path.join(rb, 's3_eps.json')])
    # the published run used 4 BLAS threads per sector; Y (LAPACK) and hence the last digits of the reported Arb margins
    # can depend on the thread count, the counts and the pass/fail of the dominance tests do not
    one = dict(OMP_NUM_THREADS='4', OPENBLAS_NUM_THREADS='4')
    ex.group([(f'index_s4_{s}', 'index', ['s4_sectors.py', s2, os.path.join(rb, 's3_eps.pkl'), str(K_MAT), PREFLIGHT,
                                         os.path.join(rb, 'sectors'), s], one) for s in SECTORS]
             + [('index_s5', 'index', ['s5_float_checks.py', UBAR, s2, str(NG_CHECK), os.path.join(rb, 's5_float_checks.json')], one)])
    ex.step('index_s6', 'index', ['s6_final.py', rb, out])


def quick(args, exist_cert):
    run = os.path.abspath(args.out); os.makedirs(run, exist_ok=True)
    ex = Local(run, args.threads)
    if os.path.abspath(exist_cert) != os.path.join(run, 'existence'):
        if os.path.exists(os.path.join(run, 'existence')):
            shutil.rmtree(os.path.join(run, 'existence'))
        shutil.copytree(exist_cert, os.path.join(run, 'existence'))
    exist_cert = os.path.join(run, 'existence')
    sources = {'existence': os.path.abspath(args.existence_cert)}
    for part in ('post', 'rot', 'index'):            # parts not rerun: shipped certificates, recorded in SOURCES.json
        if part not in args.parts:
            dst = os.path.join(run, part)
            if not os.path.exists(dst):
                shutil.copytree(os.path.join(CERTS, part), dst)
            sources[part] = 'copied from ' + os.path.join(CERTS, part)
        else:
            sources[part] = 'recomputed in this run'
    if 'rot' in args.parts and 'post' not in args.parts:
        sources['post'] = 'D3 step 6 copied from certificates/post; rotational step 6 and step 7 recomputed'
    json.dump(sources, open(os.path.join(run, 'SOURCES.json'), 'w'), indent=1)
    if 'post' in args.parts:
        run_post_d3(ex, run, exist_cert)
    if 'rot' in args.parts:
        run_rot(ex, run)
    if 'index' in args.parts:
        run_index(ex, run, exist_cert, args.regenerate_g)
    if 'post' in args.parts or 'rot' in args.parts:        # run_rot writes the rot_* copies into post/
        write_manifest(run, 'post', 'post/step7_entropy_comparison.json and post/rot_*.json are byte copies of files of rot/.')
    compare_with_shipped(run)
    from . import assemble
    return assemble.main(run, run)


def compare_with_shipped(run):
    """compare the 'checks' of every new step JSON with the shipped certificate of the same name."""
    lines, nd = [], 0
    for group in ('existence', 'rot', 'post', 'index'):
        for f in sorted(glob.glob(os.path.join(run, group, '*.json'))):
            ref = os.path.join(CERTS, group, os.path.basename(f))
            if not os.path.exists(ref) or os.path.basename(f) == 'MANIFEST.json':
                continue
            a, b = json.load(open(f)), json.load(open(ref))
            if not isinstance(a, dict) or not a.get('checks'):
                continue
            ca = {c['name']: (c['value'], c['pass']) for c in a['checks']}
            cb = {c['name']: (c['value'], c['pass']) for c in b.get('checks', [])}
            diff = [k for k in sorted(set(ca) | set(cb)) if ca.get(k) != cb.get(k)]
            nd += len(diff)
            lines.append(f"{group}/{os.path.basename(f)}: {len(ca)} checks, " +
                         ('identical to the shipped certificate' if not diff else 'differ: ' + ', '.join(diff)))
    lines.append('Note: the index margins (dominance_upper/lower values) depend on the congruence matrices Y computed by LAPACK, '
                 'which may differ in the last bits between BLAS builds and thread counts; any Y is admissible, and only the '
                 'pass/fail of the dominance tests and the counts enter the proof.')
    open(os.path.join(run, 'COMPARISON.txt'), 'w').write('\n'.join(lines) + '\n')
    log('comparison with certificates/: %d differing check values (details in COMPARISON.txt)' % nd)


# ---------------------------------------------------------------------------------------------------------- full
def existence_steps(r, aprime_dir, regenerate_ak, z0_cores=6, z1_cores=8):
    """the existence chain as a list of (name, argv, resources, dependencies, array).  r = existence run directory."""
    U = os.path.join(r, 'ubar_T250.json'); P = os.path.join(r, 'z1prep'); vh = VARTHETA_HEX
    st = []
    st.append(('prep', ['prep_as.py', U, P, '--rho0', str(RHO0)], dict(c=2, mem='96G', t='02:00:00'), [], None))
    st.append(('step2', ['ex_step2.py', U, os.path.join(r, 'ex')], dict(c=2, mem='32G', t='02:00:00'), [], None))
    if regenerate_ak:
        st.append(('ak', ['make_ak_float.py', '--grid', P + '_As.npz', '--s2', os.path.join(r, 'ex_s2.pkl'), '--ubar', U,
                          '--out', os.path.join(r, 'AK.npy')], dict(c=16, mem='96G', t='12:00:00'), ['prep', 'step2'], None))
        st.append(('aprime', ['make_aprime.py', os.path.join(r, 'AK.npy'), os.path.join(r, 'aprime')],
                   dict(c=4, mem='48G', t='02:00:00'), ['ak'], None))
        adep = ['aprime']
    else:
        adep = []
    ah, S = os.path.join(r, 'aprime_Ahat.npy'), os.path.join(r, 'aprime_S.npy')
    st.append(('alpha', ['ex_alpha.py', '--ahat', ah, '--S', S, '--s2', os.path.join(r, 'ex_s2.pkl'), '--ubar', U,
                         '--vartheta-hex', vh, '--out', os.path.join(r, 'ex')], dict(c=4, mem='48G', t='02:00:00'),
               ['step2'] + adep, None))
    st.append(('z0tile', ['ex_z0_tile.py', '--ahat', ah, '--S', S, '--grid', P + '_As.npz', '--s2', os.path.join(r, 'ex_s2.pkl'),
                          '--ubar', U, '--vartheta-hex', vh, '--task', '{TASK}',
                          '--out', os.path.join(r, 'z0tiles', 'z0tile_{TASK02}')],
               dict(c=z0_cores, mem='32G', t='04:00:00'), ['prep', 'step2'] + adep, Z0_TASKS))
    st.append(('z1cols', ['z1_cols.py', U, P, 'exact:' + os.path.join(r, 'ex_alpha.pkl'), str(RHO0), str(Z1_JOBS), '{TASK}',
                          os.path.join(r, 'z1cols', 'cols')], dict(c=z1_cores, mem='16G', t='04:00:00'), ['prep', 'alpha'], Z1_JOBS))
    st.append(('z1final', ['z1_final.py', U, P, 'exact:' + os.path.join(r, 'ex_alpha.pkl'), os.path.join(r, 'z1cols', 'cols'),
                           str(Z1_JOBS), os.path.join(r, 'z1')], dict(c=1, mem='16G', t='01:00:00'), ['z1cols'], None))
    st.append(('z0reduce', ['ex_z0_reduce.py', '--tiles', os.path.join(r, 'z0tiles', 'z0tile_*.pkl'), '--s2',
                            os.path.join(r, 'ex_s2.pkl'), '--ubar', U, '--vartheta-hex', vh, '--alpha', os.path.join(r, 'ex_alpha.pkl'),
                            '--aprime-json', os.path.join(r, 'aprime_aprime.json'), '--grid', P + '_As.npz',
                            '--out', os.path.join(r, 'ex')],
               dict(c=4, mem='64G', t='02:00:00'), ['z0tile', 'alpha'], None))
    st.append(('radii', ['ex_radii.py', '--alpha', os.path.join(r, 'ex_alpha.pkl'), '--z0', os.path.join(r, 'ex_z0.pkl'),
                         '--z1', os.path.join(r, 'z1_z1.pkl'), '--s2', os.path.join(r, 'ex_s2.pkl'), '--ubar', U,
                         '--vartheta-hex', vh, '--prep-json', P + '_prep.json', '--out', os.path.join(r, 'ex')],
               dict(c=1, mem='16G', t='01:00:00'), ['z0reduce', 'z1final'], None))
    return st


def prepare_existence_run(r, aprime_dir, regenerate_ak):
    os.makedirs(os.path.join(r, 'z0tiles'), exist_ok=True); os.makedirs(os.path.join(r, 'z1cols'), exist_ok=True)
    shutil.copyfile(UBAR, os.path.join(r, 'ubar_T250.json'))
    if not regenerate_ak:
        for f in ('aprime_Ahat.npy', 'aprime_S.npy', 'aprime_aprime.json'):
            src, dst = os.path.join(aprime_dir, f), os.path.join(r, f)
            if not os.path.exists(src):
                sys.exit(f'missing {src} (download the A\' files from the archive, see README.md)')
            if not os.path.exists(dst):
                os.symlink(os.path.abspath(src), dst)


def full(args):
    run = os.path.abspath(args.out); r = os.path.join(run, 'existence_run'); os.makedirs(r, exist_ok=True)
    if not args.regenerate_ak and not args.aprime_dir:
        sys.exit('full mode needs --aprime-dir (published Ahat, S) or --regenerate-ak')
    prepare_existence_run(r, args.aprime_dir, args.regenerate_ak)
    steps = existence_steps(r, args.aprime_dir, args.regenerate_ak, args.z0_cores, args.z1_cores)
    cert = os.path.join(run, 'existence')
    if args.executor == 'slurm':
        script = write_slurm_chain(run, r, cert, steps, args)
        log(f'wrote {script}')
        if not args.dry_run:
            subprocess.run(['bash', script], check=True)
            log(f'submitted; the last job runs the quick mode with the new existence certificate and writes {run}/CERTIFICATE.md')
        return
    ex = Local(run, args.threads)
    for name, argv, res, deps, array in steps:
        if array is None:
            ex.step('ex_' + name, 'existence', argv)
        else:
            for k in range(array):
                a = [x.replace('{TASK}', str(k)).replace('{TASK02}', '%02d' % k) for x in argv]
                ex.step('ex_%s_%02d' % (name, k), 'existence', a)
    ex.step('ex_manifest', 'existence', ['make_manifest_exact.py', r, cert])
    args.parts = ['post', 'rot', 'index']; args.existence_cert = cert
    return quick(args, cert)


def write_slurm_chain(run, r, cert, steps, args):
    """bash script that submits the existence chain with afterok dependencies through slurm/step.slurm."""
    wrapper = os.path.join(ROOT, 'slurm', 'step.slurm')
    logs = os.path.join(run, 'logs'); os.makedirs(logs, exist_ok=True)
    L = ['#!/bin/bash', '# generated by shrinking_torus.verify --mode full --executor slurm', 'set -euo pipefail',
         f'export CODE={os.path.join(PKG, "existence")} PY={sys.executable} NUMBA_CACHE_DIR={os.path.join(run, "numba_cache")}',
         f'EXTRA="{args.sbatch_extra}"']
    for name, argv, res, deps, array in steps:
        dep = ':'.join('$J_' + d for d in deps)
        dflag = f'--dependency=afterok:{dep}' if deps else ''
        arr = f'--array=0-{array - 1}' if array else ''
        out = os.path.join(logs, f'ex_{name}_%A_%a.out' if array else f'ex_{name}_%j.out')
        argstr = ' '.join(argv)
        L.append(f"J_{name}=$(SCRIPT={argv[0]} ARGS='{' '.join(argv[1:])}' sbatch --parsable --job-name=st_{name} {arr} "
                 f"--cpus-per-task={res['c']} --mem={res['mem']} --time={res['t']} {dflag} --output={out} $EXTRA "
                 f"--export=ALL {wrapper})")
        L.append(f'echo "{name} $J_{name}"')
        del argstr
    L.append(f"J_manifest=$(SCRIPT=make_manifest_exact.py ARGS='{r} {cert}' sbatch --parsable --job-name=st_manifest "
             f"--cpus-per-task=1 --mem=8G --time=01:00:00 --dependency=afterok:$J_radii --output={logs}/ex_manifest_%j.out "
             f"$EXTRA --export=ALL {wrapper})")
    L.append('echo "manifest $J_manifest"')
    q = (f"cd {ROOT} && PYTHONPATH={os.path.join(ROOT, 'src')} {sys.executable} -u -m shrinking_torus.verify --mode quick "
         f"--out {run} --existence-cert {cert} --threads {args.quick_cores}")
    L.append(f'J_quick=$(sbatch --parsable --job-name=st_quick --cpus-per-task={args.quick_cores} --mem=48G --time=02:00:00 '
             f'--dependency=afterok:$J_manifest --output={logs}/quick_%j.out $EXTRA --wrap "{q}")')
    L.append('echo "quick (post, rot, index, assemble) $J_quick"')
    p = os.path.join(run, 'submit_existence.sh')
    open(p, 'w').write('\n'.join(L) + '\n')
    return p


# ---------------------------------------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--mode', required=True, choices=['quick', 'full', 'assemble'])
    ap.add_argument('--out', help='run directory (quick, full) or output directory (assemble)')
    ap.add_argument('--threads', type=int, default=os.cpu_count() and min(8, os.cpu_count()))
    ap.add_argument('--existence-cert', default=os.path.join(CERTS, 'existence'),
                    help='existence certificate used by quick mode (default: the shipped one)')
    ap.add_argument('--parts', default='post,rot,index', help='quick mode: comma-separated subset of post,rot,index')
    ap.add_argument('--regenerate-g', action='store_true', help='recompute g by FFT (s1) instead of using data/index/g_K200.json')
    ap.add_argument('--aprime-dir', help="full mode: directory with aprime_Ahat.npy, aprime_S.npy, aprime_aprime.json")
    ap.add_argument('--regenerate-ak', action='store_true', help='full mode: compute A_K by LAPACK and round it (make_ak_float.py)')
    ap.add_argument('--executor', default='local', choices=['local', 'slurm'])
    ap.add_argument('--sbatch-extra', default='', help='extra sbatch options, e.g. "--account=... --exclude=..."')
    ap.add_argument('--dry-run', action='store_true', help='slurm executor: write the submission script only')
    ap.add_argument('--z0-cores', type=int, default=6, help='full mode: cores per Z0 tile task (12 tasks)')
    ap.add_argument('--z1-cores', type=int, default=8, help='full mode: cores per Z1 column task (9 tasks)')
    ap.add_argument('--quick-cores', type=int, default=16, help='full mode, slurm executor: cores of the final quick-mode job')
    ap.add_argument('--certs', default=CERTS, help='assemble: directory with existence/, rot/, post/, index/')
    args = ap.parse_args(argv)
    if not os.path.isdir(DATA):
        sys.exit(f'data directory {DATA} not found: run from a clone of the repository (pip install -e . or uv sync)')
    args.parts = [p for p in args.parts.split(',') if p]
    if args.mode == 'assemble':
        from . import assemble
        ok = assemble.main(args.certs, args.out or args.certs)
    elif args.mode == 'quick':
        if not args.out:
            ap.error('--out is required')
        ok = quick(args, args.existence_cert)
    else:
        if not args.out:
            ap.error('--out is required')
        ok = full(args)
        if ok is None:                       # slurm executor: the chain was only submitted
            ok = True
    if not ok:
        sys.exit(1)                          # NOT CERTIFIED


if __name__ == '__main__':
    main()
