"""Small-truncation run of the existence chain (D3 x Z2 torus) for testing: the same scripts as the published run,
applied to Ubar truncated to theta <= THETA (default 30, about 600 unknowns instead of 45813).

    python tests/small_existence.py OUTDIR [THETA]

The truncated Ubar is a worse approximate zero, so the radii polynomial need not have a negative value; the test checks
that every step runs, that the exact checks of each step pass (Z0 < 1, residual support, grid overflow, ...), and it
reports the radii-polynomial result (at THETA = 30: Z0 ~ 1e-12, Z1 ~ 25, so the radii test itself fails as expected).  Theta_0 = 200 is fixed in prep_as.py, so the Z1 shell columns reach
theta <= THETA + 200 and dominate the run time (a few minutes on 4 cores).
"""
import json, os, subprocess, sys
from fractions import Fraction as Fr

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EX = os.path.join(R, 'src', 'shrinking_torus', 'existence')
VH_D3 = '0x1.55d89a498cbc4p+5'        # vartheta of the published D3 run
VH_ROT = '0x1.a7408c011a023p+3'       # vartheta of the rotational torus
# checks that depend on the quality of the truncated Ubar (at THETA = 30, Z1 is about 25 and Y0 about 4)
RADII_CHECKS = {'Z0_plus_Z1', 'p_at_r_min', 'p_at_r_max', 'Z1_vs_table'}


def truncate(src, dst, theta):
    U = json.load(open(src))
    sig = Fr(float.fromhex(U['sigma_bar_hex']))
    keep = lambda p, n: p * p + sig * n * n <= theta * theta
    zc = {(e[0], e[1]): e[2] for e in U['z'] if keep(e[0], e[1])}
    wc = {(e[0], e[1]): e[2] for e in U['w'] if keep(e[0], e[1])}
    # every mode of K is listed (modes absent from the source, e.g. p > 1 for the torus of revolution, with coefficient 0)
    nmax = int(theta / float(sig) ** 0.5) + 2
    U['z'] = [[p, n, zc.get((p, n), '0x0.0p+0')] for p in range(1, theta + 1) if p % 3 for n in range(0, nmax) if keep(p, n)]
    U['w'] = [[p, n, wc.get((p, n), '0x0.0p+0')] for p in range(0, theta + 1, 3) for n in range(1, nmax) if keep(p, n)]
    assert len(zc) + len(wc) == sum(1 for e in U['z'] + U['w'] if e[2] != '0x0.0p+0' or (e[0], e[1]) in zc or (e[0], e[1]) in wc)
    U['nz'], U['nw'], U['Theta'] = len(U['z']), len(U['w']), theta
    U['readme'] = 'TEST ONLY: ' + U['readme'] + f' Truncated to theta <= {theta} by tests/small_existence.py.'
    json.dump(U, open(dst, 'w'))
    return U


def run(out, argv, env):
    log = open(os.path.join(out, 'log.txt'), 'a')
    log.write('\n$ ' + ' '.join(argv) + '\n'); log.flush()
    rc = subprocess.call([sys.executable, '-u'] + argv, cwd=EX, stdout=log, stderr=subprocess.STDOUT, env=env)
    if rc:
        sys.exit(f'step failed: {argv[0]} (see {out}/log.txt)')


def main(out, theta=30, rho0=20, source='d3'):
    VH = VH_D3 if source == 'd3' else VH_ROT
    src = os.path.join(R, 'data', 'existence', 'ubar_T250.json') if source == 'd3' else os.path.join(R, 'data', 'rot', 'ubar_T500.json')
    out = os.path.abspath(out); os.makedirs(os.path.join(out, 'z0tiles'), exist_ok=True)
    os.makedirs(os.path.join(out, 'z1cols'), exist_ok=True)
    env = dict(os.environ, NUMBA_CACHE_DIR=os.path.join(out, 'numba_cache'), PYTHONDONTWRITEBYTECODE='1',
               OMP_NUM_THREADS='2', OPENBLAS_NUM_THREADS='2', NUMBA_NUM_THREADS='2')
    U = os.path.join(out, 'ubar_small.json'); P = os.path.join(out, 'z1prep'); E = os.path.join(out, 'ex')
    u = truncate(src, U, theta)
    rho0 = str(rho0)
    run(out, ['prep_as.py', U, P, '--rho0', rho0], env)
    run(out, ['ex_step2.py', U, E], env)
    run(out, ['make_ak_float.py', '--grid', P + '_As.npz', '--s2', E + '_s2.pkl', '--ubar', U, '--out', os.path.join(out, 'AK.npy')], env)
    run(out, ['make_aprime.py', os.path.join(out, 'AK.npy'), os.path.join(out, 'aprime')], env)
    ah, S = os.path.join(out, 'aprime_Ahat.npy'), os.path.join(out, 'aprime_S.npy')
    run(out, ['ex_alpha.py', '--ahat', ah, '--S', S, '--s2', E + '_s2.pkl', '--ubar', U, '--vartheta-hex', VH, '--out', E,
              '--threads', '2'], env)
    run(out, ['ex_z0_tile.py', '--ahat', ah, '--S', S, '--grid', P + '_As.npz', '--s2', E + '_s2.pkl', '--ubar', U,
              '--vartheta-hex', VH, '--task', '0', '--rows-per-task', '100000', '--out', os.path.join(out, 'z0tiles', 'z0tile_00'),
              '--threads', '2'], env)
    run(out, ['z1_cols.py', U, P, 'exact:' + E + '_alpha.pkl', rho0, '1', '0', os.path.join(out, 'z1cols', 'cols')], env)
    run(out, ['z1_final.py', U, P, 'exact:' + E + '_alpha.pkl', os.path.join(out, 'z1cols', 'cols'), '1', os.path.join(out, 'z1')], env)
    run(out, ['ex_z0_reduce.py', '--tiles', os.path.join(out, 'z0tiles', 'z0tile_*.pkl'), '--s2', E + '_s2.pkl', '--ubar', U,
              '--vartheta-hex', VH, '--alpha', E + '_alpha.pkl', '--aprime-json', os.path.join(out, 'aprime_aprime.json'),
              '--grid', P + '_As.npz', '--out', E], env)
    run(out, ['ex_radii.py', '--alpha', E + '_alpha.pkl', '--z0', E + '_z0.pkl', '--z1', os.path.join(out, 'z1_z1.pkl'),
              '--s2', E + '_s2.pkl', '--ubar', U, '--vartheta-hex', VH, '--prep-json', P + '_prep.json', '--out', E], env)
    res = {}
    for f in ('z1prep_prep.json', 'ex_s2.json', 'aprime_aprime.json', 'ex_alpha.json', 'ex_z0.json', 'z1_z1.json', 'ex_radii.json'):
        res[f] = json.load(open(os.path.join(out, f)))
    summary = dict(theta=theta, unknowns=u['nz'] + u['nw'] + 1, Z0=res['ex_z0.json']['Z0'], Z1=res['z1_z1.json']['Z1'],
                   Y0=res['ex_alpha.json']['Y0'], radii_verified=res['ex_radii.json'].get('verified'),
                   failed_checks=[(f, c['name']) for f, j in res.items() for c in j.get('checks', [])
                                  if not c['pass'] and c['name'] not in RADII_CHECKS])
    json.dump(summary, open(os.path.join(out, 'summary.json'), 'w'), indent=1)
    print(json.dumps(summary, indent=1))
    return summary


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 30, int(sys.argv[3]) if len(sys.argv) > 3 else 20,
         sys.argv[4] if len(sys.argv) > 4 else 'd3')
