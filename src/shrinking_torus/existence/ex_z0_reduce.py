"""Reduction of the exact Z0 tiles.  Step script.

From the tile pickles of ex_z0_tile.py (row blocks covering all n rows exactly once) this forms, for every unknown column c,
the exact rational upper bound
    Z0_c = [ 2^(T0-F-T_c-g) sum_I colX_I,c  +  2^-(2G+5) 2^-(g+Smax) sum_I EW_I,c  +  2^-(T_c+1) ||v||_1 ] / omega_c^low
of (1/omega_c) sum_r omega_r |(I - A' DF_K)_{rc}|  (eq:Z0, eq:opnorm; derivation in ex_z0_tile.py and exdf.py), with
||v||_1 = sum_l sum_I V_I,l 2^-(g+Smax), omega_c^low = |e_c|_1 thetalo_c 2^-g (isqrt) and omega_sigma = vartheta, and
Z0 = max_c Z0_c.  It also checks that all tiles used identical Dhat/Wk column blocks and T_c (sha256 per block), and, if
that sum_I V_I equals the V of the ex_alpha pickle exactly.  Provenance assertions: every tile used the vartheta given here,
the same S, grid, ex_s2 and Ubar (sha256; ex_s2, Ubar and, if --grid is given, the grid equal the files given here; S equals
the S of ex_alpha and of aprime_aprime.json), and the sha256 of its rows of Ahat equals the block hash recorded by ex_alpha,
whose sha256 of the whole file Ahat equals the one recorded by make_aprime.py in aprime_aprime.json; every tile ran the
FLINT self-test at the shape of its products (rows_per_task x n x cb) and used FLINT 3.6.0 / python-flint 0.9.0.  The checks
tiles_consistent and tiles_provenance are the conjunctions of these conditions; if one of them fails the step raises
RuntimeError after writing nothing.
usage: ex_z0_reduce.py --tiles 'GLOB' --s2 F --ubar F --vartheta-hex H --alpha F --aprime-json F --out PREFIX [--grid F]"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, time, json, pickle, argparse, glob
from fractions import Fraction
import numpy as np
import exlin as L

T00 = time.time()
ap = argparse.ArgumentParser()
for a in ('--tiles', '--s2', '--ubar', '--vartheta-hex', '--out'):
    ap.add_argument(a, required=True)
ap.add_argument('--alpha', required=True); ap.add_argument('--aprime-json', required=True); ap.add_argument('--grid', default=None)
A_ = ap.parse_args()
U_ = json.load(open(A_.ubar)); sig = L.sigma_from_hex(U_['sigma_bar_hex'])
vth = L.sigma_from_hex(A_.vartheta_hex)
files = sorted(glob.glob(A_.tiles))
tiles = [pickle.load(open(f, 'rb')) for f in files]
tiles.sort(key=lambda t: t['r0'])
n = tiles[0]['n']; nX = n - 1
cons = {}                                  # conditions of the check tiles_consistent
for k in ('g', 'F', 'T0', 'G', 'Smax', 'n'):
    cons['same_' + k] = len(set(t[k] for t in tiles)) == 1
g, F, T0, G, Smax = (tiles[0][k] for k in ('g', 'F', 'T0', 'G', 'Smax'))
cons['rows_covered_once'] = (tiles[0]['r0'] == 0 and tiles[-1]['r1'] == n
                             and all(a['r1'] == b['r0'] for a, b in zip(tiles, tiles[1:])))
# consistency of the column blocks between tiles
ref = {(b['c0'], b['c1']): (b['Dhat_sha256'], b['Wk_sha256']) for b in tiles[0]['blocks']}
cons['same_column_blocks'] = all(ref.get((b['c0'], b['c1'])) == (b['Dhat_sha256'], b['Wk_sha256'])
                                 for t in tiles for b in t['blocks'])
cons['same_Tcol'] = all(t['Tcol'] == tiles[0]['Tcol'] for t in tiles)
Tcol = tiles[0]['Tcol']
cons['all_columns_computed'] = len(Tcol) == n and all(x is not None for x in Tcol)
if not all(cons.values()):
    raise RuntimeError('inconsistent Z0 tiles: %r' % [k for k, v in cons.items() if not v])
# provenance of the tiles
al = pickle.load(open(A_.alpha, 'rb'))
apj = json.load(open(A_.aprime_json))
ap_out = apj['output_files']
ap_sha = {suf: [v['sha256'] for k, v in ap_out.items() if k.endswith(suf)] for suf in ('_Ahat.npy', '_S.npy')}
if not all(len(v) == 1 for v in ap_sha.values()):
    raise RuntimeError('aprime json does not name one Ahat and one S: %r' % list(ap_out.keys()))
ablk = {(a, b): h for a, b, h in al['Ahat_block_sha256']}
sha_s2, sha_ubar = L.sha256_file(A_.s2), L.sha256_file(A_.ubar)
ish = tiles[0]['input_sha256']
prov = {                                   # conditions of the check tiles_provenance
    'alpha_Ahat_is_aprime_Ahat': al['Ahat_sha256'] == ap_sha['_Ahat.npy'][0],
    'alpha_S_is_aprime_S': al['S_sha256'] == ap_sha['_S.npy'][0],
    'tiles_vartheta': all(t['vartheta'] == vth and t['vartheta_hex'] == A_.vartheta_hex for t in tiles),
    'tiles_same_inputs': all(t['input_sha256'] == ish for t in tiles),
    'tiles_Ahat_rows': all(t['Ahat_rows_sha256'] == ablk.get((t['r0'], t['r1'])) for t in tiles),
    'tiles_S_s2_ubar': ish['S'] == al['S_sha256'] and ish['s2'] == sha_s2 and ish['ubar'] == sha_ubar,
    'tiles_grid': (ish['grid'] == L.sha256_file(A_.grid)) if A_.grid else True,
    'tiles_flint_versions': all(t.get('flint_versions') == L.FLINT_VERSIONS for t in tiles),
    'tiles_flint_selftest': all(t.get('flint_selftest_shape') == [min(t['rows_per_task'], n), n, min(t['cb'], n)]
                                and min(t['rows_per_task'], n) >= t['r1'] - t['r0']
                                and all(b['c1'] - b['c0'] <= min(t['cb'], n) for b in t['blocks']) for t in tiles),
}
provenance_ok = all(prov.values())
if not provenance_ok:
    raise RuntimeError('provenance of the Z0 tiles: %r' % [k for k, v in prov.items() if not v])
colX = [sum(t['colX'][c] for t in tiles) for c in range(n)]
EW = [sum(t['EW'][c] for t in tiles) for c in range(nX)]
V = [sum(t['VI'][l] for t in tiles) for l in range(n)]
V_check = (al['V'] == V and al['g'] == g and al['Smax'] == Smax)
if not V_check:
    raise RuntimeError('column norms of the tiles differ from ex_alpha')
Dv = 1 << (g + Smax)
vnorm = Fraction(sum(V), Dv)
Ks = L.index_set(sig, U_['Theta']); p, nn, e = L.flat(Ks); assert p.size == nX
thlo, _ = L.theta_grid(p, nn, sig, g)
best = None; parts_max = [Fraction(0)] * 3
for c in range(n):
    Tc = Tcol[c]
    a1 = Fraction(colX[c], 1 << (F - T0 + Tc + g))
    a2 = Fraction(EW[c], 1 << (2 * G + 5 + g + Smax)) if c < nX else Fraction(0)
    a3 = vnorm / (1 << (Tc + 1))
    wlo = Fraction(int(e[c]) * int(thlo[c]), 1 << g) if c < nX else vth
    for k, a in enumerate((a1, a2, a3)):
        parts_max[k] = max(parts_max[k], a / wlo)
    z = (a1 + a2 + a3) / wlo
    if best is None or z > best[0]:
        best = (z, c)
Z0, cmax = best
argmax = 'sigma' if cmax == nX else [int(p[cmax]), int(nn[cmax])]
pickle.dump(dict(readme='Exact Z0 upper bound (Fraction) from ex_z0_reduce.py; parts_max = maxima over columns of the three '
                 'terms (exact product incl. floor-division term, kernel error, grid rounding), each divided by omega_c^low.',
                 Z0=Z0, argmax=argmax, parts_max=parts_max, vnorm=vnorm), open(A_.out + '_z0.pkl', 'wb'), protocol=4)
checks = [L.check('Z0', 'eq:Z0-def', 'Z0 = ||I - A\' DF_K|| <= value', L.dec_up(Z0), Fraction(L.dec_up(Z0)) >= Z0),
          L.check('Z0_lt_1', 'lem:A', 'Z0 < 1 (A injective)', L.dec_up(Z0), Z0 < 1),
          L.check('tiles_consistent', 'eq:Z0-enclosure', 'all row tiles used identical Dhat, Wk, T_c; rows covered exactly once', str(len(tiles)), all(cons.values())),
          L.check('V_matches_alpha', 'eq:constants', 'column norms of A\' in the tiles equal those of ex_alpha exactly', 'equal', V_check),
          L.check('tiles_provenance', 'eq:A', 'every tile used the same vartheta, S, grid, ex_s2, Ubar, and the rows of the Ahat '
                  'read by ex_alpha and written by make_aprime (sha256)', 'equal', provenance_ok)]
res = dict(readme='Z0 = ||I - A\' DF_K|| (eq:Z0-def, operator norm eq:opnorm on Pi X) for A\' = diag(2^-S) Ahat, exact rational upper bound '
           'rounded up (ex_z0_reduce.py; error model in ex_z0_tile.py, exdf.py). Z0_parts_max: maxima over columns of '
           '[exact product part including the floor-division term, kernel error part sum_l v_l Wk 2^-(2G+5), grid rounding part '
           '2^-(T_c+1) ||v||_1], each divided by omega_c.' + L.PROVENANCE_README,
           Z0=L.dec_up(Z0), Z0_argmax=argmax, Z0_parts_max=[L.dec_up(x, 6) for x in parts_max], vnorm=L.dec_up(vnorm),
           g=g, F=F, T0=T0, G=G, Smax=Smax, T_range=[min(Tcol), max(Tcol)], tiles=len(tiles), vartheta_hex=A_.vartheta_hex,
           Ahat_sha256=al['Ahat_sha256'], tile_input_sha256=ish, tile_conditions=dict(**cons, **prov),
           tile_flint_selftest_shapes=sorted(set(tuple(t['flint_selftest_shape']) for t in tiles)),
           tile_seconds=[json.load(open(f[:-4] + '.json'))['seconds'] for f in files if os.path.exists(f[:-4] + '.json')],
           checks=checks, seconds=round(time.time() - T00, 1))
ins = files + [A_.s2, A_.ubar, A_.alpha, A_.aprime_json] + ([A_.grid] if A_.grid else [])
res.update(**L.provenance(ins, [A_.out + '_z0.pkl']))
L.dump_json(res, A_.out + '_z0.json')
print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256', 'input_files', 'output_files')}, indent=1))
