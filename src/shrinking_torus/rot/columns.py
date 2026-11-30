"""Library: exact columns D e_j of the multiplier operator D xi = M_0 xi + M_1 xi_x + M_2 xi_t of (eq:M) on the
rotational index set, with exact weighted column sums.  Used by step3_linear.py (columns in K) and step4_z1.py
(shell columns Theta < theta <= Theta + rho0).

For every column the field D e_j is computed as an exact trigonometric polynomial (exactlib), it is checked exactly to
lie in C_rot (rotlib.check_rot_field), and all of its coefficients D_{i'j} in the basis e_{i'} are read off.  Hence the
sums below run over every nonzero entry of the column, and no row is omitted."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import pickle
import exactlib as ex
import rotlib as rl

_G = {}

def init_worker(s2_pkl, L, rows_hi, beta_int=None, beta_L=None, want_K=False):
    """Load the exact multipliers.  beta_int: dict key -> integer 2^beta_L * beta_i (an exact dyadic upper bound of
    beta_i) for all rows; if None, the rows outside K are weighted with I_i = 2^L |e_i|_1 inv_theta_hi(i) >= 2^L |e_i|_1/theta_i
    and the rows in K are skipped (block columns)."""
    pk = pickle.load(open(s2_pkl, 'rb'))
    _G['M'] = {k: ex.EF(*v) for k, v in pk['M'].items()}
    geo = rl.Geo(pk['s'], pk['E']); _G['geo'] = geo
    _G['K'] = set(pk['K']); _G['want_K'] = want_K
    rows = rl.rot_indices(geo, rows_hi)
    _G['rowset'] = set(rows)
    if beta_int is None:
        I = {}
        for key in rows:
            v = rl.e1(key) * geo.inv_theta_hi(key[1], key[2], L)
            if not ((1 << L) % v.denominator == 0):
                raise RuntimeError('check failed: (1 << L) % v.denominator == 0')
            I[key] = int(v * (1 << L))
        _G['beta'] = I; _G['LB'] = L; _G['skipK'] = True
    else:
        if not (set(beta_int) >= set(rows)):
            raise RuntimeError('check failed: set(beta_int) >= set(rows)')
        _G['beta'] = beta_int; _G['LB'] = beta_L; _G['skipK'] = False

def column(key):
    """Returns (key, S, coefficients on the rows in K if want_K else None, T, LB, number of nonzero coefficients, in_rot), where
    the coefficients are int/2^S, T = 2^(S+LB) * sum_{i'} beta_i' |D_i'j| exactly (sum over i' not in K for block columns),
    and in_rot is the result of the exact test that D e_j lies in C_rot (the function raises if it fails)."""
    F = rl.apply_D(_G['M'], key)
    in_rot = rl.rot_field_ok(F)
    if not in_rot:
        raise RuntimeError('column D e_j not in C_rot: %r' % (key,))
    S, c = rl.rot_coefficients(F)
    beta = _G['beta']; Kset = _G['K']; skipK = _G['skipK']
    tot = 0
    for k, v in c.items():
        if not (k in _G['rowset']):
            raise RuntimeError("check failed: k in _G['rowset']: %r" % (k,))
        if skipK and k in Kset:
            continue
        tot += beta[k] * abs(v)
    sel = {k: v for k, v in c.items() if k in Kset} if _G['want_K'] else None
    return key, S, sel, tot, _G['LB'], len(c), in_rot

def run_columns(keys, s2_pkl, L, rows_hi, procs=1, **kw):
    if procs <= 1:
        init_worker(s2_pkl, L, rows_hi, **kw)
        return [column(k) for k in keys]
    import multiprocessing as mp
    ctx = mp.get_context('fork')
    with ctx.Pool(procs, initializer=_init_kw, initargs=(s2_pkl, L, rows_hi, kw)) as pool:
        return pool.map(column, keys, chunksize=max(1, len(keys) // (8 * procs)))

def _init_kw(s2_pkl, L, rows_hi, kw):
    init_worker(s2_pkl, L, rows_hi, **kw)
