"""Shared definitions for the float-free Morse-index computation (paper, Section 6, sec:index-computation).

Adapted from the earlier floating-point pipeline (not part of this package), with its floating-point error model removed.
Every certified quantity of this chain is an exact rational (Python Fraction, FLINT integer polynomial products from
rigorous/exact.py) or an Arb ball
(python-flint, 200 bits).  FLINT 3.6.0 and python-flint 0.9.0 are required exactly: flint_versions() checks this at import,
and provenance() records the result as flint_versions in the step JSONs.  Floating point is used only to produce approximate objects that the proof treats as arbitrary
data (g, the shifts nu_s, the congruence matrices Y) and for non-rigorous cross-checks, which are labelled as such.

Imported from the sibling package rigorous (../rigorous): exact.py (exact trigonometric polynomials) and, from common.py, only the exact
helpers dec_up/dec_down (outward decimal rounding of Fractions by the decimal module), sha256_file and file_record.
The float error model of common.py (U, gamma, INFL, ABS, up) is NOT imported.  The sha256 of both files is recorded.
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, glob, json, math
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RIG = os.path.join(os.path.dirname(HERE), 'rigorous')
sys.path.insert(0, RIG)
import exact as ex                                            # noqa: E402  (rigorous/exact.py)
from common import dec_up, dec_down, sha256_file, file_record  # noqa: E402,F401  (exact helpers only)

REQUIRED_FLINT, REQUIRED_PYTHON_FLINT = '3.6.0', '0.9.0'
def flint_versions():
    """the versions of FLINT and python-flint, which must be exactly REQUIRED_FLINT and REQUIRED_PYTHON_FLINT (raises otherwise)"""
    import flint
    v = dict(flint=str(flint.__FLINT_VERSION__), python_flint=str(flint.__version__))
    if v != dict(flint=REQUIRED_FLINT, python_flint=REQUIRED_PYTHON_FLINT):
        raise RuntimeError('FLINT %s and python-flint %s are required, found %r' % (REQUIRED_FLINT, REQUIRED_PYTHON_FLINT, v))
    return v
FLINT_VERSIONS = flint_versions()

# Sectors (basis functions c_x(n x) c_t(j t)): key -> (n mod 3 class, sx, st), sx/st = 0 cos, 1 sin.
# 'A' class: 3 | n;  'E' class: 3 does not divide n.  Mulliken labels of D_3h (z = A2'', R_z = A2', (x,y) = E', (R_x,R_y) = E'').
SECTORS = {
    'A_ee': ('A', 0, 0), 'A_oe': ('A', 1, 0), 'A_eo': ('A', 0, 1), 'A_oo': ('A', 1, 1),
    'E_e': ('E', 0, 0), 'E_o': ('E', 0, 1), 'E_e_sin': ('E', 1, 0), 'E_o_sin': ('E', 1, 1)}
MULLIKEN = {'A_ee': "A1'", 'A_oe': "A2'", 'A_eo': "A2''", 'A_oo': "A1''", 'E_e': "E'_c", 'E_o': "E''_c",
            'E_e_sin': "E'_s", 'E_o_sin': "E''_s"}
MULT = {'A_ee': 1, 'A_oe': 1, 'A_eo': 1, 'A_oo': 1, 'E_e': 2, 'E_o': 2}
# expected counts m_s and the number z_s of exact rotation fields in the sector (paper, tab:sectors)
M_EXPECTED = {'A_ee': 3, 'A_oe': 0, 'A_eo': 1, 'A_oo': 0, 'E_e': 3, 'E_o': 0}
Z_ROT = {'A_ee': 0, 'A_oe': 1, 'A_eo': 0, 'A_oo': 0, 'E_e': 0, 'E_o': 1}
TESTED = ['A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o']


def sector_modes(key, sig, K):
    """modes (n, j) of the sector with n^2 + sig j^2 <= K^2, decided by exact rational comparison (sig, K rationals)."""
    cls, sx, st = SECTORS[key]
    sig = Fr(sig); K2 = Fr(K) ** 2
    out = []
    jmax = int(math.isqrt(int(K2 / sig) + 1)) + 1
    for n in range(0, int(math.isqrt(int(K2) + 1)) + 2):
        if (cls == 'A') != (n % 3 == 0):
            continue
        if sx == 1 and n == 0:
            continue
        for j in range(0, jmax + 1):
            if st == 1 and j == 0:
                continue
            if n * n + sig * j * j <= K2:
                out.append((n, j))
    return out


def theta_mask(Mx, Nx, sig, K):
    """boolean array over exponential frequencies (m, n), m in [-Mx, Mx], n in [-Nx, Nx]: m^2 + sig n^2 <= K^2.
    Exact: for each m the admissible |n| are those with n^2 <= floor((K^2 - m^2)/sig), an integer square root."""
    sig = Fr(sig); K2 = Fr(K) ** 2
    mask = np.zeros((2 * Mx + 1, 2 * Nx + 1), dtype=bool)
    for m in range(-Mx, Mx + 1):
        rem = K2 - m * m
        if rem < 0:
            continue
        q = rem / sig
        nmax = math.isqrt(q.numerator // q.denominator)     # n^2 <= q  <=>  n^2 <= floor(q) for integers n
        if not (nmax * nmax <= q < (nmax + 1) ** 2):
            raise RuntimeError('check failed: nmax * nmax <= q < (nmax + 1) ** 2')
        lo, hi = max(-nmax, -Nx), min(nmax, Nx)
        mask[m + Mx, lo + Nx:hi + Nx + 1] = True
    return mask


def wiener_masked(f, mask=None):
    """exact sum |fhat| over the entries where mask is True (all entries if mask is None)."""
    G = f.G if mask is None else f.G[mask]
    return Fr(int(sum(abs(int(v)) for v in np.ravel(G))), 1 << f.S)


def sqrt_up(q):
    """rational upper bound of sqrt(q), q >= 0 rational (relative accuracy ~1e-120), verified by squaring."""
    q = Fr(q); s = 100
    a = math.isqrt((q.numerator << (2 * s * 4)) // q.denominator) + 1
    r = Fr(a, 1 << (s * 4))
    if not (r * r >= q):
        raise RuntimeError('check failed: r * r >= q')
    return r


def sqrt_down(q):
    q = Fr(q); s = 100
    a = math.isqrt((q.numerator << (2 * s * 4)) // q.denominator)
    r = Fr(a, 1 << (s * 4))
    if not (r * r <= q):
        raise RuntimeError('check failed: r * r <= q')
    return r


def code_sha256():
    """sha256 of every code file of this package (index) and of the two files imported from rigorous."""
    names = (sorted(glob.glob(os.path.join(HERE, '*.py'))) + sorted(glob.glob(os.path.join(HERE, '*.slurm')))
             + sorted(glob.glob(os.path.join(HERE, '*.sh'))))
    d = {os.path.basename(f): sha256_file(f) for f in names}
    for f in ('exact.py', 'common.py'):
        d['../rigorous/' + f] = sha256_file(os.path.join(RIG, f))
    return d


def provenance(inputs):
    return dict(input_files={os.path.basename(p): file_record(p) for p in inputs}, code_sha256=code_sha256(),
                flint_versions=flint_versions())


PROV_README = (" Provenance: input_files gives path, sha256 and size of every file read; output_files the same for binary files "
               "written; code_sha256 the sha256 of every code file of the package index and of rigorous/exact.py, "
               "rigorous/common.py, hashed at run time; flint_versions the versions of FLINT and python-flint, required to be "
               "exactly 3.6.0 and 0.9.0.")


def load_ubar(path):
    """Ubar as exact EF objects (X components, parities (0,0),(1,0),(0,1)), sigma_bar as Fraction, Theta.
    The binary64 hex strings of the file are read as exact dyadic rationals (float.fromhex is exact)."""
    U_ = json.load(open(path))
    sig = Fr(float.fromhex(U_['sigma_bar_hex']))
    zc = {(p, n): Fr(float.fromhex(h)) for p, n, h in U_['z']}
    wc = {(p, n): Fr(float.fromhex(h)) for p, n, h in U_['w']}
    SA = max([v.denominator.bit_length() - 1 for v in list(zc.values()) + list(wc.values())] + [0])
    Mx = max([p for p, n in zc] + [p for p, n in wc]); Nx = max([n for p, n in zc] + [n for p, n in wc])
    A = [np.zeros((Mx + 1, Nx + 1), dtype=object) for _ in range(3)]
    for a in A:
        a[:] = 0
    for (p, n), v in zc.items():
        iv = v * (1 << SA)
        if not (iv.denominator == 1):
            raise RuntimeError('check failed: iv.denominator == 1')
        A[0][p, n] = int(iv); A[1][p, n] = int(iv) if p % 3 == 1 else -int(iv)
    for (p, n), v in wc.items():
        iv = v * (1 << SA)
        if not (iv.denominator == 1):
            raise RuntimeError('check failed: iv.denominator == 1')
        A[2][p, n] = int(iv)
    PAR = [(0, 0), (1, 0), (0, 1)]
    X = [ex.from_coef(A[k], *PAR[k], SA) for k in range(3)]
    return X, sig, U_['Theta'], U_


def float_coef_arrays(U_):
    """float coefficient arrays (3, P+1, N+1) of Xbar in the parity bases cos cos, sin cos, cos sin (exact binary64).
    Used only by the non-rigorous steps s1 and s5."""
    z = [(p, n, float.fromhex(h)) for p, n, h in U_['z']]; w = [(p, n, float.fromhex(h)) for p, n, h in U_['w']]
    P = max([p for p, n, v in z] + [p for p, n, v in w]); N = max([n for p, n, v in z] + [n for p, n, v in w])
    A = np.zeros((3, P + 1, N + 1))
    for p, n, v in z:
        A[0, p, n] = v; A[1, p, n] = v if p % 3 == 1 else -v
    for p, n, v in w:
        A[2, p, n] = v
    return A
