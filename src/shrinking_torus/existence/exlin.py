"""Pure library for the float-free existence certificate: index sets, exact weight bounds, outward decimal
output, provenance.  No floating point is used for any bound: all comparisons and bounds are integer or Fraction
arithmetic.  (The only float operation is float.fromhex on the stored binary64 hex strings, which is exact.)

Reduced basis (paper Sec. 3.1), frequency variables as in rigorous/common.py:
  W-mode (p,n): p % 3 != 0, p >= 1, n >= 0, |e|_1 = 2;   X3-mode (p,n): p % 3 == 0, n >= 1, |e|_1 = 1;
  theta^2 = p^2 + sigma_bar n^2, sigma_bar a dyadic rational (binary64).
Index order: W-modes sorted by (p,n), then X3-modes sorted by (p,n)  (identical to rigorous/common.ThetaSet).
Unknown layout [W..., X3..., sigma]; residual layout [W..., X3..., eta].
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import hashlib, os, glob, decimal, json
from fractions import Fraction
from math import isqrt
import numpy as np


# ---------------------------------------------------------------- sigma_bar, index sets
def sigma_from_hex(h):
    s = Fraction(float.fromhex(h))
    d = s.denominator
    if d & (d - 1):
        raise RuntimeError('sigma_bar is not dyadic')
    return s


def index_set(sig, hi, lo=None):
    """reduced indices with lo < theta <= hi (exact comparisons of theta^2 with hi^2, lo^2; hi, lo rationals).
    Returns dict with int64 arrays zp, zn, wp, wn."""
    sig = Fraction(sig); hi2 = Fraction(hi) ** 2; lo2 = None if lo is None else Fraction(lo) ** 2
    z = []; w = []
    Pmax = isqrt(int(hi2)) + 1
    for p in range(0, Pmax + 1):
        rem = hi2 - p * p
        if rem < 0:
            break
        nmax = isqrt(int(rem / sig)) + 1
        for n in range(0, nmax + 1):
            t2 = p * p + sig * n * n
            if t2 > hi2 or (lo2 is not None and t2 <= lo2):
                continue
            if p % 3 and p >= 1:
                z.append((p, n))
            if p % 3 == 0 and n >= 1:
                w.append((p, n))
    A = lambda L, k: np.array([t[k] for t in L], dtype=np.int64)
    return dict(zp=A(z, 0), zn=A(z, 1), wp=A(w, 0), wn=A(w, 1), nz=len(z), nw=len(w))


def flat(S):
    """p, n, |e|_1 arrays in unknown order (W then X3)."""
    p = np.concatenate([S['zp'], S['wp']]); n = np.concatenate([S['zn'], S['wn']])
    e = np.concatenate([np.full(S['nz'], 2, np.int64), np.full(S['nw'], 1, np.int64)])
    return p, n, e


# ---------------------------------------------------------------- exact theta bounds
def theta2_num(p, n, sig):
    """theta^2 * den as Python ints, den = denominator of sig (power of two)."""
    sn, sd = sig.numerator, sig.denominator
    return [int(a) * int(a) * sd + sn * int(b) * int(b) for a, b in zip(p, n)], sd


def theta_grid(p, n, sig, g):
    """integers (lo, hi) with lo/2^g <= theta <= hi/2^g, via integer square roots:
    theta^2 4^g = t2num 4^g / sd (sd = 2^s); lo = isqrt(floor(.)), hi = lo + 1 unless exact."""
    t2, sd = theta2_num(p, n, sig)
    lo = []; hi = []
    for v in t2:
        x = (v << (2 * g)) // sd            # floor(theta^2 4^g)
        r = isqrt(x)                         # r^2 <= x <= theta^2 4^g
        lo.append(r)
        exact = (r * r * sd == (v << (2 * g)))
        hi.append(r if exact else r + 1)     # (r+1)^2 > x, and (r+1)^2 integer > floor(.) implies >= theta^2 4^g
    return lo, hi


def omega_upper_int(e, thi):
    """W_i = |e_i|_1 * thi_i (Python ints): omega_i <= W_i / 2^g."""
    return [int(a) * int(b) for a, b in zip(e, thi)]


# ---------------------------------------------------------------- rationals, decimals
def ceil_div(a, b):
    return -((-a) // b)


def dec_up(fr, digits=17):
    fr = Fraction(fr)
    ctx = decimal.Context(prec=digits, rounding=decimal.ROUND_CEILING)
    return str(ctx.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))


def dec_down(fr, digits=17):
    fr = Fraction(fr)
    ctx = decimal.Context(prec=digits, rounding=decimal.ROUND_FLOOR)
    return str(ctx.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))


def frac_to_json(fr):
    fr = Fraction(fr)
    return [str(fr.numerator), str(fr.denominator)]


def frac_from_json(v):
    return Fraction(int(v[0]), int(v[1]))


def check(name, paper_ref, statement, value, ok):
    return dict(name=name, paper_ref=paper_ref, statement=statement, value=value, **{'pass': bool(ok)})


# ---------------------------------------------------------------- provenance
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()


def file_record(path):
    return dict(path=os.path.abspath(path), sha256=sha256_file(path), bytes=os.path.getsize(path))


def records(paths):
    return {os.path.basename(p): file_record(p) for p in paths}


CODE_DIR = os.path.dirname(os.path.abspath(__file__))


def code_sha256():
    """sha256 of every *.py, *.slurm and *.sh file of the existence code directory and of its slurm/ subdirectory."""
    fs = sorted(set(glob.glob(os.path.join(CODE_DIR, '*.py')) + glob.glob(os.path.join(CODE_DIR, '*.slurm'))
                    + glob.glob(os.path.join(CODE_DIR, '*.sh')) + glob.glob(os.path.join(CODE_DIR, 'slurm', '*'))))
    return {os.path.relpath(f, CODE_DIR): sha256_file(f) for f in fs if os.path.isfile(f)}


CODE_SHA256_AT_IMPORT = code_sha256()        # taken when a step script starts (it imports this module first)

REQUIRED_FLINT, REQUIRED_PYTHON_FLINT = '3.6.0', '0.9.0'


def flint_versions():
    """the versions of FLINT and python-flint, which must be exactly REQUIRED_FLINT and REQUIRED_PYTHON_FLINT (raises
    RuntimeError otherwise).  Recorded as flint_versions in the provenance of every step."""
    import flint
    v = dict(flint=str(flint.__FLINT_VERSION__), python_flint=str(flint.__version__))
    if v != dict(flint=REQUIRED_FLINT, python_flint=REQUIRED_PYTHON_FLINT):
        raise RuntimeError('FLINT %s and python-flint %s are required, found %r' % (REQUIRED_FLINT, REQUIRED_PYTHON_FLINT, v))
    return v


FLINT_VERSIONS = flint_versions()

PROVENANCE_README = (" Provenance: input_files gives path, sha256 and size of every file read; output_files the same for the "
                     "files written; code_sha256 the sha256 of every code file of the existence code directory, taken when "
                     "the step started; flint_versions the versions of FLINT and python-flint (required exactly: 3.6.0, 0.9.0).")


def provenance(inputs, outputs=()):
    return dict(input_files=records(inputs), output_files=records(outputs), code_sha256=CODE_SHA256_AT_IMPORT,
                flint_versions=FLINT_VERSIONS)


def dump_json(obj, path):
    with open(path, 'w') as fh:
        json.dump(obj, fh, indent=1)
