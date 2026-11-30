"""Pure exact helpers for the float-free Z1 computation.  No floating point is used for any bound.

Reduced basis (paper Sec. 3.1; frequency variables as in rigorous/common.py):
  W-mode (p,n), p%3 != 0, p>=1, n>=0 (|e|_1 = 2);  X3-mode (p,n), p%3 == 0, n>=1 (|e|_1 = 1);
  theta^2 = p^2 + sigma n^2, sigma = sigma_bar (an exact dyadic rational).
Index lists are sorted by (p, n), W-modes first, then X3-modes (same order as rigorous/common.ThetaSet).
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import hashlib, os, glob, decimal
from fractions import Fraction
from math import isqrt
import numpy as np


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
    """sha256 of every *.py, *.slurm and *.sh file of the existence code directory and of its slurm/ subdirectory
    (the same set as exlin.code_sha256)."""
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


def provenance(inputs):
    return dict(input_files=records(inputs), code_sha256=CODE_SHA256_AT_IMPORT, flint_versions=FLINT_VERSIONS)


PROVENANCE_README = (" Provenance: input_files gives path, sha256 and size of every file read; output_files the same for binary "
                     "files written; code_sha256 the sha256 of every code file of the existence code directory, taken when "
                     "the step started; flint_versions the versions of FLINT and python-flint (required exactly: 3.6.0, 0.9.0).")


def dec_up(fr, digits=17):
    """decimal string >= fr (exact outward rounding with the decimal module)."""
    fr = Fraction(fr)
    ctx = decimal.Context(prec=digits, rounding=decimal.ROUND_CEILING)
    return str(ctx.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))


def dec_down(fr, digits=17):
    fr = Fraction(fr)
    ctx = decimal.Context(prec=digits, rounding=decimal.ROUND_FLOOR)
    return str(ctx.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))


def check(name, paper_ref, statement, value, ok):
    return dict(name=name, paper_ref=paper_ref, statement=statement, value=value, **{'pass': bool(ok)})


def sigma_from_hex(h):
    """exact dyadic sigma_bar from the binary64 hex string of the Ubar file (float.fromhex is exact)."""
    return Fraction(float.fromhex(h))


def nmax_for(sig, hi2):
    """largest n >= 0 with sig n^2 <= hi2 (exact)."""
    sig = Fraction(sig); hi2 = Fraction(hi2)
    q = hi2 / sig
    n = isqrt(q.numerator // q.denominator)
    while sig * (n + 1) ** 2 <= hi2:
        n += 1
    while n > 0 and sig * n * n > hi2:
        n -= 1
    return n


class ThetaSetExact:
    """Reduced indices with lo < theta <= hi (lo=None: no lower bound), all comparisons exact."""
    def __init__(self, sig, hi, lo=None):
        sig = Fraction(sig); hi2 = Fraction(hi) ** 2; lo2 = None if lo is None else Fraction(lo) ** 2
        self.sig = sig
        P = isqrt(hi2.numerator // hi2.denominator) + 1
        Nn = nmax_for(sig, hi2)
        z = []; w = []
        for p in range(0, P + 1):
            for n in range(0, Nn + 1):
                t2 = p * p + sig * n * n
                if t2 > hi2 or (lo2 is not None and t2 <= lo2):
                    continue
                if p % 3 and p >= 1:
                    z.append((p, n))
                if p % 3 == 0 and n >= 1:
                    w.append((p, n))
        self.zp = np.array([a for a, b in z], dtype=np.int64); self.zn = np.array([b for a, b in z], dtype=np.int64)
        self.wp = np.array([a for a, b in w], dtype=np.int64); self.wn = np.array([b for a, b in w], dtype=np.int64)
        self.nz, self.nw = len(z), len(w)
        self.M = int(max(self.zp.max() if self.nz else 0, self.wp.max() if self.nw else 0))
        self.N = int(max(self.zn.max() if self.nz else 0, self.wn.max() if self.nw else 0))

    @property
    def nX(self):
        return self.nz + self.nw

    def types(self):
        return np.concatenate([np.zeros(self.nz, np.int64), np.ones(self.nw, np.int64)])

    def p_all(self):
        return np.concatenate([self.zp, self.wp])

    def n_all(self):
        return np.concatenate([self.zn, self.wn])

    def e1(self):
        return np.concatenate([2 * np.ones(self.nz, np.int64), np.ones(self.nw, np.int64)])

    def keys(self):
        return [('z', int(p), int(n)) for p, n in zip(self.zp, self.zn)] + [('w', int(p), int(n)) for p, n in zip(self.wp, self.wn)]


def theta_lo_num(p, n, sig, L):
    """integer s with s/2^L <= theta = sqrt(p^2 + sig n^2) (exact: s = isqrt(floor(theta^2 4^L)))."""
    t2 = (p * p + Fraction(sig) * n * n) * (1 << (2 * L))
    return isqrt(t2.numerator // t2.denominator)


def theta_hi_num(p, n, sig, L):
    """integer s with s/2^L >= theta."""
    t2 = (p * p + Fraction(sig) * n * n) * (1 << (2 * L))
    s = isqrt(t2.numerator // t2.denominator)
    if s * s * t2.denominator < t2.numerator:
        s += 1
    return s


def ceil_div(a, b):
    """ceil(a/b) for Python ints, b > 0."""
    return -((-a) // b)
