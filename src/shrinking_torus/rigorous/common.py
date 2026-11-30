"""Common definitions for the rigorous Plan A computation (notes/conformal_formulation.md, Sections 2.2, 4).

Reduced basis of C_G (Section 2.2/4.1), in the frequency variables p = |3m+1| (W-modes) and p = 3m (X3-modes):
  z-mode (p,n), p%3 != 0, p>=1, n>=0:  X1 = cos(px)cos(nt),  X2 = eps_p sin(px)cos(nt),  eps_p = +1 (p%3==1), -1 (p%3==2)
  w-mode (p,n), p%3 == 0, p>=0, n>=1:  X3 = cos(px)sin(nt)
  |e_z|_1 = 2, |e_w|_1 = 1, ||e||_theta = |e|_1 * theta(p,n), theta = (p^2 + sigma_bar n^2)^(1/2).
Unknown vector layout:  [z-modes..., w-modes..., sigma];  residual layout: [N on z-modes..., N on w-modes..., eta].
Index lists are sorted by (p, n).

Floating-point error model (used for every float64 enclosure; see notes/cap_report.md):
  IEEE-754 binary64, any rounding mode: fl(a op b) = (a op b)(1+d) + e, |d| <= U, |e| <= ETA (e only for
  multiplication/division, under gradual underflow), U = 2^-52 (covers directed rounding as well as nearest).
  Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., Sec. 2.2-2.3 (model (2.4) and (2.8)), Lemma 3.1, Sec. 3.1-3.5.
  For a sum of n nonnegative terms, each a product of <= k nonnegative floats, computed in ANY order (recursive,
  pairwise, blocked BLAS, with or without FMA):  exact <= computed * (1 + gamma(n+k)) + (n*k) * ETA * (1+gamma).
  We use n + k <= NMAX = 2^22 and the single inflation factor INFL = 1 + 2^-28 >= 1 + gamma(NMAX)/(1-gamma(NMAX)),
  and the absolute slack ABS = 2^-900 (>> NMAX^2 * ETA).
"""
import hashlib, json, os, glob
from fractions import Fraction
import numpy as np

U = 2.0 ** -52
ETA = 2.0 ** -1074
def gamma(k):
    return k * U / (1 - k * U)
NMAX = 2 ** 22
INFL = 1.0 + 2.0 ** -28
assert gamma(NMAX) / (1 - gamma(NMAX)) < 2.0 ** -28 * 0.99
ABS = 2.0 ** -900

def up(x):
    """float upper bound of a nonnegative float sum computed with <= NMAX terms (see module docstring)."""
    return float(x) * INFL + ABS

def frac_up(fr):
    """smallest float >= Fraction fr (correctly rounded division + one-ulp safety)."""
    f = fr.numerator / fr.denominator          # CPython: correctly rounded
    while Fraction(f) < fr:
        f = np.nextafter(f, np.inf)
    return float(f)

def frac_down(fr):
    f = fr.numerator / fr.denominator
    while Fraction(f) > fr:
        f = np.nextafter(f, -np.inf)
    return float(f)

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()

CODE_DIR = os.path.dirname(os.path.abspath(__file__))

def code_sha256():
    """sha256 of every code file of cap/rigorous (all *.py and run.slurm), read at run time."""
    names = sorted(os.path.basename(f) for f in glob.glob(os.path.join(CODE_DIR, '*.py'))) + ['run.slurm']
    return {f: sha256_file(os.path.join(CODE_DIR, f)) for f in names}

def file_record(path):
    return dict(path=os.path.abspath(path), sha256=sha256_file(path), bytes=os.path.getsize(path))

PROVENANCE_README = (" Provenance: input_files gives path, sha256 and size of every file this step read; output_files the same for "
                     "the binary files it wrote before this JSON; code_sha256 the sha256 of every code file in cap/rigorous at run time.")

def records(paths):
    """file records keyed by basename."""
    return {os.path.basename(p): file_record(p) for p in paths}

def provenance(inputs):
    """input-file records (keyed by basename) and code hashes, for the result JSON of a step."""
    return dict(input_files=records(inputs), code_sha256=code_sha256())

def dec(fr, digits=20):
    """decimal string of a Fraction or float (exact for floats via repr of Fraction is long; use digits)."""
    import mpmath as mp
    mp.mp.dps = digits + 10
    fr = Fraction(fr)
    return mp.nstr(mp.mpf(fr.numerator) / fr.denominator, digits)

def dec_up(fr, digits=17):
    """decimal string >= fr (outward rounding)."""
    import decimal
    fr = Fraction(fr)
    decimal.getcontext().prec = digits
    decimal.getcontext().rounding = decimal.ROUND_CEILING
    return str(decimal.Decimal(fr.numerator) / decimal.Decimal(fr.denominator))

def dec_down(fr, digits=17):
    import decimal
    fr = Fraction(fr)
    decimal.getcontext().prec = digits
    decimal.getcontext().rounding = decimal.ROUND_FLOOR
    return str(decimal.Decimal(fr.numerator) / decimal.Decimal(fr.denominator))

class ThetaSet:
    """Reduced indices with lo < theta <= hi, theta^2 = p^2 + sig * n^2, sig a Fraction (exact comparisons).
    lo=None means no lower bound."""
    def __init__(self, sig, hi, lo=None):
        sig = Fraction(sig); hi2 = Fraction(hi) ** 2; lo2 = None if lo is None else Fraction(lo) ** 2
        self.sig = sig
        Pmax = int(hi) + 1
        z = []; w = []
        for p in range(0, Pmax + 1):
            for n in range(0, int((hi2 / sig) ** 0.5) + 3):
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
        self.eps = np.where(self.zp % 3 == 1, 1.0, -1.0)
        self.M = int(max(self.zp.max() if self.nz else 0, self.wp.max() if self.nw else 0))
        self.N = int(max(self.zn.max() if self.nz else 0, self.wn.max() if self.nw else 0))
    @property
    def nX(self):
        return self.nz + self.nw
    def p_all(self):
        return np.concatenate([self.zp, self.wp])
    def n_all(self):
        return np.concatenate([self.zn, self.wn])
    def e1(self):
        return np.concatenate([2.0 * np.ones(self.nz), np.ones(self.nw)])
    def keys(self):
        return [('z', int(p), int(n)) for p, n in zip(self.zp, self.zn)] + [('w', int(p), int(n)) for p, n in zip(self.wp, self.wn)]

def theta_bounds(p, n, sig_float):
    """float lower/upper bounds of theta = sqrt(p^2 + sig n^2) for integer arrays p, n (|p|,|n| < 2^20) and float sig:
    t2 = fl(p*p + fl(sig*n*n)) has relative error <= 2U(1+U) (p*p, n*n exact); sqrt correctly rounded (IEEE) adds U;
    total relative error < 4U, so multiplying by (1 -+ 8U) and rounding (another U) is safe."""
    p = np.asarray(p, dtype=np.float64); n = np.asarray(n, dtype=np.float64)
    t = np.sqrt(p * p + sig_float * (n * n))
    return t * (1 - 8 * U), t * (1 + 8 * U)
