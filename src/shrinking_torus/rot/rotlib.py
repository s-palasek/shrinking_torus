"""Library for the float-free certification of the rotationally symmetric torus (paper, Section sec:rot).

Every quantity returned by this module is an exact integer or rational number (Python int / Fraction, FLINT fmpz).
Floating point is never used for a bound.  The only floats are the binary64 inputs (sigma_bar, the coefficients of
Xbar, the matrix A_K, vartheta), which are converted exactly (hex strings by integer parsing, checked against
float.fromhex; float -> Fraction is exact).

Conventions (as in the earlier floating-point pipeline, not part of this package, and the paper, Section sec:functional):
  rotational index set I_rot:  ('z', 1, n), n >= 0   <->  e_i = (cos x cos nt, sin x cos nt, 0),  |e_i|_1 = 2,
                               ('w', 0, n), n >= 1   <->  e_i = (0, 0, sin nt),                   |e_i|_1 = 1,
  theta_i = (p^2 + sigma_bar n^2)^(1/2),  omega_i = |e_i|_1 theta_i,  omega_sigma = vartheta.
  Unknown/residual layout: [z-modes sorted by n, w-modes sorted by n, sigma / eta].
Since sigma_bar is a binary64 number in [1, 2), sigma_bar = s / 2^52 with an integer s, theta_i^2 = T_i / 2^52 with the
integer T_i = p^2 2^52 + s n^2, and theta_i = sqrt(T_i) / 2^26.  All theta comparisons are exact integer comparisons,
and the bounds of theta, 1/theta, tau = sigma_bar^(-1/2) and sigma_bar^(1/2) are dyadic rationals obtained from
the integer square root (math.isqrt).
FLINT 3.6.0 and python-flint 0.9.0 are required exactly: flint_versions() checks this at import and its result is
recorded as flint_versions in every step JSON (through provenance).
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import hashlib, json, os, glob, math, decimal
from fractions import Fraction
import numpy as np
import exactlib as ex

REQUIRED_FLINT, REQUIRED_PYTHON_FLINT = '3.6.0', '0.9.0'
def flint_versions():
    """the versions of FLINT and python-flint, which must be exactly REQUIRED_FLINT and REQUIRED_PYTHON_FLINT (raises otherwise)"""
    import flint
    v = dict(flint=str(flint.__FLINT_VERSION__), python_flint=str(flint.__version__))
    if v != dict(flint=REQUIRED_FLINT, python_flint=REQUIRED_PYTHON_FLINT):
        raise RuntimeError('FLINT %s and python-flint %s are required, found %r' % (REQUIRED_FLINT, REQUIRED_PYTHON_FLINT, v))
    return v
FLINT_VERSIONS = flint_versions()

PREC_BITS = 80          # dyadic bounds of theta, 1/theta, tau, sqrt(sigma) have absolute accuracy ~ 2^-(26+80)

# ----------------------------------------------------------------------------------------------------- input
def hex_to_fraction(h):
    """exact rational value of a C99 hex float string such as '-0x1.4b806eae7e0ccp+0' (integer parsing only)."""
    t = h.strip().lower(); sign = 1
    if t[0] in '+-':
        sign = -1 if t[0] == '-' else 1; t = t[1:]
    if not (t.startswith('0x')):
        raise RuntimeError("check failed: t.startswith('0x'): %r" % (h,))
    mant, _, ex = t[2:].partition('p')
    ip, _, fp = mant.partition('.')
    m = int((ip or '0') + fp, 16); e = (int(ex) if ex else 0) - 4 * len(fp)
    return sign * (Fraction(m) * Fraction(2) ** e)

def read_hex(h):
    """exact value of a hex float string; the binary64 reading float.fromhex is asserted to give the same rational."""
    v = hex_to_fraction(h)
    if not (Fraction(float.fromhex(h)) == v):
        raise RuntimeError('check failed: Fraction(float.fromhex(h)) == v: %r' % (h,))
    return v

def load_ubar(path):
    """Ubar_rot from its JSON (float.hex strings, read exactly).  Returns dict with sig (Fraction), s, E (sig = s/2^E),
    Theta, zc {(1,n): Fraction}, wc {(0,n): Fraction}."""
    U = json.load(open(path))
    sig = read_hex(U['sigma_bar_hex'])
    D = sig.denominator; E = D.bit_length() - 1
    if not (D == 1 << E):
        raise RuntimeError('check failed: D == 1 << E')
    if E % 2: E += 1                     # make the denominator an even power of two
    s = sig.numerator << (E - (D.bit_length() - 1))
    if not (Fraction(s, 1 << E) == sig):
        raise RuntimeError('check failed: Fraction(s, 1 << E) == sig')
    zc = {(int(p), int(n)): read_hex(h) for p, n, h in U['z']}
    wc = {(int(p), int(n)): read_hex(h) for p, n, h in U['w']}
    return dict(raw=U, sig=sig, s=s, E=E, Theta=int(U['Theta']), zc=zc, wc=wc)

class Geo:
    """Exact theta arithmetic for sigma_bar = s / 2^E (E even)."""
    def __init__(self, s, E, k=PREC_BITS):
        self.s, self.E, self.h, self.k = s, E, E // 2, k
    def T(self, p, n):                   # theta^2 * 2^E, an integer
        return p * p * (1 << self.E) + self.s * n * n
    def theta2(self, p, n):
        return Fraction(self.T(p, n), 1 << self.E)
    def theta_le(self, p, n, R):         # theta <= R (R rational), exact
        return Fraction(self.T(p, n), 1 << self.E) <= Fraction(R) ** 2
    def _isq(self, p, n):
        T = self.T(p, n); r = math.isqrt(T << (2 * self.k))
        return r, (r * r == (T << (2 * self.k)))
    def theta_lo(self, p, n):            # dyadic, <= theta
        r, _ = self._isq(p, n); return Fraction(r, 1 << (self.h + self.k))
    def theta_hi(self, p, n):            # dyadic, >= theta
        r, exact = self._isq(p, n); return Fraction(r + (0 if exact else 1), 1 << (self.h + self.k))
    def inv_theta_hi(self, p, n, L=None):    # dyadic, >= 1/theta
        L = 2 * self.k if L is None else L
        r, _ = self._isq(p, n)          # theta >= r / 2^(h+k)
        num = 1 << (self.h + self.k + L)
        return Fraction(-(-num // r), 1 << L)
    def tau_hi(self):                    # dyadic, >= sigma^(-1/2); verified tau^2 sigma >= 1
        r = math.isqrt(self.s << (2 * self.k))           # sqrt(s) >= r / 2^k ; sqrt(sigma) = sqrt(s)/2^h
        L = 2 * self.k
        t = Fraction(-(-(1 << (self.h + self.k + L)) // r), 1 << L)
        if not (t * t * Fraction(self.s, 1 << self.E) >= 1):
            raise RuntimeError('check failed: t * t * Fraction(self.s, 1 << self.E) >= 1')
        return t
    def sqrt_sigma_hi(self):
        r = math.isqrt(self.s << (2 * self.k))
        q = Fraction(r + 1, 1 << (self.h + self.k))
        if not (q * q >= Fraction(self.s, 1 << self.E)):
            raise RuntimeError('check failed: q * q >= Fraction(self.s, 1 << self.E)')
        return q

def rot_indices(geo, hi, lo=None):
    """keys ('z',1,n) and ('w',0,n) of I_rot with lo < theta <= hi (exact), z first, each sorted by n."""
    hi = Fraction(hi); lo = None if lo is None else Fraction(lo)
    nmax = int(hi) + 3
    z = [('z', 1, n) for n in range(0, nmax + 1) if geo.theta_le(1, n, hi) and (lo is None or not geo.theta_le(1, n, lo))]
    w = [('w', 0, n) for n in range(1, nmax + 1) if geo.theta_le(0, n, hi) and (lo is None or not geo.theta_le(0, n, lo))]
    if not (not geo.theta_le(1, nmax, hi) and not geo.theta_le(0, nmax, hi)):
        raise RuntimeError('check failed: not geo.theta_le(1, nmax, hi) and not geo.theta_le(0, nmax, hi)')
    return z + w

def e1(key):
    return 2 if key[0] == 'z' else 1

# ----------------------------------------------------------------------------------------------------- fields
PAR = [(0, 0), (1, 0), (0, 1)]           # parities of X1 (cos,cos), X2 (sin,cos), X3 (cos,sin)

def xbar_fields(ub):
    """exact EF fields X (3 components) of Xbar_rot (same construction as step 2 of the earlier floating-point pipeline)."""
    zc, wc = ub['zc'], ub['wc']
    SA = max([v.denominator.bit_length() - 1 for v in list(zc.values()) + list(wc.values())] + [0])
    Mx = 1; Nx = max(n for p, n in list(zc) + list(wc))
    A = [np.zeros((Mx + 1, Nx + 1), dtype=object) for _ in range(3)]
    for a in A: a[:] = 0
    for (p, n), v in zc.items():
        if not (p == 1):
            raise RuntimeError('check failed: p == 1')
        iv = v * (1 << SA)
        if not (iv.denominator == 1):
            raise RuntimeError('check failed: iv.denominator == 1')
        A[0][p, n] = int(iv); A[1][p, n] = int(iv)          # eps_1 = +1
    for (p, n), v in wc.items():
        if not (p == 0 and n >= 1):
            raise RuntimeError('check failed: p == 0 and n >= 1')
        iv = v * (1 << SA)
        if not (iv.denominator == 1):
            raise RuntimeError('check failed: iv.denominator == 1')
        A[2][p, n] = int(iv)
    return [ex.from_coef(A[k], *PAR[k], SA) for k in range(3)], SA

def is_zero(f):
    return not any(int(v) != 0 for v in f.G.ravel())

def multipliers(X, Xx, Xt, sig):
    """exact multiplier fields M_dk^{ab} of (eq:M), same construction as step 2 of the earlier floating-point
    pipeline (not part of this package).
    Returns dict (dk, a, b) -> EF, plus the scalars Aa = X.X_x, Bb = X.X_t, Cc = |X_x|^2, Dd = |X_t|^2."""
    Aa = ex.lin(*[(1, ex.mul(X[l], Xx[l])) for l in range(3)])
    Bb = ex.lin(*[(1, ex.mul(X[l], Xt[l])) for l in range(3)])
    Cc = ex.lin(*[(1, ex.mul(Xx[l], Xx[l])) for l in range(3)])
    Dd = ex.lin(*[(1, ex.mul(Xt[l], Xt[l])) for l in range(3)])
    Pxx = {}; Ptt = {}; Qx = {}; Qt = {}
    for a in range(3):
        for b in range(3):
            if a <= b:
                Pxx[a, b] = ex.mul(Xx[a], Xx[b]); Ptt[a, b] = ex.mul(Xt[a], Xt[b])
            Qx[a, b] = ex.mul(Xx[a], X[b]); Qt[a, b] = ex.mul(Xt[a], X[b])
    P2 = lambda D, a, b: D[(min(a, b), max(a, b))]
    M = {}
    for a in range(3):
        for b in range(3):
            t0 = [(Fraction(1, 2), P2(Pxx, a, b)), (sig / 2, P2(Ptt, a, b))]
            if a == b: t0 += [(Fraction(-1, 4), Cc), (-sig / 4, Dd)]
            M[0, a, b] = ex.lin(*t0)
            t1 = [(Fraction(1, 2), Qx[a, b]), (Fraction(-1, 2), Qx[b, a])]
            if a == b: t1 += [(Fraction(1, 2), Aa)]
            M[1, a, b] = ex.lin(*t1)
            t2 = [(sig / 2, Qt[a, b]), (-sig / 2, Qt[b, a])]
            if a == b: t2 += [(sig / 2, Bb)]
            M[2, a, b] = ex.lin(*t2)
    # parity of every nonzero multiplier: component parity of a xor parity of the trial factor d^dk e_b
    for (dk, a, b), f in M.items():
        if not is_zero(f):
            trial = (PAR[b][0] ^ (dk == 1), PAR[b][1] ^ (dk == 2))
            if not ((f.ss, f.st) == (PAR[a][0] ^ trial[0], PAR[a][1] ^ trial[1])):
                raise RuntimeError('check failed: (f.ss, f.st) == (PAR[a][0] ^ trial[0], PAR[a][1] ^ trial[1]): %r' % ((dk, a, b),))
            if not (ex.check_symmetric(f)):
                raise RuntimeError('check failed: ex.check_symmetric(f)')
    return M, dict(Aa=Aa, Bb=Bb, Cc=Cc, Dd=Dd)

def mul_sparse(f, g):
    """exact product of EF fields, identical to exactlib.mul(f, g) (no crop), computed as a sum of shifted copies of
    f.G over the nonzero entries of g.G (efficient when g is a monomial)."""
    Mx, Nx = f.Mx + g.Mx, f.Nx + g.Nx
    G = np.zeros((2 * Mx + 1, 2 * Nx + 1), dtype=object); G[:] = 0
    hm, hn = f.G.shape
    us, vs = np.nonzero(g.G != 0)
    for u, v in zip(us.tolist(), vs.tolist()):
        G[u:u + hm, v:v + hn] += int(g.G[u, v]) * f.G
    if (f.ss & g.ss) ^ (f.st & g.st):
        G = -G
    return ex.EF(G, f.ss ^ g.ss, f.st ^ g.st, f.S + g.S)

def basis_field(key):
    """exact EF components (None for a zero component) of e_i."""
    t, p, n = key
    if t == 'z':
        A0 = np.zeros((2, n + 1), dtype=object); A0[:] = 0; A0[1, n] = 1
        return [ex.from_coef(A0, 0, 0, 0), ex.from_coef(A0.copy(), 1, 0, 0), None]
    A2 = np.zeros((1, n + 1), dtype=object); A2[:] = 0; A2[0, n] = 1
    return [None, None, ex.from_coef(A2, 0, 1, 0)]

def apply_D(M, key):
    """exact field D e_i = M_0 e_i + M_1 (e_i)_x + M_2 (e_i)_t (3 EF components, None if zero)."""
    e = basis_field(key)
    de = {0: e, 1: [None if c is None else ex.dx(c) for c in e], 2: [None if c is None else ex.dt(c) for c in e]}
    out = []
    for a in range(3):
        terms = []
        for dk in range(3):
            for b in range(3):
                c = de[dk][b]; m = M[dk, a, b]
                if c is None or is_zero(c) or is_zero(m):
                    continue
                terms.append((1, mul_sparse(m, c)))
        out.append(ex.lin(*terms) if terms else None)
    return out

def rot_field_ok(F):
    """exact test whether the field F (3 EF components, None = 0) lies in C_rot: components 1, 2 supported on the
    x-frequencies +-1, component 3 on 0; component 2 equals component 1 on p = 1 (X2 = sin x cos nt part with eps = +1);
    parity symmetry of each component.  Returns True if all of these hold and False otherwise."""
    for k, mm in ((0, 1), (1, 1), (2, 0)):
        f = F[k]
        if f is None: continue
        if not ex.check_symmetric(f):
            return False
        if not ((f.ss, f.st) == PAR[k]):
            return False
        for i in range(f.G.shape[0]):
            if abs(i - f.Mx) != mm:
                if not all(int(v) == 0 for v in f.G[i]):
                    return False
    f0, f1 = F[0], F[1]
    if f0 is None or f1 is None:
        if not ((f0 is None or is_zero(f0)) and (f1 is None or is_zero(f1))):
            return False
    else:
        r0 = f0.G[f0.Mx + 1]; r1 = f1.G[f1.Mx + 1]
        L = max(len(r0), len(r1)); c0, c1 = (len(r0) - 1) // 2, (len(r1) - 1) // 2
        for n in range(-(L // 2), L // 2 + 1):
            a = int(r0[c0 + n]) if abs(n) <= c0 else 0
            b = int(r1[c1 + n]) if abs(n) <= c1 else 0
            if not (a * (1 << f1.S) == b * (1 << f0.S)):
                return False
    return True

def check_rot_field(F):
    """the test rot_field_ok(F); returns True if F lies in C_rot and raises RuntimeError otherwise."""
    ok = rot_field_ok(F)
    if not ok:
        raise RuntimeError('field not in C_rot')
    return ok

def rot_coefficients(F):
    """coefficients of F in the basis e_i of C_rot (F must lie in C_rot, see check_rot_field).
    Returns (S, {('z',1,n): int}, {('w',0,n): int}) with coefficient = int / 2^S, nonzero entries only.
    W-mode: coefficient of cos x cos nt in component 1 = 4 G[1,n] / (d 2^S), d = 2 (n = 0) or 1;
    X3-mode: coefficient of sin nt in component 3 = 4 G[0,n] / (2 2^S)."""
    S = max(f.S for f in F if f is not None)
    out = {}
    f = F[0]
    if f is not None:
        sh = S - f.S; row = f.G[f.Mx + 1]
        for n in range(0, f.Nx + 1):
            g = int(row[f.Nx + n])
            if g: out[('z', 1, n)] = (g * (2 if n == 0 else 4)) << sh
    f = F[2]
    if f is not None:
        sh = S - f.S; row = f.G[f.Mx]
        for n in range(1, f.Nx + 1):
            g = int(row[f.Nx + n])
            if g: out[('w', 0, n)] = (2 * g) << sh
    return S, out

def wiener_tail_exact(f, geo, rho):
    """exact sum of |fhat_l| over the frequencies l with theta_l > rho (rho an integer): m^2 2^E + s n^2 > rho^2 2^E."""
    G = f.G; tot = 0; R = rho * rho * (1 << geo.E)
    for i in range(G.shape[0]):
        m = i - f.Mx
        for j in range(G.shape[1]):
            v = int(G[i, j])
            if v:
                n = j - f.Nx
                if m * m * (1 << geo.E) + geo.s * n * n > R:
                    tot += abs(v)
    return Fraction(tot, 1 << f.S)

# ----------------------------------------------------------------------------------------------------- output
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b''):
            h.update(chunk)
    return h.hexdigest()

CODE_DIR = os.path.dirname(os.path.abspath(__file__))

def code_sha256():
    names = sorted(os.path.basename(f) for f in glob.glob(os.path.join(CODE_DIR, '*.py')))
    names += sorted(os.path.basename(f) for f in glob.glob(os.path.join(CODE_DIR, '*.sh')))
    names += sorted(os.path.basename(f) for f in glob.glob(os.path.join(CODE_DIR, '*.slurm')))
    return {f: sha256_file(os.path.join(CODE_DIR, f)) for f in names}

def records(paths):
    return {os.path.basename(p): dict(path=os.path.abspath(p), sha256=sha256_file(p), bytes=os.path.getsize(p)) for p in paths}

def provenance(inputs):
    return dict(input_files=records(inputs), code_sha256=code_sha256(), flint_versions=flint_versions())

PROVENANCE_README = (" Provenance: input_files gives path, sha256 and size of every file this step read; output_files the same for the "
                     "binary files it wrote before this JSON; code_sha256 the sha256 of every code file (*.py, *.sh, *.slurm) of the package rot at run time; "
                     "flint_versions the versions of FLINT and python-flint, which are required to be exactly 3.6.0 and 0.9.0 (checked at import). "
                     "checks: list of {name, paper_ref (LaTeX label), statement, value (outward-rounded decimal), pass}.")

def dec_up(fr, digits=17):
    fr = Fraction(fr)
    ctx = decimal.Context(prec=digits, rounding=decimal.ROUND_CEILING)
    return str(ctx.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))

def dec_down(fr, digits=17):
    fr = Fraction(fr)
    ctx = decimal.Context(prec=digits, rounding=decimal.ROUND_FLOOR)
    return str(ctx.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))

def frac_str(fr):
    fr = Fraction(fr); return '%d/%d' % (fr.numerator, fr.denominator)

def check(name, paper_ref, statement, value, ok):
    return dict(name=name, paper_ref=paper_ref, statement=statement, value=value, **{'pass': bool(ok)})
