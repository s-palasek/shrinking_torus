"""Float-free post-processing of an approximate solution Ubar = (sigma_bar, Xbar) (paper, Sections sec:post,
sec:geometry and sec:rot-computation).  Library module: no file paths, no I/O except what the caller passes in.

Arithmetic.  Every bound is computed either exactly (Python integers and fractions.Fraction, i.e. exact rationals) or
in Arb ball arithmetic (python-flint: arb, arb_mat).  No floating-point number enters any bound.  FLINT 3.6.0 and
python-flint 0.9.0 are required exactly (flint_versions() checks this at import; post.py records the result).  In particular:
  * the Fourier coefficients of Xbar and sigma_bar are read from their hex strings as exact dyadic rationals;
  * the cosine/sine tables are Arb enclosures of cos(pi q), sin(pi q) for exact rationals q (arb.cos_pi_fmpq);
  * the grid values of Xbar and Xbar_x are entries of exact-coefficient x Arb-table products (arb_mat), so every
    entry is a ball containing the true value;
  * the grid spacings h = 2 pi/L are Arb balls (pi enclosed by arb.pi());
  * Wiener norms are exact rationals; strip sums B_j, the Trefethen-Weideman term and all nonlinear functions
    (exp, sqrt) are evaluated in Arb;
  * final bounds are exact rationals (endpoints of Arb balls are exact dyadics), converted to decimal strings by
    exact directed rounding (decimal module, ROUND_FLOOR / ROUND_CEILING on exact integer quotients).

Basis of C_G (paper eq:ansatz; the same convention as the earlier floating-point pipeline):
  z-mode (p,n), p%3 != 0:  X1 = cos(px)cos(nt),  X2 = eps_p sin(px)cos(nt),  eps_p = +1 (p%3==1), -1 (p%3==2);
  w-mode (p,n), p%3 == 0, n >= 1:  X3 = cos(px)sin(nt).
Wiener norms |f|_1 are sums over the three Cartesian components of the absolute values of the coefficients.
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import decimal
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, fmpz, ctx

REQUIRED_FLINT, REQUIRED_PYTHON_FLINT = '3.6.0', '0.9.0'
def flint_versions():
    """the versions of FLINT and python-flint, which must be exactly REQUIRED_FLINT and REQUIRED_PYTHON_FLINT (raises otherwise)"""
    import flint
    v = dict(flint=str(flint.__FLINT_VERSION__), python_flint=str(flint.__version__))
    if v != dict(flint=REQUIRED_FLINT, python_flint=REQUIRED_PYTHON_FLINT):
        raise RuntimeError('FLINT %s and python-flint %s are required, found %r' % (REQUIRED_FLINT, REQUIRED_PYTHON_FLINT, v))
    return v
FLINT_VERSIONS = flint_versions()

# ------------------------------------------------------------------ exact conversions
def hex_to_fr(s):
    """exact rational value of a C99 hex float string such as '-0x1.4b806eae7e0ccp+0' (integer parsing only)."""
    s = s.strip().lower()
    sign = 1
    if s[0] in '+-':
        sign = -1 if s[0] == '-' else 1
        s = s[1:]
    if not (s.startswith('0x')):
        raise RuntimeError("check failed: s.startswith('0x'): %r" % (s,))
    s = s[2:]
    mant, _, ex = s.partition('p')
    e = int(ex) if ex else 0
    ip, _, fp = mant.partition('.')
    m = int((ip or '0') + fp, 16)
    e -= 4 * len(fp)
    return sign * (Fr(m) * (Fr(2) ** e))

def parse_number(s):
    """exact rational from a string: hex float ('0x..p..'), rational 'p/q', decimal ('1.25E-9'), [num, den] or
    {'num': .., 'den': ..} (integers or integer strings), int or Fraction.  Decimal strings
    are read as the exact decimal number they denote."""
    if isinstance(s, Fr):
        return s
    if isinstance(s, int):
        return Fr(s)
    if isinstance(s, dict):
        return Fr(int(s['num']), int(s['den']))
    if isinstance(s, (list, tuple)) and len(s) == 2:     # [num, den], as written by the radii step of the package existence
        return Fr(int(s[0]), int(s[1]))
    s = str(s).strip()
    if 'x' in s.lower():
        return hex_to_fr(s)
    return Fr(s)            # Fraction parses 'p/q' and decimal strings exactly

def arb_to_fr(x):
    """exact rational value of an exact Arb number (radius 0)."""
    if not (x.rad() == 0 and x.is_finite()):
        raise RuntimeError('check failed: x.rad() == 0 and x.is_finite(): %r' % (x,))
    m, e = x.mid().man_exp()
    m, e = int(m), int(e)
    return Fr(m) * Fr(2) ** e

def fr_to_arb(q):
    """Arb ball containing the rational q (exact when q is a dyadic with few enough bits)."""
    q = Fr(q)
    return arb(fmpq(q.numerator, q.denominator))

def lo(x):
    """exact rational lower endpoint of an Arb ball."""
    return arb_to_fr(x.lower())

def hi(x):
    """exact rational upper endpoint of an Arb ball."""
    return arb_to_fr(x.upper())

def _dec(fr, digits, rounding):
    fr = Fr(fr)
    c = decimal.Context(prec=digits, rounding=rounding, Emax=999999, Emin=-999999)
    return str(c.divide(decimal.Decimal(fr.numerator), decimal.Decimal(fr.denominator)))

def dec_up(fr, digits=17):
    """decimal string >= fr (exact directed rounding)."""
    return _dec(fr, digits, decimal.ROUND_CEILING)

def dec_down(fr, digits=17):
    """decimal string <= fr (exact directed rounding)."""
    return _dec(fr, digits, decimal.ROUND_FLOOR)

def interval(lo_fr, hi_fr, digits=17):
    """[lower, upper] decimal strings, rounded outward from exact rational endpoints."""
    if not (lo_fr <= hi_fr):
        raise RuntimeError('check failed: lo_fr <= hi_fr')
    return [dec_down(lo_fr, digits), dec_up(hi_fr, digits)]

def enclosure(x, digits=17):
    """[lower, upper] decimal strings of an Arb ball, rounded outward from its exact endpoints."""
    return interval(lo(x), hi(x), digits)

def fr_str(q):
    q = Fr(q)
    return '%d/%d' % (q.numerator, q.denominator)

# ------------------------------------------------------------------ approximate solution
class Ubar:
    """Ubar = (sigma_bar, Xbar) with exact dyadic coefficients.  d = JSON dict with keys sigma_bar_hex, z, w
    (lists [p, n, hex]) as written by step 1 of the earlier floating-point pipeline."""
    def __init__(self, d):
        self.sigma = hex_to_fr(d['sigma_bar_hex'])
        self.z = {(int(p), int(n)): hex_to_fr(h) for p, n, h in d['z']}
        self.w = {(int(p), int(n)): hex_to_fr(h) for p, n, h in d['w']}
        for (p, n) in self.z:
            if not (p % 3 != 0 and p >= 1 and n >= 0):
                raise RuntimeError('check failed: p % 3 != 0 and p >= 1 and n >= 0')
        for (p, n) in self.w:
            if not (p % 3 == 0 and p >= 0 and n >= 1):
                raise RuntimeError('check failed: p % 3 == 0 and p >= 0 and n >= 1')
        ks = list(self.z) + list(self.w)
        self.P = max(p for p, n in ks)
        self.N = max(n for p, n in ks)

    def wsum(self, fn):
        """exact Wiener-type sum  sum_z 2|c| fn(p,n) + sum_w |d| fn(p,n)."""
        return sum(2 * abs(v) * fn(p, n) for (p, n), v in self.z.items()) + \
            sum(abs(v) * fn(p, n) for (p, n), v in self.w.items())

    def wiener(self):
        """exact Wiener norms b0=|X|_1, b1=|X_x|_1, b2=|X_t|_1, bxx=|X_xx|_1, bxt=|X_xt|_1."""
        return dict(b0=self.wsum(lambda p, n: 1), b1=self.wsum(lambda p, n: p), b2=self.wsum(lambda p, n: n),
                    bxx=self.wsum(lambda p, n: p * p), bxt=self.wsum(lambda p, n: p * n))

# ------------------------------------------------------------------ grid values by Arb matrix products
def trig_table(L):
    """Arb enclosures of cos(2 pi m/L), sin(2 pi m/L), m = 0..L-1 (exact rational angles)."""
    c = []; s = []
    for m in range(L):
        q = fmpq(2 * m, L)
        c.append(arb.cos_pi_fmpq(q)); s.append(arb.sin_pi_fmpq(q))
    return c, s

def grid_values(U, Lx, Lt, nx, nt, deriv):
    """Arb matrices (nx x nt) enclosing the components of d^deriv Xbar/dx^deriv (deriv in {0,1}) at the nodes
    x_j = 2 pi j/Lx (j < nx), t_k = 2 pi k/Lt (k < nt).
    X1 = Tcx A, X2 = Tsx diag(eps) A, X3 = Tcx B, with A = C Tct^T, B = D Tst^T (C, D exact coefficient matrices);
    d/dx multiplies the p-th column of the x-table by -p sin / p cos, so
    X1x = Tsx diag(-p) A, X2x = Tcx diag(p eps) A, X3x = Tsx diag(-p) B."""
    P, N = U.P, U.N
    cx, sx = trig_table(Lx); ct, st = trig_table(Lt)
    zero = arb(0)
    Cl = [zero] * ((P + 1) * (N + 1)); Dl = [zero] * ((P + 1) * (N + 1))
    for (p, n), v in U.z.items():
        Cl[p * (N + 1) + n] = fr_to_arb(v)
    for (p, n), v in U.w.items():
        Dl[p * (N + 1) + n] = fr_to_arb(v)
    C = arb_mat(P + 1, N + 1, Cl); D = arb_mat(P + 1, N + 1, Dl)
    TctT = arb_mat(N + 1, nt, [ct[(n * k) % Lt] for n in range(N + 1) for k in range(nt)])
    TstT = arb_mat(N + 1, nt, [st[(n * k) % Lt] for n in range(N + 1) for k in range(nt)])
    A = C * TctT; B = D * TstT
    eps = [1 if p % 3 == 1 else -1 for p in range(P + 1)]
    def left(tab, f):
        return arb_mat(nx, P + 1, [tab[(p * j) % Lx] * f(p) for j in range(nx) for p in range(P + 1)])
    if deriv == 0:
        return [left(cx, lambda p: 1) * A, left(sx, lambda p: eps[p]) * A, left(cx, lambda p: 1) * B]
    return [left(sx, lambda p: -p) * A, left(cx, lambda p: p * eps[p]) * A, left(sx, lambda p: -p) * B]

def grid_extrema(V):
    """exact rationals (min over the grid of a lower bound of |V|^2, max over the grid of an upper bound of |V|^2)."""
    V1, V2, V3 = V
    nr, nc = V1.nrows(), V1.ncols()
    mn = None; mx = None
    for i in range(nr):
        for j in range(nc):
            a, b, c = V1[i, j], V2[i, j], V3[i, j]
            l1, l2, l3 = a.abs_lower(), b.abs_lower(), c.abs_lower()
            u1, u2, u3 = a.abs_upper(), b.abs_upper(), c.abs_upper()
            sl = (l1 * l1 + l2 * l2 + l3 * l3).lower()
            su = (u1 * u1 + u2 * u2 + u3 * u3).upper()
            if mn is None or sl < mn:
                mn = sl
            if mx is None or su > mx:
                mx = su
    return arb_to_fr(mn), arb_to_fr(mx)

def sqrt_lo(q):
    return lo(fr_to_arb(q).sqrt())

def sqrt_hi(q):
    return hi(fr_to_arb(q).sqrt())

def grid_size(bxx, bxt, marg=Fr(3, 20)):
    """the grid of step 6 of the earlier floating-point pipeline:  Lx = 6 ceil(2 pi bxx/(2 marg)/6),  Lt = 2 ceil(2 pi bxt/(2 marg)/2),
    computed in Arb (fails if the ceiling is not determined)."""
    pi = arb.pi()
    qx = pi * fr_to_arb(bxx) / fr_to_arb(6 * marg)
    qt = pi * fr_to_arb(bxt) / fr_to_arb(2 * marg)
    cx = qx.ceil().unique_fmpz(); ct = qt.ceil().unique_fmpz()
    if not (cx is not None and ct is not None):
        raise RuntimeError('grid size undetermined; pass it explicitly')
    return 6 * int(cx), 2 * int(ct)

def immersion_bounds(U, wn, Lx, Lt):
    """min|Xbar_x| lower bound, sup|Xbar| and sup|Xbar_x| upper bounds (exact rationals), on the fundamental domain
    [0, pi/3] x [0, pi] of G with nodes j = 0..Lx/6, k = 0..Lt/2.  Every point of the domain lies within h_x/2, h_t/2
    of a node (coordinatewise), so |f(p) - f(node)| <= (h_x/2) sup|f_x| + (h_t/2) sup|f_t| with sup <= Wiener norm:
      | |Xbar_x| |: Lipschitz constants |Xbar_xx|_1, |Xbar_xt|_1;   | |Xbar| |: |Xbar_x|_1, |Xbar_t|_1."""
    if not (Lx % 6 == 0 and Lt % 2 == 0):
        raise RuntimeError('check failed: Lx % 6 == 0 and Lt % 2 == 0')
    nx, nt = Lx // 6 + 1, Lt // 2 + 1
    pi = arb.pi()
    hx2, ht2 = pi / Lx, pi / Lt               # h/2 = pi/L
    lipXx = hi(hx2 * fr_to_arb(wn['bxx']) + ht2 * fr_to_arb(wn['bxt']))
    lipX = hi(hx2 * fr_to_arb(wn['b1']) + ht2 * fr_to_arb(wn['b2']))
    V1 = grid_values(U, Lx, Lt, nx, nt, 1)
    mn1, mx1 = grid_extrema(V1); del V1
    V0 = grid_values(U, Lx, Lt, nx, nt, 0)
    mn0, mx0 = grid_extrema(V0); del V0
    gmin = sqrt_lo(mn1); gmax1 = sqrt_hi(mx1); gmax0 = sqrt_hi(mx0)
    return dict(grid=[nx, nt], L=[Lx, Lt], min_grid_lower=gmin, max_grid_x_upper=gmax1, max_grid_upper=gmax0,
                lip_Xx=lipXx, lip_X=lipX, min_Xbar_x=gmin - lipXx, sup_Xbar_x=gmax1 + lipXx, sup_Xbar=gmax0 + lipX,
                hx=enclosure(2 * pi / Lx), ht=enclosure(2 * pi / Lt))

# ------------------------------------------------------------------ quadrature
def strip_sums(U, a):
    """B0 = sum_z 2|c| e^{a(p+n)} + sum_w |d| e^{a(p+n)},  B1 = same with an extra factor p (Arb balls).
    For |Im x| <= a, t real (or x real, |Im t| <= a):  |cos(pz)|, |sin(pz)| <= e^{p|Im z|}, hence
    |X1| + |X2| + |X3| <= B0 and |X1x| + |X2x| + |X3x| <= B1 on both strips."""
    ea = fr_to_arb(a).exp()
    K = U.P + U.N
    pw = [arb(1)]
    for _ in range(K):
        pw.append(pw[-1] * ea)
    B0 = arb(0); B1 = arb(0)
    for (p, n), v in U.z.items():
        t = fr_to_arb(2 * abs(v)) * pw[p + n]; B0 += t; B1 += p * t
    for (p, n), v in U.w.items():
        t = fr_to_arb(abs(v)) * pw[p + n]; B0 += t; B1 += p * t
    return B0, B1

def tw_factor(a, Nx, Nt):
    """8 pi^2 [ (e^{a Nx} - 1)^{-1} + (e^{a Nt} - 1)^{-1} ].  Trefethen-Weideman (SIAM Rev. 56 (2014)), Thm 3.2:
    |int_0^{2pi} u - (2pi/N) sum u(2 pi k/N)| <= 4 pi M/(e^{aN} - 1) for u 2pi-periodic, analytic and |u| <= M in
    |Im| < a.  In 2D: I - Q = (I_x - Q_x) I_t + Q_x (I_t - Q_t), and I_t, Q_x have total weight 2 pi."""
    A = fr_to_arb(a)
    return 8 * arb.pi() ** 2 * (1 / ((A * Nx).exp() - 1) + 1 / ((A * Nt).exp() - 1))

def quadrature(U, Nx, Nt, a):
    """trapezoidal sums of int_{T^2} e^{-|X|^2/4} |X_x|^2 (integral I_E) and of int Re(W^3) e^{-|X|^2/4}|X_x|^2
    (integral I_J, Re W^3 = X1^3 - 3 X1 X2^2) with Nx x Nt nodes, summed over the fundamental domain
    j = 0..Nx/6, k = 0..Nt/2 with orbit multiplicities (3 at j = 0, Nx/6, else 6) x (1 at k = 0, Nt/2, else 2).
    Returns Arb balls for the two integrals including the quadrature error, and the error data."""
    if not (Nx % 6 == 0 and Nt % 2 == 0):
        raise RuntimeError('check failed: Nx % 6 == 0 and Nt % 2 == 0')
    nx, nt = Nx // 6 + 1, Nt // 2 + 1
    wx = [3 if j in (0, nx - 1) else 6 for j in range(nx)]; wt = [1 if k in (0, nt - 1) else 2 for k in range(nt)]
    if not (sum(wx) == Nx and sum(wt) == Nt):
        raise RuntimeError('check failed: sum(wx) == Nx and sum(wt) == Nt')
    X = grid_values(U, Nx, Nt, nx, nt, 0); Y = grid_values(U, Nx, Nt, nx, nt, 1)
    SE = arb(0); SJ = arb(0)
    for j in range(nx):
        rE = arb(0); rJ = arb(0)
        for k in range(nt):
            x1, x2, x3 = X[0][j, k], X[1][j, k], X[2][j, k]
            y1, y2, y3 = Y[0][j, k], Y[1][j, k], Y[2][j, k]
            g = (y1 * y1 + y2 * y2 + y3 * y3) * (-(x1 * x1 + x2 * x2 + x3 * x3) / 4).exp() * wt[k]
            rE += g
            rJ += x1 * (x1 * x1 - 3 * x2 * x2) * g
        SE += rE * wx[j]; SJ += rJ * wx[j]
    del X, Y
    hh = (2 * arb.pi() / Nx) * (2 * arb.pi() / Nt)
    QE = SE * hh; QJ = SJ * hh
    B0, B1 = strip_sums(U, a)
    ME = hi((B0 * B0 / 4).exp() * B1 * B1)    # |e^{-X.X/4}| <= e^{|X.X|/4} <= e^{B0^2/4}, |X_x.X_x| <= B1^2
    MJ = hi(fr_to_arb(ME) * B0 ** 3)          # |X1^3 - 3 X1 X2^2| <= (|X1| + |X2|)^3 <= B0^3
    tw = tw_factor(a, Nx, Nt)
    errE = hi(tw * fr_to_arb(ME)); errJ = hi(tw * fr_to_arb(MJ))
    IE = QE + arb(0, 1) * fr_to_arb(errE)    # arb(0,1) = [-1, 1]
    IJ = QJ + arb(0, 1) * fr_to_arb(errJ)
    return dict(IE=IE, IJ=IJ, QE=QE, QJ=QJ, B0=B0, B1=B1, ME=ME, MJ=MJ, tw=tw, errE=errE, errJ=errJ,
                nodes=[Nx, Nt], fd_nodes=[nx, nt])

# ------------------------------------------------------------------ perturbation lemma (lem:perturbation)
def perturbation(sig, r0, vth_lo, a0, a1, E_bar, J_bar):
    """Evaluate Lemma lem:perturbation literally.  Inputs: sig = sigma_bar (exact), r0 (exact, >= certified r_min),
    vth_lo (exact lower bound of vartheta), a0 >= sup|Xbar|, a1 >= sup|Xbar_x| (exact), E_bar, J_bar Arb balls of
    E(Ubar), J3(Ubar).  delta = r0/vartheta <= r0/vth_lo.  Returns exact rational bounds and intervals."""
    delta = Fr(r0) / Fr(vth_lo)
    if not (0 < delta < sig):
        raise RuntimeError('check failed: 0 < delta < sig')
    S = fr_to_arb(sig); R = fr_to_arb(r0); Dl = fr_to_arb(delta); A0 = fr_to_arb(a0); A1 = fr_to_arb(a1)
    pi = arb.pi()
    kappa = (2 * A0 + R) * (A1 + R) ** 2 / 4 + 2 * A1 + R
    sm = S - Dl
    fac = Dl * S.sqrt() / (2 * sm * sm.sqrt())           # delta sigbar^{1/2} / (2 (sigbar-delta)^{3/2})
    Eabs = fr_to_arb(max(abs(lo(E_bar)), abs(hi(E_bar)))); Jabs = fr_to_arb(max(abs(lo(J_bar)), abs(hi(J_bar))))
    dE = hi(pi * kappa * R / sm.sqrt() + fac * Eabs)
    dJ = hi(4 * pi ** 2 * R / sm.sqrt() * (3 * (A0 + R) ** 2 * (A1 + R) ** 2 + A0 ** 3 * kappa) + fac * Jabs)
    dc = hi(Dl / (2 * sm * sm.sqrt()))                   # |sigma^{-1/2} - sigbar^{-1/2}| <= delta/(2(sigbar-delta)^{3/2})
    c_lo = lo((S + Dl).rsqrt()); c_hi = hi((S - Dl).rsqrt())
    return dict(delta=delta, kappa=hi(kappa), dE=dE, dJ=dJ, dc=dc,
                E_star=(lo(E_bar) - dE, hi(E_bar) + dE), J_star=(lo(J_bar) - dJ, hi(J_bar) + dJ),
                sigma_star=(sig - delta, sig + delta), c_star=(c_lo, c_hi),
                sigbar_rsqrt=S.rsqrt())
