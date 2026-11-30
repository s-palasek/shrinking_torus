# post: float-free post-processing (paper §4 sec:post, §5 lem:perturbation, §7 sec:rot-computation)

Replaces step 6 of the earlier floating-point pipeline (not part of this package), for both tori. Every bound is an exact rational
(Python `int`/`Fraction`) or an Arb ball (python-flint). Floats appear only in the field
`float_crosscheck_nonrigorous`, which no bound uses.

FLINT 3.6.0 and python-flint 0.9.0 are required exactly: `postlib.flint_versions()` checks both at import and raises
otherwise, and both output JSONs record them under the key `flint_versions`, next to `code_sha256`. The soundness
guards are explicit `raise RuntimeError` statements, and the modules refuse to run under `python -O` or
`PYTHONOPTIMIZE`.

| file | role |
|---|---|
| `postlib.py` | library: exact reading of Ū, Wiener norms, Arb tables and grid products, quadrature, TW bound, lem:perturbation |
| `post.py` | command-line driver; writes the certificate JSON (same keys as the `step6_postprocessing.json` of the earlier pipeline, plus `r0_used` and `checks`) and the quantities JSON for the paper's displays |
| `run_post.slurm` | thin slurm wrapper around `post.py` (environment `CODE_DIR`, `PYTHON`) |
| `run_all.sh` | one-command rerun for both tori (submits two jobs) |
| `WORKLOG.md` | progress log |

## Rerun on a new existence certificate (one command)

```
PYTHON=/path/to/python D3_UBAR=ubar_T250.json ROT_UBAR=ubar_T500.json bash run_all.sh D3_RADII ROT_RADII OUTDIR
```

This submits two slurm jobs. Here `D3_RADII` and `ROT_RADII` are the existence certificates of the D3 torus and the
rotational torus, `D3_UBAR` and `ROT_UBAR` the approximate solutions, and `OUTDIR` is the output directory. `PYTHON`,
`D3_UBAR` and `ROT_UBAR` are required. A certificate is a JSON file with the keys `r_min` and `vartheta` and optionally
`ubar_sha256` (checked against Ū), or a pickle with the exact Fractions `rmin`, `vth`. Accepted number formats
(`postlib.parse_number`):

- a decimal string, read as the exact decimal it denotes;
- a rational string `"p/q"`;
- a C99 hex float string such as `"0x1.a7408c011a023p+3"`, read exactly;
- a list `[num, den]` of two integers or integer strings, e.g. `["81948870190792571", "10000000000000000000000000"]`
  (the format of `r_min_exact` written by the radii step of the package `existence`);
- a dict `{"num": .., "den": ..}`;
- a JSON integer.

The keys `r_min_exact`, `vartheta_exact`, `vartheta_hex` take precedence. A decimal `vartheta` is enclosed in
d(1 ∓ 2⁻⁵²). This covers both the exact decimal and the nearest binary64 number, which is how the earlier
floating-point step 5 defined ϑ.

r0 is the value of `r_min_exact` if present, and of `r_min` otherwise. For the D3 torus, `r_min_exact` is exactly the
published decimal `r_min`, at which p < 0 was verified. For the rotational torus, `r_min_exact` is the exact bisection
point of step 5, and p < 0 was verified both there and at the published decimal `r_min`, which is larger. The output
field `r0_used` records the key, the exact value `[num, den]`, an upper decimal, the radii certificate's checks at
r_min and a sentence stating which of these cases applies. The outputs are `{d3,rot}_step6_postprocessing.json`,
`{d3,rot}_post_quantities.json` and the slurm logs. Each job exits with status 0 only if every entry of `checks`
passes.

Direct use (any machine with FLINT 3.6.0 and python-flint 0.9.0):
```
python post.py --ubar ubar_T250.json --radii step5_radii_certificate.json --out s6.json --quantities q.json [--case d3|rot]
```
The options are `--grid Lx,Lt` (the default is the formula of the earlier floating-point step 6, evaluated in Arb: 4308,3422 for D3,
giving 719×1712 nodes, and 144,164 for rot, giving 25×83), `--nodes 2304,2048`, `--strip 1/20`, `--prec 128`,
`--threads N`, and the overrides `--r0`, `--vartheta`.

## Method (what is exact, what is Arb)
- Ū: coefficients and σ̄ are read from their hex strings as exact dyadic rationals (integer parsing).
- Wiener norms b0 = |X̄|₁, b1 = |X̄_x|₁, b2 = |X̄_t|₁, bxx = |X̄_xx|₁, bxt = |X̄_xt|₁ are exact rationals.
- Grid values: for nodes x_j = 2πj/L_x and t_k = 2πk/L_t, the tables cos(2πm/L) and sin(2πm/L) are Arb enclosures
  (`arb.cos_pi_fmpq` at the exact rational 2m/L). The components are products of Arb matrices
  X1 = T_cx A, X2 = T_sx diag(ε_p) A, X3 = T_cx B, X1_x = T_sx diag(−p) A, X2_x = T_cx diag(pε_p) A, X3_x = T_sx diag(−p) B,
  with A = C T_ctᵀ and B = D T_stᵀ, and C, D the exact coefficient matrices. Every entry is a ball containing the
  true value.
- Grid bound on the fundamental domain [0, π/3] × [0, π] (nodes j ≤ L_x/6, k ≤ L_t/2): we take the min of the
  lower bounds and the max of the upper bounds of |·|² over the nodes, then the square root in Arb. The Lipschitz
  remainder is (π/L_x)|X̄_xx|₁ + (π/L_t)|X̄_xt|₁ for |X̄_x|, and (π/L_x)|X̄_x|₁ + (π/L_t)|X̄_t|₁ for |X̄|, with π
  from `arb.pi()`.
- Quadrature: a trapezoidal rule with N_x × N_t = 2304 × 2048 nodes. The sum runs over the fundamental domain with
  orbit multiplicities (3 at j = 0, 384 and 6 otherwise) × (1 at k = 0, 1024 and 2 otherwise), and the integrand is
  evaluated in Arb from the ball grid values. Re W³ is extended as X1³ − 3X1X2².
- Quadrature error: 8π²M[(e^{aN_x} − 1)⁻¹ + (e^{aN_t} − 1)⁻¹] with a = 1/20. This is Trefethen–Weideman Thm 3.2
  (4πM/(e^{aN} − 1) per variable) combined through I − Q = (I_x − Q_x)I_t + Q_x(I_t − Q_t). We take
  M_E = e^{B0²/4}B1² and M_J = B0³M_E, with B_j = Σ |coef of ∂_x^j X̄| e^{a(p+n)} computed in Arb.
  The bound M_J uses |X1³ − 3X1X2²| ≤ (|X1| + |X2|)³ ≤ B0³. The earlier floating-point code used 4B0³.
- lem:perturbation is evaluated literally in Arb with exact inputs r0, σ̄, ϑ_lower, a0 = sup|X̄| and a1 = sup|X̄_x|,
  and δ = r0/ϑ_lower. E(U*) and J3(U*) are E(Ū) and J3(Ū) ∓ the two right-hand sides. Their endpoints are exact
  rationals. The enclosure of the earlier pipeline (integral ball divided by the σ ball) is also output, as `*_direct`, and the driver
  checks that it is consistent with the literal one. The interval c* = [(σ̄ + δ)^{-1/2}, (σ̄ − δ)^{-1/2}] is
  computed in Arb.
