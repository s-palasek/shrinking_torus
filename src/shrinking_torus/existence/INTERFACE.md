# Interface between the multiplier grid / integer kernel / Z1 (prep_as.py, kernel_int.py, z1_*.py) and DF_K / Z0 / alpha / Y0 (exdf.py, ex_*.py)

All arithmetic below is exact integer arithmetic; no floating point enters any bound.

## 1. Files

`prep_as.py ubar_T250.json <prefix> [G] [--rho0 R]` writes the following files (in the published run, from Ū with sha256
`2d18bb2e…04f5`; `z1prep_As.npz` has sha256 37bb380d…9ffa; the arrays are those of the refereed run, whose file had sha256
f69209fe…8743 and differed only in the embedded readme string).

| file | content |
|---|---|
| `<prefix>_As.npz` | `As_hi`, `As_lo` (int64), `As_E` (int8), shape (27, PB+1, NB+1) = (27, 501, NB+1); scalars `G`, `PB`, `NB`, `hi_max`, `lo_max`; `tmeta`; `readme` |
| `<prefix>_exact.pkl` | exact rationals: `As_num[t]` (object arrays of Python ints) with `As_S[t]` (As = As_num/2^As_S), `Mnorm`, `mtail`, `eta`, `mD`, `sig`, `R3_keys` + `N2red` (N2(X̄) on θ ≤ 3Θ), `K_keys` + `G2K` (X̄_tt − N2(X̄) on K), `deta` + `deta_sigma` (the η-row of DF, closed form, as in step2) |
| `<prefix>_prep.json` | readme, G, norms, checks, provenance |

Multiplier index t = (k*3 + l)*3 + dk (k = row component, l = column component, dk = 0, 1, 2 for M0, M1∂x, M2∂t), exactly as in
the earlier floating-point pipeline.

## 2. Grid and error per coefficient

Values of the published run: **G = 40**, PB = 500, NB = 464, max|As| = 1.82314, max|As_hi| = 2004566044121 (< 2^41), max|As_lo| ≤ 2^39,
2 737 512 inexact coefficients (As_E = 1). Exact denominators: As_S[t] ∈ {255, 306, 307}.
Files: `z1prep_As.npz` (sha256 37bb380d5f61679049cc0c86d481d9c91da480c87be5575064224246e60d9ffa),
`z1prep_exact.pkl` (sha256 6d81fd12ca9a98ea457a9907a28c460f8740f36bad2fd1f711ef7055fb8f5cee).

As[t,P,Q] (exact dyadic) satisfies, with A2 = As_hi·2^G + As_lo,

    |As − A2·2^(−2G)| ≤ As_E·2^(−2G−1),      −2^(G−1) ≤ As_lo < 2^(G−1),

and `prep_as.py` guarantees 48·16·512·(max|As_hi| + 1) ≤ 2^61 (re-checked by `kernel_int.load_grid`, which raises otherwise).

## 3. Entries of 𝒟 (kernel_int.py)

    import kernel_int as ki
    grid = ki.load_grid('<prefix>_As.npz')         # dict: Ahi, Alo, AE (int64 copies), G, PB, NB, hi_max, lo_max
    Dhi, Dlo, W = ki.dense_block_int(rt, rp, rn, ct, cp, cn, grid)   # int64 arrays, shape (len(rows), len(cols)); numba-parallel over columns

Rows (rt, rp, rn) and columns (ct, cp, cn) are int64 arrays: type 0 = W-mode (p%3≠0, n≥0), type 1 = X3-mode (p%3=0, n≥1),
(p, n) the frequency variables of `z1_lib.ThetaSetExact` (p = |3m+1| resp. 3m). Column frequencies must satisfy max(p, n) ≤ 512 (checked).
𝒟_{i'i} is the coefficient of e_{i'} in 𝒟e_i, 𝒟ξ = M0ξ + M1ξ_x + M2ξ_t (eq:DF, eq:M); so DF_K = −𝒟_KK − diag(θ_i²) on the block.

**Exact error statement** (for every entry):

    | 𝒟_{i'i} − (Dhi·2^G + Dlo)·2^(−2G−4) |  ≤  W·2^(−2G−5),

with |Dhi| ≤ 2^61, |Dlo| < 2^59, 0 ≤ W < 2^19 (so W·2^(−2G−5) < 2^(−2G+14) = 2^−66 for G = 40).
The reason: 16·rf·cf·df·w·x = rf·cf·df·(4w)(4x) is an integer c with |c| ≤ 16·max(1, p_i, n_i)_column, and every entry has ≤ 48 terms;
Dhi = Σ c·As_hi, Dlo = Σ c·As_lo, W = Σ |c|·As_E.

**Single-limb rounding** (if a single int64 per entry is wanted):

    Dr = ki.round_grid(Dhi, Dlo, W, G, F)    # Dr = round((Dhi 2^G + Dlo)/2^s), s = 2G+4−F, requires G ≤ s ≤ 61
    # then |𝒟_{i'i} − Dr·2^(−F)| ≤ 2^(−F)   (exact; checked max W ≤ 2^(s−1))

e.g. F = G+4 gives grid 2^−(G+4), |Dr| ≤ 2^61 + 1.

Memory: dense_block_int returns three int64 arrays; for the full 45812² block call it on column slices.
Speed: about 10^7 entries per core-second.

**Error matrix for Z0** (used by exdf.py): entrywise E_{i'i} = W_{i'i}·2^(−2G−5) = W_{i'i}·2^(−85) (G = 40), i.e.
𝒟_true ∈ [D_int·2^(−84) − E, D_int·2^(−84) + E] with D_int = Dhi·2^40 + Dlo (exact integer, up to ~2^101, so combine in Python
ints / FLINT or use round_grid). Signature (kernel_int.py):

    dense_block_int(rt, rp, rn, ct, cp, cn, grid) -> (Dhi, Dlo, W)
    round_grid(Dhi, Dlo, W, G, F) -> Dr

**Verification** (test_kernel_int.py on the published grid, all_ok = True): (a) the grid against the exact
numerators for all 6.3·10^6 coefficients; (b) As_num/2^S against an independent exact recomputation of the 27 multipliers from Ū;
(c) 16 columns (n = 0, p ≡ 1 and 2 mod 3, X3 columns with p = 0 and p > 0, K boundary θ = 250, shell columns up to θ = 449.4):
on every band row with θ ≤ 950, |𝒟_exact − D_int 2^−84| ≤ W 2^−85 (0 failures, max ratio 0.99997), completeness of the row set and
the class C_G verified exactly; (d) mul128/absceil/round_grid against Python ints; (e) index sets equal to those of the earlier floating-point pipeline.
Without that pipeline, `test_kernel_int.py ubar prep - - out.json [full] [rho0=R]` runs (a)–(d) on columns chosen from K and the
shell; `test_kernel_cols.py` checks `colsums_int` against a Python-integer recomputation over all rows.

## 4. The alpha pickle used by Z1

`ex_alpha.py` writes `<prefix>_alpha.pkl` with
* `alpha`: list of 45812 `Fraction`s, exact rational UPPER bounds of α_i = ‖𝒜_K(0,e_i)‖_𝒳/|e_i|_1 (eq:constants), in K order
  (W-modes sorted by (p,n), then X3-modes sorted by (p,n));
* `keys`: the K keys in this order (z1_cols.py and z1_final.py assert that they equal their own K order);
* `vartheta`: the `Fraction` ϑ used in the norm of 𝒳 (the binary64 number 42.730763029677775, as an exact rational).
z1_final.py recomputes the row weights from this alpha and asserts that their sha256 equals the `B_sha256` of every slice.

## 5. Exact helpers available

`z1_lib.py`: `ThetaSetExact` (index sets with exact comparisons and exact loop ranges),
`theta_lo_num(p, n, σ, L)` / `theta_hi_num` (integer s with s·2^−L ≤ θ resp. ≥ θ, by isqrt), `dec_up`/`dec_down` (outward decimals),
`check(...)` (entries of the JSON "checks" list).

## 6. Guards

Every condition on which a bound depends (the overflow hypotheses of the integer kernel and of the copies into and out of
FLINT, the layout of FLINT matrices, the Freivalds test, the error flags of the Z1 slices, the provenance of the Z0 tiles
and Z1 slices) is checked by an explicit `if not ...: raise RuntimeError(...)`, and every module refuses to run under
`python -O` (where `assert` statements would be removed). FLINT 3.6.0 and python-flint 0.9.0 are required exactly
(`exlin.flint_versions`, `z1_lib.flint_versions`, `flintmat._check_representation`) and recorded as `flint_versions` in
every step JSON.
