# rot: float-free certification of the rotationally symmetric torus (paper, sec:rot)

Replaces steps 2–5 and 7 of the rotational torus in the earlier floating-point pipeline (not part of this package). Every bound is computed in exact integer/rational arithmetic
(Python `int`/`Fraction`, FLINT `fmpz_mat` via python-flint). Floats are used only for the inputs
(binary64 Ū_rot, A_K, ϑ_rot, all converted exactly) and for the non-rigorous field `float_check_nonrigorous`.
Step 6 (post-processing) is `post.py` of the package `post`.

FLINT 3.6.0 and python-flint 0.9.0 are required exactly: `rotlib.flint_versions()` checks both at import and raises
otherwise, and every step JSON records them under the key `flint_versions`, next to `code_sha256`. The soundness
guards are explicit `raise RuntimeError` statements, and every module refuses to run under `python -O` or
`PYTHONOPTIMIZE` (the remaining asserts are part of the verification as well).

## One command

```
PYTHON=python3 PROCS=4 bash run_chain.sh UBAR_JSON AK_NPY D3_STEP6_JSON OUTDIR [POST_PY]
```
with `UBAR_JSON` = `ubar_T500.json` (Ū_rot), `AK_NPY` = `s3_AK.npy` (the binary64 approximate inverse A_K computed by the
earlier floating-point pipeline), `D3_STEP6_JSON` = the step-6 certificate of the D3 × Z2 torus (entropy lower bound),
and `POST_PY` = `post.py` of the package `post` (default `../post/post.py`, then `../exact_post/post.py`). It runs in about 20 s on a laptop
and exits nonzero unless every check passes. On a slurm cluster: `CODE=<this directory> PYTHON=<python> sbatch --export=ALL --output=OUTDIR/%x_%j.out run_rot.slurm UBAR AK D3 OUTDIR [POST_PY]`.

`make_manifest.py` copies a run into a certificate directory and writes `MANIFEST.json`:
```
python make_manifest.py RUN_DIR CERT_DIR UBAR_JSON AK_NPY D3_STEP6_JSON --code-dir <rot dir> --code-dir <post dir>
```
It compares every code hash recorded inside the step JSONs with the file of the same name in the given code
directories and reports `MISMATCH` for any difference or missing file; it exits nonzero in that case.

## Files

| file | role |
|---|---|
| `exactlib.py` | copy of the exact-arithmetic module of the earlier floating-point pipeline (asserts turned into explicit raises, same conditions): exact trigonometric polynomials (integer arrays over 2^S, FLINT products) |
| `rotlib.py` | library: exact reading of Ū, exact θ comparisons and dyadic bounds of θ, 1/θ, τ, σ̄^{1/2} (integer sqrt), multipliers (eq:M), exact columns D e_j, C_rot check, coefficient extraction |
| `columns.py` | library: exact columns D e_j and weighted column sums (optionally in parallel) |
| `step2_exact.py` | residual N(Ū), η(Ū), C_rot and support checks, ‖M_p‖, m_p (ρ0 = 400), b0, b1, b2, η row and σ column of DF |
| `step3_linear.py` | DF_K (exact), Z0 = ‖I − A_K DF_K‖ (fmpz_mat), α_η, α_i, α_max (with 1/Θ₊), α_tt (with 1/σ̄), Y0, block column sums |
| `step4_z1.py` | shell column sums, c_σ, Z1_far, Z1 |
| `step5_radii.py` | Z2 and the radii polynomial; writes `step5_radii_certificate.json` (keys of the radii certificate of the earlier pipeline, plus `r_min_exact`, `vartheta_hex`) |
| `step7_compare.py` | exact comparison of the entropy enclosures (D3 input path is a parameter) |
| `check_all.py` | collects the `checks` lists of all step JSONs |
| `run_chain.sh`, `run_rot.slurm`, `make_manifest.py` | driver, slurm wrapper, manifest |

## Method

- σ̄ = s/2^52, so θ_i² = (p² 2^52 + s n²)/2^52; all θ comparisons are integer comparisons; bounds of θ, 1/θ, τ = σ̄^{-1/2}
  and σ̄^{1/2} are dyadic rationals from `math.isqrt` (accuracy 2^-106 or better).
- For each column j (923 in K, 738 in the shell Θ < θ ≤ Θ + ρ0) the field D e_j = M_0 e_j + M_1 ∂_x e_j + M_2 ∂_t e_j is
  computed as an exact trigonometric polynomial, checked exactly to lie in C_rot, and all its coefficients are read off.
  The column sums therefore run over every nonzero entry; all rows lie in θ ≤ 1900 (asserted).
- DF_K = DF_int/2^391 and A_K = A_int/2^156 (binary64 entries converted exactly); I − A_K DF_K is an exact integer matrix.
- Z0, α's, Y0, c_i, c_σ, Z1_far, Z2 and p(r) are exact rationals; the weights ω_i are replaced by dyadic upper bounds in
  numerators and lower bounds in denominators.
