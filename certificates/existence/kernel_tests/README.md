# Full-size kernel tests on the inputs of the final run

Outputs of `src/shrinking_torus/existence/test_kernel_int.py` and `test_kernel_cols.py`, run at full size (Θ = 250,
Θ0 = ρ0 = 200) with the code of this repository on the input files of the final existence run (polar cluster,
Princeton Mathematics, 30 Nov 2026). All five output files have `all_ok: true`.

## What the tests verify

`test_kernel_int.py` (one output file per group of four columns; checks (a), (b), (d) are repeated in each file):

- (a) `grid_rounding`: for every coefficient of the multipliers, the integer grid `z1prep_As.npz` satisfies
  |As − (hi 2^G + lo) 2^−2G| ≤ E 2^−(2G+1), with G = 40 (exact integer arithmetic).
- (b) `multipliers_independent`: the exact multipliers (eq:M) are recomputed from Ubar independently of `prep_as.py`
  and compared with `As_num / 2^S` for every coefficient (exact).
- (c) `kernel_exact_columns`: for each of the 16 published test columns e_j (the list `COLS` in the script), the column
  D e_j = M0 e_j + M1 (e_j)_x + M2 (e_j)_t is computed exactly by convolution in rational arithmetic and compared with
  `kernel_int.dense_block_int` on every row of the band, i.e. every row with θ ≤ 3Θ + ρ0 = 950 within the convolution
  range of the column. The test is |exact − Dnum 2^−(2G+4)| ≤ W 2^−(2G+5). It is also checked that every nonzero
  coefficient of D e_j lies in such a row and in the class C_G.
- (d) `int_helpers`: `mul128`, `absceil`, `round_grid` against Python integers on 40000+ random and extreme inputs.
- (e) is skipped (it needs the earlier floating-point pipeline, `OLD_S2 = OLD_DIR = -`), hence
  `float_kernel_dev_over_radius: null`.

`test_kernel_cols.py`: for 8 columns (4 in the block K, 4 in the shell Θ < θ ≤ Θ + ρ0) the column sum
Σ_i B_i U_ij computed by `kernel_int.colsums_int` (with the final run's α, `ex_alpha.pkl`) equals a recomputation in
Python integers over all rows, with no band restriction.

## Commands

The slurm scripts are in `logs/`. With `R=/scratch/universal/spalasek/shrinking_torus/final_run2/existence_run`,
`PY=/scratch/universal/spalasek/shrinking_torus/env/bin/python` (Python 3.12.4, FLINT 3.6.0, python-flint 0.9.0,
numpy 2.5.4, numba 0.68.1), run from `src/shrinking_torus/existence` without `-O`:

```
$PY -u test_kernel_int.py $R/ubar_T250.json $R/z1prep - - test_kernel_int_cols_0_1_2_3.json full rho0=200 0,1,2,3
$PY -u test_kernel_int.py $R/ubar_T250.json $R/z1prep - - test_kernel_int_cols_4_5_6_7.json full rho0=200 4,5,6,7
$PY -u test_kernel_int.py $R/ubar_T250.json $R/z1prep - - test_kernel_int_cols_8_9_10_11.json full rho0=200 8,9,10,11
$PY -u test_kernel_int.py $R/ubar_T250.json $R/z1prep - - test_kernel_int_cols_12_13_14_15.json full rho0=200 12,13,14,15
$PY -u test_kernel_cols.py $R/ubar_T250.json $R/z1prep exact:$R/ex_alpha.pkl test_kernel_cols.json 200
```

## Inputs (sha256, as recorded in `input_files` of the outputs)

| file | sha256 |
|---|---|
| `ubar_T250.json` | `2d18bb2ec3276ef0db121a767498e854869f0b49e472d03f210860a31dce04f5` |
| `z1prep_As.npz` | `37bb380d5f61679049cc0c86d481d9c91da480c87be5575064224246e60d9ffa` |
| `z1prep_exact.pkl` | `6d81fd12ca9a98ea457a9907a28c460f8740f36bad2fd1f711ef7055fb8f5cee` |
| `ex_alpha.pkl` | `3362672995a67d18837dfa50b67f4cb8d4b504ae6db85fae0426b5f7eeca829a` |

These are the files of the final run listed in `../MANIFEST.json`. The `code_sha256` recorded in every output agrees
with the `code_sha256` of `../z1_z1.json` for all 22 files of the existence code directory.

## Jobs

| job | content | node | resources | wall time |
|---|---|---|---|---|
| 433359_0 | `test_kernel_int.py`, columns 0–3 | polar03 | 4 cores, 48 GB | 7:01 |
| 433359_1 | `test_kernel_int.py`, columns 4–7 | polar03 | 4 cores, 48 GB | 8:17 |
| 433359_2 | `test_kernel_int.py`, columns 8–11 | polar03 | 4 cores, 48 GB | 9:10 |
| 433359_3 | `test_kernel_int.py`, columns 12–15 | polar03 | 4 cores, 48 GB | 9:25 |
| 433360 | `test_kernel_cols.py` | polar03 | 4 cores, 48 GB | 0:32 |

## Results of `test_kernel_int.py` (c)

A column (t, p, n) is the basis function of type t (0: z, 1: w) and frequencies (p, n). "Rows" is the number of band
rows checked (`rows_band`), "nonzero" the number of those with a nonzero exact entry, and "worst ratio" is
max |exact − Dnum 2^−(2G+4)| / (W 2^−(2G+5)) over the band (`max_err_over_bound`).

| # | column | rows | nonzero | failures | worst ratio |
|---|---|---|---|---|---|
| 0 | (0, 1, 0) | 233262 | 183226 | 0 | 0.9748180 |
| 1 | (0, 2, 5) | 236242 | 186214 | 0 | 0.9991975 |
| 2 | (0, 5, 0) | 235121 | 185098 | 0 | 0.9992580 |
| 3 | (1, 3, 1) | 234696 | 184687 | 0 | 0.7565493 |
| 4 | (1, 0, 7) | 236305 | 186290 | 0 | 0.9751229 |
| 5 | (0, 124, 100) | 352916 | 301844 | 0 | 0.9999747 |
| 6 | (1, 150, 120) | 380618 | 328829 | 0 | 0.9938065 |
| 7 | (0, 250, 0) | 348964 | 293921 | 0 | 0.9999747 |
| 8 | (0, 251, 3) | 351685 | 296584 | 0 | 0.9998406 |
| 9 | (1, 0, 233) | 349531 | 294274 | 0 | 0.9995983 |
| 10 | (0, 200, 120) | 409851 | 356539 | 0 | 0.9999747 |
| 11 | (1, 252, 30) | 372484 | 317296 | 0 | 0.9931926 |
| 12 | (0, 449, 0) | 420392 | 358190 | 0 | 0.9999747 |
| 13 | (1, 0, 418) | 421310 | 358535 | 0 | 0.9999211 |
| 14 | (1, 3, 233) | 351624 | 296367 | 0 | 0.9926179 |
| 15 | (0, 445, 50) | 459701 | 404552 | 0 | 0.9999747 |

In total 5394702 band rows were checked exactly, with no failure; the largest ratio is 0.9999747. Checks (a), (b) and
(d) report 0 violations, 0 mismatches and ok in all four files.

## Results of `test_kernel_cols.py`

| kind | column | colsums_int = Python-integer sum |
|---|---|---|
| block | (0, 1, 0) | yes |
| block | (0, 1, 1) | yes |
| block | (1, 249, 20) | yes |
| block | (0, 136, 137) | yes |
| shell | (0, 1, 233) | yes |
| shell | (0, 41, 313) | yes |
| shell | (1, 447, 48) | yes |
| shell | (1, 132, 328) | yes |
