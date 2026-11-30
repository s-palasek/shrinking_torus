# Float-free Morse index and nullity of Σ (package `index`)

Every certified bound of this chain is an exact rational or an Arb ball. The inertia of the twelve matrices A⁺(−ν_s), A⁻(ν_s) (paper, sec:index-computation) is certified by the 200-bit Arb path alone. Binary64 arithmetic only produces data that the proof treats as arbitrary (g, ν_s, Y), plus cross-checks that are labelled NOT rigorous. The chain imports `rigorous/exact.py` and the exact helpers of `rigorous/common.py` through the relative path `../rigorous`.

FLINT 3.6.0 and python-flint 0.9.0 are required exactly: `common_idx.flint_versions()` checks both at import and raises otherwise, and the JSONs of s1, s2, s3, s5, the sector JSONs of s4, `index_certificate.json` and `MANIFEST.json` of s6 and `envinfo.json` record them under the key `flint_versions` (next to `code_sha256` where there is one). The soundness guards are explicit `raise RuntimeError` statements, and every module refuses to run under `python -O` or `PYTHONOPTIMIZE`.

## Rerun on a slurm cluster

```
PY=/path/to/python PREFLIGHT=/path/to/spectrum_sigma.json \
  index/submit_chain.sh EXIST_CERT_DIR exact RUN_DIR OUT_CERT_DIR [UBAR_JSON]
```

- Arguments are the existence certificate directory, its format (`exact`; `planA` and `auto` are kept for the certificate of the earlier floating-point pipeline, which is not part of this package), a fresh run directory, the output certificate directory, and optionally Ū. Ū defaults to `EXIST_CERT_DIR/ubar_T250.json`, and its sha256 must equal the `ubar_sha256` of the certificate.
- `PY` (a python with numpy, scipy, mpmath, FLINT 3.6.0 and python-flint 0.9.0) and `PREFLIGHT` (spectrum JSON for the non-rigorous float comparison) must be set. Optional: `SBATCH_EXTRA`, `K_G`, `NG`, `K_V`, `K_MAT`, `NG_CHECK`.
- The driver submits envinfo, s1 → s2 → {s3 → s4 ×6, s5} → s6 with `afterok` dependencies. Peak use is 28 cores, and the wall time is about 7 min. Job IDs are written to `RUN_DIR/JOBS.txt` and logs to `RUN_DIR/logs/`.
- MANIFEST.json in `OUT_CERT_DIR` records the code hashes, every run file (including the stored matrices Y), the existence certificate that was read and the sha256 of its MANIFEST.json.

## Chain

| file | role | arithmetic |
|---|---|---|
| `common_idx.py` (library) | sectors, exact index sets, exact θ-mask (integer square roots), rational square-root bounds, provenance. Imports `rigorous/exact.py` and the exact helpers `dec_up`, `dec_down`, `sha256_file`, `file_record` of `rigorous/common.py`, but not its float error model | exact |
| `existence_cert.py` (library) | adapter for the existence certificate: r, τ, ϑ, b_j, ‖M_p‖, √σ̄ bound, verified flag. Format `exact`: pinned key names (`EXACT_KEYS`), every file checked against the certificate's MANIFEST.json, every `*provisional` flag required to be False; any missing key is an error | exact parsing (floats in a certificate are refused) |
| `fgeom.py` (library) | float geometry on an FFT grid | float, NOT rigorous |
| `s1_g.py` | g ≈ 1/\|X̄_x\|², binary64 coefficients. Any g is admissible | float, NOT rigorous |
| `s2_exact.py` | exact Wiener norms, V_pol, V_0 (θ ≤ Θ_V, exact mask), t_V, \|V_0\|_1, low modes of V_0² | exact (FLINT) |
| `s3_eps.py` | ε_Δ, ϱ, ε_V, ϖ from s2 and the existence certificate; records the sha256 of the existence files read, of ex_z0.json, z1_z1.json and of the existence MANIFEST.json | exact rationals |
| `s4_sectors.py` | per sector, ν_s and Y from binary64 LAPACK (inputs), then A⁺(−ν_s), A⁻(ν_s), Yᵀ A Y and the dominance test in Arb (200 bits, F = 0), with exact lower bounds for the margins. Y is stored as `Y_<sector>_{plus,minus}.npy` (sha256 in the sector JSON); `--Y-from DIR` replays the Arb computation with stored Y. Float counts are kept only as a labelled cross-check | Arb |
| `s5_float_checks.py` | sector of each exact eigenfunction, residuals | float, NOT rigorous |
| `s6_final.py` | final certificate (index and nullity stated iff all checks pass), MANIFEST.json | — |
| `compare_old.py` | development aid, not part of the proof: key-by-key comparison with the certificate of the earlier floating-point pipeline | — |
| `run.slurm`, `submit_chain.sh` | thin slurm wrapper, driver | — |

Every step JSON contains `checks`, a list of `{name, paper_ref, statement, value, pass}`. The entries of s1 and s5 carry `rigorous: false` or are empty.

## Differences from the earlier floating-point pipeline

- s4 has no floating-point inertia test, no enclosures R, R_C, and no a priori bounds of the float error. `passed` depends only on the Arb dominance tests and the exact checks. The reported margins are exact lower endpoints of Arb balls, not float estimates.
- In s2, `theta_mask` is decided exactly by integer square roots. The V_0² window size is computed exactly.
- s3 reads its inputs through `existence_cert.load(dir, format)`. The certificate directory and format are command-line arguments.
- `MULLIKEN` uses E'_c and E''_c as in the paper.
- s4 and s6 emit `checks` lists and the existence-certificate record.
