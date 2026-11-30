# Inputs

Every input enters the proof only as explicit rational numbers (binary64 values read exactly); none of them needs to be
accurate. The sha256 of each file is recorded in the certificates (see `certificates/CERTIFICATE.md`, section Inputs).

| file | content | sha256 |
|---|---|---|
| `existence/ubar_T250.json` | approximate zero Ū = (σ̄, X̄) of the D3 × Z2 problem: σ̄ and the 45812 Fourier coefficients with θ ≤ Θ = 250, as `float.hex` strings (authoritative) and decimals | `2d18bb2ec3276ef0db121a767498e854869f0b49e472d03f210860a31dce04f5` |
| `rot/ubar_T500.json` | approximate zero Ū_rot of the rotational problem (Θ_rot = 500, 923 coefficients) | `530118ccac83597594b23345a97aeff9d6314a3b495ca8853c612fb5b4144cfe` |
| `rot/s3_AK.npy` | binary64 approximate inverse A_K (924 × 924) of the rotational problem; used exactly | `64ab50a2866cb11d688a0902b911050c89203caf9a8ec0a282ddd9c8336769eb` |
| `index/g_K200.json` | the trigonometric polynomial g ≈ 1/\|X̄_x\|² of the index computation (binary64 hex coefficients). Any g is admissible; `--regenerate-g` recomputes it by FFT | `c7d8f05774f352fc079552c5334f1545d25337c9fabadf02f094ba374734a740` |
| `index/spectrum_sigma.json` | floating-point spectrum of the Jacobi operator (Galerkin, not rigorous); read by `index/s4_sectors.py` only for a labelled cross-check | — |

In the Zenodo record [doi:10.5281/zenodo.24667700](https://doi.org/10.5281/zenodo.24667700), not in the repository (the construction record `aprime_aprime.json` of A′ is in `certificates/existence/`):

| file | content | size | sha256 |
|---|---|---|---|
| `aprime_Ahat.npy` | int64 matrix Â of the approximate inverse A′ = diag(2^−S) Â of the D3 × Z2 problem (45813 × 45813) | 16.8 GB | `840069883a0cecc92e4aa80d2e62b093aacd66d013c21863f50f0ee2d31721aa` |
| `aprime_S.npy` | int64 row exponents S | 366 kB | `2947a839ad1452766fb6c3d17ede96dc98244ad4310424bd21c35916a695dbae` |
