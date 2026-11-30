# Certificate: A shrinking torus without rotational symmetry

Assembled 2026-11-30 07:07:25 EST from `certificates`.

Each row is one inequality or exact condition verified by the computation. *value* is the certified bound (outward-rounded decimal) or exact integer; *derived* rows are computed by `shrinking_torus.assemble` in exact rational arithmetic from certified decimals.

## prop:existence: Existence and local uniqueness of the zero U_* (D3 x Z2 torus)

The map F has a zero U_* in the closed ball of radius r_min about Ubar in X; it is the only zero in the ball of radius r_max, and DF(U_*) is injective. Checked: the radii-polynomial inequalities p(r_min) < 0, p(r_max) < 0 at the published decimal radii, Z0 + Z1 < 1, and the exactness conditions of the bounds Y0, Z0, Z1, Z2.

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| residual_support | eq:Y0-def | N(Ubar) vanishes outside theta <= 3 Theta | verified exactly | PASS | existence/ex_s2.json |
| residual_in_CG | eq:Y0-def | N(Ubar) lies in C_G (parity and component relations) | verified exactly | PASS | existence/ex_s2.json |
| K_inside_R3 | eq:Y0-def | K is contained in R3 | 45812 | PASS | existence/ex_s2.json |
| multiplier_support | eq:M | all coefficients of M_p vanish for theta_l > 2 Theta | verified exactly | PASS | existence/z1prep_prep.json |
| grid_overflow | eq:M | 48*16*512*(max\|As_hi\|+1) <= 2^61 | 788227441605476352 | PASS | existence/z1prep_prep.json |
| Ahat_small_fmpz | eq:A | max \|Ahat\| <= 2^60 (int64, small fmpz) | 1152894342728654336 | PASS | existence/aprime_aprime.json |
| alpha_eta | eq:constants | alpha_eta <= value | 86.927559215249963 | PASS | existence/ex_alpha.json |
| alpha_max | eq:constants | alpha_max = max(max_K alpha_i, 1/Theta_+) <= value | 1010.2807485900955 | PASS | existence/ex_alpha.json |
| alpha_tt | eq:constants | alpha_tt <= value | 696.15905495289899 | PASS | existence/ex_alpha.json |
| Theta_plus | eq:constants | Theta_+ >= value | 250.00126309215715 | PASS | existence/ex_alpha.json |
| Y0 | eq:Y0-def | Y0 <= value | 4.5426689898930351E-9 | PASS | existence/ex_alpha.json |
| Z0 | eq:Z0-def | Z0 = \|\|I - A' DF_K\|\| <= value | 3.3597686412899341E-11 | PASS | existence/ex_z0.json |
| Z0_lt_1 | lem:A | Z0 < 1 (A injective) | 3.3597686412899341E-11 | PASS | existence/ex_z0.json |
| tiles_consistent | eq:Z0-enclosure | all row tiles used identical Dhat, Wk, T_c; rows covered exactly once | 12 | PASS | existence/ex_z0.json |
| V_matches_alpha | eq:constants | column norms of A' in the tiles equal those of ex_alpha exactly | equal | PASS | existence/ex_z0.json |
| tiles_provenance | eq:A | every tile used the same vartheta, S, grid, ex_s2, Ubar, and the rows of the Ahat read by ex_alpha and writ... | equal | PASS | existence/ex_z0.json |
| c_sigma | eq:columns | c_sigma <= 8.73537E-11 | 8.73537E-11 | PASS | existence/z1_z1.json |
| Z1_block | eq:columns | max_{i in K} c_i <= 0.126576 | 0.126576 | PASS | existence/z1_z1.json |
| Z1_shell | eq:columns | max_{Theta<theta_i<=Theta+Theta_0} c_i <= 0.285778 | 0.285778 | PASS | existence/z1_z1.json |
| Z1_far | eq:Z1-def | Z1_far <= 0.443505 | 0.443505 | PASS | existence/z1_z1.json |
| Z1 | lem:Z1 | Z1 <= 0.443505 | 0.443505 | PASS | existence/z1_z1.json |
| Z1_vs_table | tab:bounds | Z1 <= 0.443505 (value of the old Table) | 0.443505 | PASS | existence/z1_z1.json |
| tau | eq:Z1-def | tau_up^2 sigma_bar >= 1 | 0.93006727551938003514 | PASS | existence/z1_z1.json |
| row_weights | eq:columns | the row weights of every slice (B_sha256) equal those recomputed from the alpha used here | equal | PASS | existence/z1_z1.json |
| slices_inputs | eq:columns | every slice read the Ubar, multiplier grid and alpha read here, and wrote the slice file read here (sha256) | equal | PASS | existence/z1_z1.json |
| Z0_plus_Z1 | eq:radii | Z0 + Z1 < 1 | 0.44350498304402572 | PASS | existence/ex_radii.json |
| tau | eq:Z2-def | tau_up^2 sigma_bar >= 1 | 0.93006727551938003514 | PASS | existence/ex_radii.json |
| sqrt_sigma | eq:Z2-def | sqrt_up^2 >= sigma_bar | 1.0751910386714415262 | PASS | existence/ex_radii.json |
| Z1_not_provisional | lem:Z1 | Z1 is an exact bound (not marked provisional by z1_final.py) | False | PASS | existence/ex_radii.json |
| sigma_bar_ge_1 | sec:functional | sigma_bar >= 1 | 1.1560357696393732673 | PASS | existence/ex_radii.json |
| Z1_alpha_consistent | eq:Z1-def | alpha_max used in Z1 >= alpha_max of ex_alpha | 1010.2807485900955 | PASS | existence/ex_radii.json |
| p_at_r_min | eq:radii | p(r_min) < 0 at the published decimal r_min | -7.4472035210294494E-13 | PASS | existence/ex_radii.json |
| p_at_r_max | eq:radii | p(r_max) < 0 at the published decimal r_max | -2.3663418896893618E-10 | PASS | existence/ex_radii.json |
| values_Z0_plus_Z1 | eq:radii | Z0 + Z1 < 1, with Z0 and Z1 the largest of the upper bounds reported by the step JSONs, and the value of th... | 4.4350498304402573E-1 | PASS | derived |
| values_p_r_min | eq:radii | p(r_min) < 0: the reported upper bounds p_at_r_min and the values of the stored checks p_at_r_min are negative | -7.4472035210294494E-13 | PASS | derived |
| recomputed_p_r_min | eq:radii | p(r_min) = Z2(r_min) r_min^2 - (1 - Z0 - Z1) r_min + Y0 < 0, recomputed exactly at the exact radius r_min_e... | -7.4472035210279318E-13 | PASS | derived |
| values_p_r_max | eq:radii | p(r_max) < 0: the reported upper bounds p_at_r_max and the values of the stored checks p_at_r_max are negative | -2.3663418896893618E-10 | PASS | derived |
| recomputed_p_r_max | eq:radii | p(r_max) = Z2(r_max) r_max^2 - (1 - Z0 - Z1) r_max + Y0 < 0, recomputed exactly at the exact radius r_max_e... | -2.3663418896887726E-10 | PASS | derived |

## thm:main (1): Sigma is a closed embedded shrinking torus with symmetry group G

X_* is an immersion (min |X_*,x| > 0), its Gaussian area is < 2 (so it is an embedding, lem:embedded), and J3(U_*) != 0 (excludes rotations about the X3-axis, hence the symmetry group is exactly G).

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| delta_lt_sigma_bar | lem:perturbation | delta = r0/vartheta < sigma_bar (hypothesis of the lemma; then sigma_* > 0) | 1.9177956203093464E-10 | PASS | post/d3_step6_postprocessing.json |
| immersion | tab:post | min \|X*_x\| >= min\|Xbar_x\| - r0 > 0 | 0.10936270818244953 | PASS | post/d3_step6_postprocessing.json |
| entropy_lt_2 | eq:ball-enclosures | E(U*) < 2 | ["1.8525673197710970", "1.85257952533... | PASS | post/d3_step6_postprocessing.json |
| J3_nonzero | eq:ball-enclosures | J3(U*) != 0 | ["-21.232931496368250", "-21.21374062... | PASS | post/d3_step6_postprocessing.json |
| values_delta_lt_sigma_bar | lem:perturbation | delta = r0_exact/vartheta_lower < sigma_bar_exact, and the value of the stored check delta_lt_sigma_bar < s... | 1.9177956203093464E-10 | PASS | derived |
| values_immersion | lem:embedded | min\|X_*,x\| >= min\|Xbar_x\| - r0 > 0, recomputed from immersion.min_Xbar_x_lower and r0_exact; the stored... | 1.0936270818244953E-1 | PASS | derived |
| values_entropy_lt_2 | lem:embedded | E(U_*) < 2 (hence Sigma is embedded): the upper ends of the enclosure entropy.F_Sigma and of the stored che... | 1.8525795253307534 | PASS | derived |
| values_J3_nonzero | eq:ball-enclosures | J3(U_*) != 0: the enclosure I3.I3_Sigma and the value of the stored check J3_nonzero do not contain 0 | ["-21.232931496368250", "-21.21374062... | PASS | derived |

## thm:main (2): Entropy of Sigma

lambda(Sigma) = E(U_*) satisfies |lambda(Sigma) - 1.8525734| <= 6.2e-6.

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| entropy_display | thm:main, eq:FI | lambda(Sigma) = E(U_*) in [1.8525673197710970, 1.8525795253307534] (step 6), and this interval lies in 1.85... | max deviation 6.12533e-06 | PASS | derived |
| entropy_lt_2 | lem:embedded | E(U_*) < 2 (Gaussian area < 2, so lambda(Sigma) = E(U_*)) | 1.8525795253307534 | PASS | derived |

## thm:main (3): Conformal type of Sigma

Sigma is conformal to R^2/(2 pi Z x 2 pi c Z) with |c - 0.93006727552| <= 8e-11, c = sigma_*^(-1/2).

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| c_display | thm:main | c = sigma_*^(-1/2) in [0.93006727544223367, 0.93006727559652640] (step 6), contained in 0.93006727552 +- 8e-11 | max deviation 7.77663e-11 | PASS | derived |

## thm:index: Morse index and nullity of Sigma

The Jacobi operator L has exactly 10 negative eigenvalues and a three-dimensional kernel spanned by the rotation fields <e_a x X, n>; on G-invariant functions it has 3 negative eigenvalues and trivial kernel (sector A1').

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| Vpoly_even_and_3_divides_a | eq:V0 | V_pol is even in x and t and its Fourier coefficients vanish unless 3 \| k_1 (exact; the step aborts otherw... | true | PASS | index/s2_exact.json |
| g_symmetric | sec:index-computation | g is even in x and t (exact) | true | PASS | index/s2_exact.json |
| Vtrig_window | eq:V0 | the cropped window contains every mode with theta_k <= Theta_V (exact) | [300, 280] | PASS | index/s2_exact.json |
| existence_verified | prop:existence | the existence certificate states that the radii-polynomial test passed and no provisional flag is set | [('ex_radii.json:Z0_plus_Z1_lt_1', Tr... | PASS | index/s3_eps.json |
| tau | lem:second | tau^2 sigma_bar >= 1 | 1.0000000000000000000 | PASS | index/s3_eps.json |
| b0_dominates_exact | tab:bounds | certified b0 >= exact Wiener norm computed in s2 | 8.0431468606144547010E-16 | PASS | index/s3_eps.json |
| b1_dominates_exact | tab:bounds | certified b1 >= exact Wiener norm computed in s2 | 9.1789152657561586383E-16 | PASS | index/s3_eps.json |
| b2_dominates_exact | tab:bounds | certified b2 >= exact Wiener norm computed in s2 | 6.7207181650852801699E-16 | PASS | index/s3_eps.json |
| sqrt_sigma_cert | tab:bounds | stated bound of sigma_bar^(1/2) squares to >= sigma_bar (not used) | 1.0751910386714415262 | PASS | index/s3_eps.json |
| rho_lt_1 | lem:neumann | rho < 1 | 4.4541053753877636743E-8 | PASS | index/s3_eps.json |
| varpi_lt_1 | eq:varpi | varpi = r/(vartheta sigma_bar) < 1 | 1.6589414191808311960E-10 | PASS | index/s3_eps.json |
| nu_positive | sec:index-computation | nu_s = 33/64 > 0 (dyadic) | 33/64 | PASS | index/sector_A_ee.json |
| delta_positive | sec:index-computation | delta_s = (1-varpi) nu_s - eps_V - varpi \|V_0\|_1 > 0 (exact) | 0.51484379048610835 | PASS | index/sector_A_ee.json |
| eps_hat_identity | eq:epshat | nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(\|V_0\|_1+delta))/(1-varpi) | 0.00078120951389164913 | PASS | index/sector_A_ee.json |
| d_condition | prop:updown | 0 < d = 2048 <= Omega^2 - \|V_0\|_1 - nu_s | 2197.0336090593377 | PASS | index/sector_A_ee.json |
| dominance_upper | eq:dominance | Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb (A1') | 0.519437777627 | PASS | index/sector_A_ee.json |
| count_upper | eq:tests | n_-(A^+(-nu_s)) = 3 >= m_s = 3 in A1' | 3 | PASS | index/sector_A_ee.json |
| dominance_lower | eq:dominance | Y^T A^-(nu_s) Y strictly diagonally dominant in Arb (A1') | 1.40465552183 | PASS | index/sector_A_ee.json |
| count_lower | eq:tests | n_-(A^-(nu_s)) = 3 <= m_s + z_s = 3 in A1' | 3 | PASS | index/sector_A_ee.json |
| nu_positive | sec:index-computation | nu_s = 31/8 > 0 (dyadic) | 31/8 | PASS | index/sector_A_oe.json |
| delta_positive | sec:index-computation | delta_s = (1-varpi) nu_s - eps_V - varpi \|V_0\|_1 > 0 (exact) | 3.8742187899288077 | PASS | index/sector_A_oe.json |
| eps_hat_identity | eq:epshat | nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(\|V_0\|_1+delta))/(1-varpi) | 0.00078121007119228213 | PASS | index/sector_A_oe.json |
| d_condition | prop:updown | 0 < d = 2048 <= Omega^2 - \|V_0\|_1 - nu_s | 2193.6742340593377 | PASS | index/sector_A_oe.json |
| dominance_upper | eq:dominance | Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb (A2') | 3.87501363655 | PASS | index/sector_A_oe.json |
| count_upper | eq:tests | n_-(A^+(-nu_s)) = 0 >= m_s = 0 in A2' | 0 | PASS | index/sector_A_oe.json |
| dominance_lower | eq:dominance | Y^T A^-(nu_s) Y strictly diagonally dominant in Arb (A2') | 3.87500504451 | PASS | index/sector_A_oe.json |
| count_lower | eq:tests | n_-(A^-(nu_s)) = 1 <= m_s + z_s = 1 in A2' | 1 | PASS | index/sector_A_oe.json |
| nu_positive | sec:index-computation | nu_s = 31/64 > 0 (dyadic) | 31/64 | PASS | index/sector_A_eo.json |
| delta_positive | sec:index-computation | delta_s = (1-varpi) nu_s - eps_V - varpi \|V_0\|_1 > 0 (exact) | 0.48359379049129254 | PASS | index/sector_A_eo.json |
| eps_hat_identity | eq:epshat | nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(\|V_0\|_1+delta))/(1-varpi) | 0.00078120950870745719 | PASS | index/sector_A_eo.json |
| d_condition | prop:updown | 0 < d = 2048 <= Omega^2 - \|V_0\|_1 - nu_s | 2197.0648590593377 | PASS | index/sector_A_eo.json |
| dominance_upper | eq:dominance | Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb (A2'') | 0.514474076460 | PASS | index/sector_A_eo.json |
| count_upper | eq:tests | n_-(A^+(-nu_s)) = 1 >= m_s = 1 in A2'' | 1 | PASS | index/sector_A_eo.json |
| dominance_lower | eq:dominance | Y^T A^-(nu_s) Y strictly diagonally dominant in Arb (A2'') | 1.48096097858 | PASS | index/sector_A_eo.json |
| count_lower | eq:tests | n_-(A^-(nu_s)) = 1 <= m_s + z_s = 1 in A2'' | 1 | PASS | index/sector_A_eo.json |
| nu_positive | sec:index-computation | nu_s = 4 > 0 (dyadic) | 4 | PASS | index/sector_A_oo.json |
| delta_positive | sec:index-computation | delta_s = (1-varpi) nu_s - eps_V - varpi \|V_0\|_1 > 0 (exact) | 3.9992187899080709 | PASS | index/sector_A_oo.json |
| eps_hat_identity | eq:epshat | nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(\|V_0\|_1+delta))/(1-varpi) | 0.00078121009192904987 | PASS | index/sector_A_oo.json |
| d_condition | prop:updown | 0 < d = 2048 <= Omega^2 - \|V_0\|_1 - nu_s | 2193.5492340593377 | PASS | index/sector_A_oo.json |
| dominance_upper | eq:dominance | Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb (A1'') | 12.0092747071 | PASS | index/sector_A_oo.json |
| count_upper | eq:tests | n_-(A^+(-nu_s)) = 0 >= m_s = 0 in A1'' | 0 | PASS | index/sector_A_oo.json |
| dominance_lower | eq:dominance | Y^T A^-(nu_s) Y strictly diagonally dominant in Arb (A1'') | 4.00927462077 | PASS | index/sector_A_oo.json |
| count_lower | eq:tests | n_-(A^-(nu_s)) = 0 <= m_s + z_s = 0 in A1'' | 0 | PASS | index/sector_A_oo.json |
| nu_positive | sec:index-computation | nu_s = 7/64 > 0 (dyadic) | 7/64 | PASS | index/sector_E_e.json |
| delta_positive | sec:index-computation | delta_s = (1-varpi) nu_s - eps_V - varpi \|V_0\|_1 > 0 (exact) | 0.10859379055350284 | PASS | index/sector_E_e.json |
| eps_hat_identity | eq:epshat | nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(\|V_0\|_1+delta))/(1-varpi) | 0.00078120944649715397 | PASS | index/sector_E_e.json |
| d_condition | prop:updown | 0 < d = 2048 <= Omega^2 - \|V_0\|_1 - nu_s | 2197.4398590593377 | PASS | index/sector_E_e.json |
| dominance_upper | eq:dominance | Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb (E'_c) | 0.132213776649 | PASS | index/sector_E_e.json |
| count_upper | eq:tests | n_-(A^+(-nu_s)) = 3 >= m_s = 3 in E'_c | 3 | PASS | index/sector_E_e.json |
| dominance_lower | eq:dominance | Y^T A^-(nu_s) Y strictly diagonally dominant in Arb (E'_c) | 0.350967281562 | PASS | index/sector_E_e.json |
| count_lower | eq:tests | n_-(A^-(nu_s)) = 3 <= m_s + z_s = 3 in E'_c | 3 | PASS | index/sector_E_e.json |
| nu_positive | sec:index-computation | nu_s = 23/16 > 0 (dyadic) | 23/16 | PASS | index/sector_E_o.json |
| delta_positive | sec:index-computation | delta_s = (1-varpi) nu_s - eps_V - varpi \|V_0\|_1 > 0 (exact) | 1.4367187903331746 | PASS | index/sector_E_o.json |
| eps_hat_identity | eq:epshat | nu_s = delta_s + eps_hat(delta_s), eps_hat = (eps_V + varpi(\|V_0\|_1+delta))/(1-varpi) | 0.00078120966682531121 | PASS | index/sector_E_o.json |
| d_condition | prop:updown | 0 < d = 2048 <= Omega^2 - \|V_0\|_1 - nu_s | 2196.1117340593377 | PASS | index/sector_E_o.json |
| dominance_upper | eq:dominance | Y^T A^+(-nu_s) Y strictly diagonally dominant in Arb (E''_c) | 1.43750144218 | PASS | index/sector_E_o.json |
| count_upper | eq:tests | n_-(A^+(-nu_s)) = 0 >= m_s = 0 in E''_c | 0 | PASS | index/sector_E_o.json |
| dominance_lower | eq:dominance | Y^T A^-(nu_s) Y strictly diagonally dominant in Arb (E''_c) | 1.43750058021 | PASS | index/sector_E_o.json |
| count_lower | eq:tests | n_-(A^-(nu_s)) = 1 <= m_s + z_s = 1 in E''_c | 1 | PASS | index/sector_E_o.json |
| sector_A_ee | prop:count | counting test in A1': m_s = 3, z_s = 0 (n_-(A^+(-nu_s)) = 3, n_-(A^-(nu_s)) = 3) | [3, 3] | PASS | index/index_certificate.json |
| sector_A_oe | prop:count | counting test in A2': m_s = 0, z_s = 1 (n_-(A^+(-nu_s)) = 0, n_-(A^-(nu_s)) = 1) | [0, 1] | PASS | index/index_certificate.json |
| sector_A_eo | prop:count | counting test in A2'': m_s = 1, z_s = 0 (n_-(A^+(-nu_s)) = 1, n_-(A^-(nu_s)) = 1) | [1, 1] | PASS | index/index_certificate.json |
| sector_A_oo | prop:count | counting test in A1'': m_s = 0, z_s = 0 (n_-(A^+(-nu_s)) = 0, n_-(A^-(nu_s)) = 0) | [0, 0] | PASS | index/index_certificate.json |
| sector_E_e | prop:count | counting test in E'_c: m_s = 3, z_s = 0 (n_-(A^+(-nu_s)) = 3, n_-(A^-(nu_s)) = 3) | [3, 3] | PASS | index/index_certificate.json |
| sector_E_o | prop:count | counting test in E''_c: m_s = 0, z_s = 1 (n_-(A^+(-nu_s)) = 0, n_-(A^-(nu_s)) = 1) | [0, 1] | PASS | index/index_certificate.json |
| common_eps | prop:eps | all sectors use the same eps_V and varpi (from s3_eps) | ["0.00078119176879400995"] | PASS | index/index_certificate.json |
| s3_checks | lem:neumann, eq:varpi | all checks of s3 passed (rho < 1, varpi < 1, tau, b_j, existence verified) | ["existence_verified", "tau", "b0_dom... | PASS | index/index_certificate.json |
| s2_checks | eq:V0 | all exact checks of s2 passed | ["Vpoly_even_and_3_divides_a", "g_sym... | PASS | index/index_certificate.json |
| index | thm:index | index(L) = 10 | 10 | PASS | index/index_certificate.json |
| nullity | thm:index | dim ker L = 3 | 3 | PASS | index/index_certificate.json |
| index_value | thm:index | index = 10 and nullity = 3 as stated | [10, 3] | PASS | derived |
| G_invariant | thm:index (3) | sector A1' (G-invariant functions): m = 3 negative eigenvalues, z = 0 | [3, 0] | PASS | derived |
| values_rho_lt_1 | lem:neumann | varrho < 1: the reported upper bound values.rho and the value of the stored check rho_lt_1 are < 1 | 4.4541053753877636743E-8 | PASS | derived |
| values_varpi_lt_1 | eq:varpi | varpi < 1: the reported upper bound values.eta, the value of the stored check varpi_lt_1, and r/(vartheta s... | 1.6589414191808311960E-10 | PASS | derived |

## cor:gap: Spectral gap

Every nonzero eigenvalue of L has modulus at least 1.07e-3.

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| ell_max | cor:gap | ell_max = (sup\|Xbar_x\| + r0)^2 (exact, from step 6 and r0 = r_min) | 101.312000574 | PASS | derived |
| delta_min | tab:sectors | min over the six sectors of the certified lower bounds of delta_s | 0.108593790554 | PASS | derived |
| gap | cor:gap | delta_min / ell_max >= 1.07e-3 (every nonzero eigenvalue of L) | 0.00107187490069 | PASS | derived |

## prop:rot-existence: Existence for the rotational torus

The rotational system has a zero U_rot within r_min of Ubar_rot, unique within r_max.

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| sigma_bar_ge_1 | sec:functional | sigma_bar_rot >= 1 | 1.1742314783959917 | PASS | rot/step2_exact.json |
| residual_in_C_rot | lem:rot-system | N(Ubar_rot), N_2(Xbar_rot), Xbar_tt - N_2(Xbar_rot) and Xbar_rot lie in C_rot (components 1,2 only at x-fre... | exact | PASS | rot/step2_exact.json |
| residual_support | sec:rot-computation | N(Ubar_rot) and N_2(Xbar_rot) vanish outside theta_k <= 3 Theta_rot (exact) | 2767 nonzero coefficients | PASS | rot/step2_exact.json |
| eta_enclosure | sec:rot-computation | 2.1823e-16 <= eta(Ubar_rot) <= 2.1824e-16 | [2.1823478756125799970E-16, 2.1823478... | PASS | rot/step2_exact.json |
| Z0_lt_1 | lem:A | Z0 = \|\|I - A_K DF_K\|\| < 1 (so A_rot is injective) | 6.3888173943321908E-14 | PASS | rot/step3_linear.json |
| sigma_bar_ge_1 | sec:functional | sigma_bar_rot >= 1 | 1.1742314783959917 | PASS | rot/step3_linear.json |
| Theta_plus | tab:rot-bounds | Theta_+ >= 500.632 | 500.63226391709320 | PASS | rot/step3_linear.json |
| unknowns | sec:rot-computation | \|K_rot\| + 1 = 924 | 924 | PASS | rot/step3_linear.json |
| rows | sec:rot-computation | rows theta <= 3 Theta + rho0 = 1900: 3507 | 3507 | PASS | rot/step4_z1.json |
| shell_columns | sec:rot-computation | shell columns Theta < theta <= Theta + rho0: 738 | 738 | PASS | rot/step4_z1.json |
| block_columns | sec:rot-computation | block columns in K: 923 | 923 | PASS | rot/step4_z1.json |
| columns_in_C_rot | sec:rot-computation | D e_j lies in C_rot for every computed column j (exact) | exact | PASS | rot/step4_z1.json |
| Z1_lt_1 | thm:radii | Z1 < 1 | 0.046126373477524396 | PASS | rot/step4_z1.json |
| Z0_plus_Z1_lt_1 | thm:radii | Z0 + Z1 < 1 | 0.046126373477588284 | PASS | rot/step5_radii_certificate.json |
| p_r_min | eq:radii | p(r_min) < 0 | -2.5975804405961506E-17 | PASS | rot/step5_radii_certificate.json |
| p_r_max | eq:radii | p(r_max) < 0 | -3.6461090094630705E-8 | PASS | rot/step5_radii_certificate.json |
| p_r_min_decimal | eq:radii | p(r) < 0 at the decimal r_min (rounded up) | -2.5975804405961836E-17 | PASS | rot/step5_radii_certificate.json |
| p_r_max_decimal | eq:radii | p(r) < 0 at the decimal r_max (rounded down) | -3.6461090094637234E-8 | PASS | rot/step5_radii_certificate.json |
| values_Z0_plus_Z1 | eq:radii | Z0 + Z1 < 1, with Z0 and Z1 the largest of the upper bounds reported by the step JSONs, and the value of th... | 4.6126373477588285E-2 | PASS | derived |
| values_p_r_min | eq:radii | p(r_min) < 0: the reported upper bounds p_at_r_min, p_at_r_min_decimal and the values of the stored checks ... | -2.5975804405961506E-17 | PASS | derived |
| recomputed_p_r_min | eq:radii | p(r_min) = Z2(r_min) r_min^2 - (1 - Z0 - Z1) r_min + Y0 < 0, recomputed exactly at the exact radius r_min_e... | -2.5975804405961014E-17 | PASS | derived |
| values_p_r_max | eq:radii | p(r_max) < 0: the reported upper bounds p_at_r_max, p_at_r_max_decimal and the values of the stored checks ... | -3.6461090094630705E-8 | PASS | derived |
| recomputed_p_r_max | eq:radii | p(r_max) = Z2(r_max) r_max^2 - (1 - Z0 - Z1) r_max + Y0 < 0, recomputed exactly at the exact radius r_max_e... | -3.6461090094629538E-8 | PASS | derived |

## thm:rot: The torus of revolution Sigma_rot

Sigma_rot is a closed embedded shrinking torus of revolution with 1.85121667167 <= lambda(Sigma_rot) <= 1.85121667169.

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| delta_lt_sigma_bar | lem:perturbation | delta = r0/vartheta < sigma_bar (hypothesis of the lemma; then sigma_* > 0) | 4.2186272488920478E-15 | PASS | post/rot_step6_postprocessing.json |
| immersion | sec:rot-computation | min \|X*_x\| >= min\|Xbar_x\| - r0 > 0 | 0.14348691689872138 | PASS | post/rot_step6_postprocessing.json |
| entropy_lt_2 | eq:rot-entropy | E(U*) < 2 | ["1.8512166716771601", "1.85121667168... | PASS | post/rot_step6_postprocessing.json |
| rot_entropy_display | thm:rot | lambda(Sigma_rot) in [1.8512166716771601, 1.8512166716872252] (step 6), contained in [1.85121667167, 1.8512... | ["1.8512166716771601", "1.85121667168... | PASS | derived |
| values_delta_lt_sigma_bar | lem:perturbation | delta = r0_exact/vartheta_lower < sigma_bar_exact, and the value of the stored check delta_lt_sigma_bar < s... | 4.2186272488920480E-15 | PASS | derived |
| values_immersion | lem:embedded | min\|X_*,x\| >= min\|Xbar_x\| - r0 > 0, recomputed from immersion.min_Xbar_x_lower and r0_exact; the stored... | 1.4348691689872138E-1 | PASS | derived |
| values_entropy_lt_2 | lem:embedded | E(U_*) < 2 (hence Sigma is embedded): the upper ends of the enclosure entropy.F_Sigma and of the stored che... | 1.8512166716872252 | PASS | derived |

## cor:least: Sigma does not minimize entropy among genus-one shrinkers

lambda(Sigma) - lambda(Sigma_rot) >= 1.35064e-3 > 0.

| check | paper | statement | certified value | pass | source |
|---|---|---|---|---|---|
| rot_entropy_lt_D3 | thm:rot | E(U_rot) upper bound < E(U_*) lower bound (lambda(Sigma_rot) < lambda(Sigma)) | 0.0013506480838718 | PASS | post/step7_entropy_comparison.json |
| rot_entropy_lt_2 | lem:embedded | E(U_rot) < 2 | 1.8512166716872252 | PASS | post/step7_entropy_comparison.json |
| gap_lower_display | sec:rot | lambda(Sigma) - lambda(Sigma_rot) > 1.35064e-3 | 0.0013506480838718 | PASS | post/step7_entropy_comparison.json |
| gap_upper_display | sec:rot | lambda(Sigma) - lambda(Sigma_rot) <= 1.36287e-3 | 0.0013628536535933 | PASS | post/step7_entropy_comparison.json |
| gap_recomputed | thm:rot | lambda(Sigma) - lambda(Sigma_rot) >= lower(E(U_*)) - upper(E(U_rot)) >= 1.35064e-3, from the two step-6 cer... | 0.00135064808387 | PASS | derived |
| step7_inputs | thm:rot | step 7 compared the same enclosures as the two step-6 certificates | equal | PASS | derived |

## Consistency between the step certificates

| check | statement | value | pass |
|---|---|---|---|
| d3_r0 | step 6 (D3) used r0 = r_min of the existence certificate (exactly) | 8.1948870190792571E-9 | PASS |
| d3_ubar | existence certificate and step 6 refer to the same Ubar (sha256) | 2d18bb2ec3276ef0 | PASS |
| rot_r0 | step 6 (rot) used r0 >= r_min of the rotational existence certificate | 5.5798218604081895E-14 | PASS |
| rot_ubar | rotational existence certificate and step 6 refer to the same Ubar_rot | 530118ccac835975 | PASS |
| index_r | the index chain used r = r_min of the existence certificate | 8.1948870190792571E-9 | PASS |
| rot_step6_postprocessing.json_copy | rot/step6_postprocessing.json is identical to post/rot_step6_postprocessing.json | sha256 | PASS |
| rot_post_quantities.json_copy | rot/post_quantities.json is identical to post/rot_post_quantities.json | sha256 | PASS |
| rot_step7_entropy_comparison.json_copy | rot/step7_entropy_comparison.json is identical to post/step7_entropy_comparison.json | sha256 | PASS |
| d3_post_quantities.json_consistent | d3_post_quantities.json has the same checks as d3_step6_postprocessing.json | 4 | PASS |
| rot_post_quantities.json_consistent | rot_post_quantities.json has the same checks as rot_step6_postprocessing.json | 3 | PASS |
| manifest_existence | every file of existence/ listed in existence/MANIFEST.json has the recorded sha256, and every step JSON of ... | 8 files match | PASS |
| manifest_rot | every file of rot/ listed in rot/MANIFEST.json has the recorded sha256, and every step JSON of rot/ is listed | 13 files match | PASS |
| manifest_index | every file of index/ listed in index/MANIFEST.json has the recorded sha256, and every step JSON of index/ i... | 12 files match | PASS |
| manifest_post | every file of post/ listed in post/MANIFEST.json has the recorded sha256, and every step JSON of post/ is l... | 7 files match | PASS |

## Non-rigorous cross-checks (not used by the proof)

- sector_of_H (index/s5_float_checks.json): (NOT rigorous) H lies in sector A_ee -> A_ee
- sector_of_n_1 (index/s5_float_checks.json): (NOT rigorous) n_1 lies in sector E_e -> E_e
- sector_of_n_2 (index/s5_float_checks.json): (NOT rigorous) n_2 lies in sector E_e_sin -> E_e_sin
- sector_of_n_3 (index/s5_float_checks.json): (NOT rigorous) n_3 lies in sector A_eo -> A_eo
- sector_of_rot_e1 (index/s5_float_checks.json): (NOT rigorous) rot_e1 lies in sector E_o_sin -> E_o_sin
- sector_of_rot_e2 (index/s5_float_checks.json): (NOT rigorous) rot_e2 lies in sector E_o -> E_o
- sector_of_rot_e3 (index/s5_float_checks.json): (NOT rigorous) rot_e3 lies in sector A_oe -> A_oe

## Inputs

| file | sha256 | recorded in certificate | note |
|---|---|---|---|
| ubar_T250.json | 2d18bb2ec3276ef0... | 2d18bb2ec3276ef0... (match) | approximate zero Ubar of the D3 x Z2 problem (binary64 coefficients, read as exact dyadic rationals) |
| ubar_T500.json | 530118ccac835975... | 530118ccac835975... (match) | approximate zero Ubar_rot of the rotational problem |
| s3_AK.npy | 64ab50a2866cb11d... | 64ab50a2866cb11d... (match) | approximate inverse A_K of the rotational problem (binary64, used exactly) |
| g_K200.json | c7d8f05774f352fc... | c7d8f05774f352fc... (match) | trigonometric polynomial g ~ 1/|Xbar_x|^2 of the index computation (any g is admissible) |
| aprime_Ahat.npy | (not in reposito | 840069883a0cecc9... | integer matrix Ahat of the approximate inverse A' = diag(2^-S) Ahat (16.8 GB, archive; not in the repository) |
| aprime_S.npy | (not in reposito | 2947a839ad145276... | row exponents S of A' (archive) |

## Required checks

173 checks and flags are required (`assemble.REQUIRED`, `REQUIRED_FLAGS`); all are present and pass.

## Code

The step JSONs record the sha256 of the code files of their directory at run time. Comparison with this package: **consistent**.

- `existence/aprime_aprime.json`: recorded `ex_step2.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `ex_z0_tile.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `exdf.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `exlin.py` differs (USED by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `flintmat.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `kernel_int.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `make_aprime.py` differs (USED by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `prep_as.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `slurm/py.slurm` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `slurm/z0_tile.sh` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `test_kernel_int.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `z1_cols.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `z1_final.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `z1_lib.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)
- `existence/aprime_aprime.json`: recorded `z1_trigexact.py` differs (not imported by the writing step): aprime_aprime.json was written when the published A' was constructed (an input of this run)

<details><summary>sha256 of every code file</summary>

```
e810133bf584ecda1b7ddb940259d24593b2f471121de9e41b358d3302b2bf2c  existence/INTERFACE.md
5f75cf92d6bcfce156018baaaf7a80fd4e0212fbedfa74144e9962a1c8a518d9  existence/ex_alpha.py
e823ee9cb5f2e56453f9ee4f03169b246f924e8355816d6c66ddab708d7fb7c0  existence/ex_radii.py
0bae93a1b385739cc8fa398632ff1a22caa362a28590088a998ef7453a5f8cd5  existence/ex_step2.py
42c129459d0c77c9756b51a53649d365677e02fdf8a3fbf5eaf098a91b845242  existence/ex_z0_reduce.py
6b845c5ec387829489b10f64d9afae5174902b42dfced89482c544c1367e083d  existence/ex_z0_tile.py
c39754e3c6c2721e19e941dba9d4ec2708ea543ba5f7aed1cc0d4391615c5c9d  existence/exdf.py
41e7440c89b633abebda9e867cb453239ec909d979039ba6482913e71e4ef3a7  existence/exlin.py
6d6e6ed4ebe74596e4f7a838dc69ace0ede74f419b0e9f3c6e2822705c503e7c  existence/flintmat.py
8a2831280afff276c53e8df0d6de03c675d4569aee0a90c89d13786567632cb0  existence/kernel_int.py
9a68769c1a20316401f89e1a64b1349e18f5cfdd35a7fdd2479c231859ff4c7b  existence/make_ak_float.py
bb8ef264fa0700bfffa9e292cd63053b0f6e3b7b82d909feb4bc0790b53d5bd1  existence/make_aprime.py
d62404e66da103548c7e7e9268548aae07d78d08c3b23dbac40fa4c7e4937f18  existence/make_manifest_exact.py
061b9b5d1b7053dc193e55f5f5e1f5d18cea727b8043cc4a0694e9031e100a90  existence/prep_as.py
bcde6d802e2b739ca7213b19fe87cee194f0bcb5bd7a844e9092f0500c16b890  existence/slurm/py.slurm
30b7de410208eb6deef868291f225a9a90a6d29faea10025f7bb30397c3837e5  existence/slurm/z0_tile.sh
c20d5796c5b05857d16910081f7d52eaa04486f5b0e4937da53c827d64e821cf  existence/test_kernel_cols.py
f7134cfc9084a6b5ba93005d342142f6f6375861d5872f171f13d11331577117  existence/test_kernel_int.py
74b3aab4560e0e283b47cba66fb63128ee2ef62f01533476ee043059f97aa1a6  existence/tests/bench_flintmat.py
dee05616f811623a9fcfddae1fa93ef35a313881108641b126a13c8eba1174b3  existence/z1_cols.py
9e526f18509fbbeda1ae838678ed717f80ef0d0512231089a7b31dad31488a65  existence/z1_final.py
93cf9b203b7d442bb42b87d77dfb5516a02e640f805d973dbeb46500b900335b  existence/z1_lib.py
020059845add31a1cb0f34984bb00e50b9948587336f32e6e31e1beada16c7f6  existence/z1_run.slurm
ec18669762496b6be22bf57759d116793ae39bdbcc92ba2dcf8329f6f43cb7a4  existence/z1_trigexact.py
a153cfc795908bbd42f3bfcec87fbd13af453d3443ddb9c76c858014fdacdc4f  post/README.md
d909868d6a4285d5c43540172a819375ae8e9bf141f7cd9589c30ab64065fc3a  post/post.py
d65e4a4a95f5e8f6baede9dbe8b967e68cd1656b5187ab838ebeadf82cd955dd  post/postlib.py
ab943652a7b0038d882544af95d47e1066d671e30b8136741a2db13d56ebf805  post/run_all.sh
7b08686e3a216f59cbbfcd358f67e8741b6aedaf3c636cf45623e3ed32adb4a6  post/run_post.slurm
678211af7fbba0b1c0b23834577cf0e4cd1321fcfcb3e54cca18eab4b69e469e  rot/README.md
b7bf98e3098261625c47b41d8492ab449b2fabbd919e04be79995a7acd354a8f  rot/check_all.py
623c4b6ffc9afa924e90def148fe60c9bcdd2d4e4e17da66d0e7a2289f74e1ba  rot/columns.py
5200cf1b075395fe027103ddcae2b583b47a128c6112d1d020b1402a3b1c261c  rot/exactlib.py
306b4af229c8c3c2deb3aec52f802f5bc390347550acb8e5bbd0995435b8050f  rot/make_manifest.py
37630e69c7ada0435b6e4fc9fc08ec0e5c7f6ab6761d938d2792795fcc49edab  rot/rotlib.py
bd03b6649caa895056152bff8f159aa3f00b6cbbbfc341ba4ae70fce7a41efb5  rot/run_chain.sh
27e42c74313f09a1c0f56b8e7b3c61f3ffce42d4ef5c5062bccdc7f9fb8af678  rot/run_rot.slurm
f6a89ed49cf370d51b3049eff6cdeaa58a4441a633234c0ea47fce543fb36431  rot/step2_exact.py
5faa812b2e5fa3017d4f5ed355fb178eec8b7995ecf0260323bac0eb641bcdab  rot/step3_linear.py
0d3d4aa3a97aea4e677ddb745bc22cd66dc170af560d300e52a008ccbc0c8aec  rot/step4_z1.py
9b120713827567510e2968aa557091f6c1deba21e924531b08aa17e94ae88aaa  rot/step5_radii.py
3d99c920c9c4ebf187f23649db2986838dedf48efad39ff5311ffefe0d5d48ae  rot/step7_compare.py
166a5eb14edd3ea6819a4effc3ab58c42ef7fdbbe72d64320bad4f68df37378b  index/README.md
ed624bd440067c4a80deb724cbf915a5d44efdf9b0c49b9690bc71b367e17788  index/common_idx.py
ca9fb347ac982f037df739231061d0665d2346cb55b171e5f938fb1908a23ddc  index/compare_old.py
28337d37c8e92189942d1c433f83cf8aff63ce25e71953ef13e07c0ca22e787d  index/envinfo.py
1f2ebe175e8a8dc03c62962cee8f2ae06ded9137c56e371d90236a2a866841bb  index/existence_cert.py
2a14f0acdd7b9411114afedb92804dfe0d0ae38caced5d39aa4e44f5d3561186  index/fgeom.py
f1861f7f416ba505c260eb27d258afa94367f15284aba023616094ea9b3ba335  index/run.slurm
2cb9ad5371415e82e75bbaeb2ea586474c2dc83d28ed74be0b8bf30598720e88  index/s1_g.py
4acf63bde5b19851b8a58c57414c451d67d9f71afcddc25e17706f9cfb020464  index/s2_exact.py
addfd56f7bbd85c2656a3668d2e7e20fda2748aaa04d3d705ddcf1b4de1972b7  index/s3_eps.py
ab061ca0dc14e786e38e3b376fb9b28c66b642a2bb1133ed0d987e93e87c7529  index/s4_sectors.py
0d8cf069d3e81099afe68fbb2d2c675b195f5ea500f0e7aead55612ed2b85eaa  index/s5_float_checks.py
62b9d5f16b81d46ab9d4d1a7a3d7b7636f7eb9f8adb01b7f9004b6ae73662527  index/s6_final.py
ac393489f717e108ec826138ac2421e7faeb1a123f2a76e4cc13c8f492e6726c  index/submit_chain.sh
421ed8f3f9bf5f63ede07255024c8a1f1e1400dc4935b1459573ae2f8e569efe  rigorous/common.py
1710e7934bcaf4620af3a79ff76906508f0ed1b144ce9d1ae1513e3fff2e970e  rigorous/exact.py
9c0503801217141cfe71a712a31c3ef570688437768051f50ff6fe4685120988  __init__.py
c804c4af52b4765161d8bb37eb3a7a13566feb7493f757554ba201a1a322f432  assemble.py
673a5639ab9101474cef6705e1b66ea125746e9983c775bdd30283794763bf53  hashes.py
05cc5c812c1651227bdbee31e4a54da2cfebf5f4e94a960e25c33a5431299cfb  quantities.py
ef9f3d294f0bc0787859856bd1b2b7aedd5a2b416b038d76362fa1aa08535ba0  verify.py
```
</details>

## Environment

```
{
 "assembled_with": {
  "python": "3.9.6",
  "platform": "macOS-26.7.3-arm64-arm-64bit",
  "python_flint": "0.6.0",
  "numpy": "2.0.2",
  "scipy": "1.13.1",
  "mpmath": "1.3.0",
  "numba": null
 },
 "index_run": {
  "python": "3.12.4 | packaged by Anaconda, Inc. | (main, Jun 18 2024, 15:12:24) [GCC 11.2.0]",
  "platform": "Linux-5.14.0-741.27.1.el9_9.x86_64-x86_64-with-glibc2.34",
  "numpy": "2.5.4",
  "scipy": "1.18.1",
  "mpmath": "1.4.1",
  "python_flint": "0.9.0",
  "flint_versions": {
   "flint": "3.6.0",
   "python_flint": "0.9.0"
  },
  "cpu": "\t: Intel(R) Xeon(R) Gold 6242R CPU @ 3.10GHz"
 },
 "step_flint_versions": {
  "{\"flint\": \"3.6.0\", \"python_flint\": \"0.9.0\"}": 30
 }
}
```

## Verdict

**ALL 176 CHECKS PASS: prop:existence, thm:main (1)-(3), thm:index, cor:gap, prop:rot-existence, thm:rot and cor:least are certified by the computation.**
