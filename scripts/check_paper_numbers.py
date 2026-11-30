"""Check the numbers stated in the paper against the assembled certificate (report only; the .tex is never modified).

    python scripts/check_paper_numbers.py PATH/TO/shrinking_torus.tex certificates/CERTIFICATE.json [--out REPORT.md]

The numbers are located in the LaTeX source by the label of their table (tab:bounds, tab:post, tab:eps, tab:sectors,
tab:rot-bounds; row given by its first cell) or by a short regular expression around a displayed constant.  Each number
is compared with the named certified quantity of CERTIFICATE.json (key "quantities") in the direction of the claim:

  ub    the paper states an upper bound P:          holds iff P >= certified upper bound
  lb    the paper states a lower bound P:           holds iff P <= certified lower bound
  enc   the paper states an enclosure [a, b]:       holds iff a <= certified lower and certified upper <= b
  pm    the paper states c +- r:                    holds iff c - r <= certified lower and certified upper <= c + r
  eq    an exact number (count, dyadic, binary64 input, radius at which p < 0 was verified): holds iff equal
  rmin  a radius of existence: holds iff P >= certified r_min; the displays of p(r_min), Z2(r_min) refer to the
        certified decimal, so any other value is reported as "update"
  rmax  a radius of uniqueness: holds iff P <= certified r_max (same remark)

A number that holds is also tested for tightness at its own number of significant digits: e.g. an upper bound P with k
significant digits "could be tightened" if the certified bound rounded upward to k digits is smaller than P.
Numbers that describe the old floating-point error analysis and have no counterpart in the float-free computation are
listed separately.  Exit status 0 iff every located number holds.  Standard library only.
"""
import argparse, decimal, json, re, sys
from fractions import Fraction as Fr

# ------------------------------------------------------------------------------------------------ the numbers
# (id, locator, quantity, relation[, note])
#   locator: ('row', table_label, first_cell, k)  k-th number in the second cell (tables with 2 columns)
#            ('cell', table_label, first_cell, col) number in column col (tab:sectors)
#            ('re', regex)  regex with one group (number) or two groups (interval endpoints); must match exactly once
T = 'row'
SPEC = [
    # --- Theorem statements (Section 1)
    ('thm:main (2) entropy', ('re', r'\|\\lambda\(\\Sigma\)-(1\.8525734)\|\\leq (6\.2\\cdot10\^\{-6\})'), 'P.E_star', 'pm'),
    ('thm:main (3) c', ('re', r'\|c-(0\.93006727552)\|\\leq (8\\cdot 10\^\{-11\})'), 'P.c_star', 'pm'),
    ('thm:index index', ('re', r'The operator \$L\$ has exactly \$(\d+)\$ negative eigenvalues'), 'I.index', 'eq'),
    ('cor:gap', ('re', r'modulus at least \$(1\.07\\cdot10\^\{-3\})\$'), 'D.gap', 'lb'),
    ('thm:rot entropy', ('re', r'(1\.85121667167)\\leq\\lambda\(\\Sigma_\{\\mathrm\{rot\}\}\)\\leq(1\.85121667169)'), 'R.E_star', 'enc'),
    ('entropy gap (intro)', ('re', r'\\lambda\(\\Sigma\)-\\lambda\(\\Sigma_\{\\mathrm\{rot\}\}\)\\geq(1\.35064\\cdot10\^\{-3\})\.\n'),
     'R.gap_lower', 'lb'),
    # --- prop:existence and Section 4
    ('prop:existence r_min', ('re', r'r_\{\\min\}=([0-9.]+\\cdot10\^\{-?\d+\}),\\qquad r_\{\\max\}'), 'E.r_min', 'rmin'),
    ('prop:existence r_max', ('re', r'r_\{\\max\}=([0-9.]+\\cdot10\^\{-?\d+\})\.'), 'E.r_max', 'rmax'),
    ('sigma_bar', ('re', r'\\bar\\sigma=([0-9.]+)\n'), 'E.sigma_bar', 'eq'),
    ('vartheta (eq:vartheta)', ('re', r'\\vartheta=([0-9.]+),'), 'E.vartheta', 'eq'),
    ('|K| W-indices', ('re', r'contains \$(\d+)\$ indices of the form \$\(W'), 'E.K_W', 'eq'),
    ('|K| 3-indices', ('re', r'and \$(\d+)\$ indices of the form \$\(3'), 'E.K_3', 'eq'),
    ('unknowns', ('re', r'so that the truncated problem has \$(\d+)\$ unknowns'), 'E.unknowns', 'eq'),
    ('Theta_0', ('re', r'and \$m_p\$ for \$\\Theta_0=(\d+)\$'), 'E.rho0', 'eq'),
    ('block columns', ('re', r'are computed for the \$(\d+)\$ indices \$i\\in K\$'), 'E.block_columns', 'eq'),
    ('residual indices theta<=3Theta', ('re', r'for all \$(\d+)\$ indices \$i\$ with \$\\theta_i\\leq3\\Theta\$'), 'E.nR3', 'eq'),
    ('eta(Ubar)', ('re', r'(5\.0974\\cdot10\^\{-17\})\\leq\\eta\(\\bar U\)\\leq(5\.0975\\cdot10\^\{-17\})'), 'E.eta', 'enc'),
    ('Y0 block part', ('re', r'contribute at most \$([0-9.]+\\cdot10\^\{-13\})\$'), 'E.Y0_block', 'ub'),
    ('Y0 tail part', ('re', r'outside \$K\$ contribute at most \$([0-9.]+\\cdot10\^\{-9\})\$'), 'E.Y0_tail', 'ub'),
    ('shell columns', ('re', r'for the \$(\d+)\$ indices with \$\\Theta<\\theta_i'), 'E.shell_columns', 'eq'),
    ('p(r_min)', ('re', r'p\(r_\{\\min\}\)\\leq(-[0-9.]+\\cdot10\^\{-13\})'), 'E.p_rmin', 'ub'),
    ('p(r_max)', ('re', r'p\(r_\{\\max\}\)\\leq(-[0-9.]+\\cdot10\^\{-10\})'), 'E.p_rmax', 'ub'),
    ('tab:bounds b0', (T, 'tab:bounds', r'$b_0$, $b_1$, $b_2$', 0), 'E.b0', 'ub'),
    ('tab:bounds b1', (T, 'tab:bounds', r'$b_0$, $b_1$, $b_2$', 1), 'E.b1', 'ub'),
    ('tab:bounds b2', (T, 'tab:bounds', r'$b_0$, $b_1$, $b_2$', 2), 'E.b2', 'ub'),
    ('tab:bounds |M0|', (T, 'tab:bounds', r'$\|M_0\|$, $\|M_1\|$, $\|M_2\|$', 0), 'E.M0', 'ub'),
    ('tab:bounds |M1|', (T, 'tab:bounds', r'$\|M_0\|$, $\|M_1\|$, $\|M_2\|$', 1), 'E.M1', 'ub'),
    ('tab:bounds |M2|', (T, 'tab:bounds', r'$\|M_0\|$, $\|M_1\|$, $\|M_2\|$', 2), 'E.M2', 'ub'),
    ('tab:bounds m0', (T, 'tab:bounds', r'$m_0$', 0), 'E.m0', 'ub'),
    ('tab:bounds m1', (T, 'tab:bounds', r'$m_1$', 0), 'E.m1', 'ub'),
    ('tab:bounds m2', (T, 'tab:bounds', r'$m_2$', 0), 'E.m2', 'ub'),
    ('tab:bounds tau', (T, 'tab:bounds', r'$\tau$, $\bar\sigma^{1/2}$', 0), 'E.tau', 'ub'),
    ('tab:bounds sigma^1/2', (T, 'tab:bounds', r'$\tau$, $\bar\sigma^{1/2}$', 1), 'E.sqrt_sigma', 'ub'),
    ('tab:bounds Y0', (T, 'tab:bounds', r'$Y_0$', 0), 'E.Y0', 'ub'),
    ('tab:bounds Z0', (T, 'tab:bounds', r'$Z_0$', 0), 'E.Z0', 'ub'),
    ('tab:bounds alpha_eta', (T, 'tab:bounds', r'$\alpha_\eta$', 0), 'E.alpha_eta', 'ub'),
    ('tab:bounds alpha_max', (T, 'tab:bounds', r'$\alpha_{\max}$, $\alpha_{tt}$', 0), 'E.alpha_max', 'ub'),
    ('tab:bounds alpha_tt', (T, 'tab:bounds', r'$\alpha_{\max}$, $\alpha_{tt}$', 1), 'E.alpha_tt', 'ub'),
    ('tab:bounds c_sigma', (T, 'tab:bounds', r'$c_\sigma$', 0), 'E.c_sigma', 'ub'),
    ('tab:bounds block max', (T, 'tab:bounds', r'$\max\{c_i : i\in K\}$', 0), 'E.Z1_block', 'ub'),
    ('tab:bounds shell max', (T, 'tab:bounds', r"$\max\{c_i : \Theta<\theta_i\leq\Theta'\}$", 0), 'E.Z1_shell', 'ub'),
    ('tab:bounds Z1_far', (T, 'tab:bounds', r'$Z_1^{\mathrm{far}}$', 0), 'E.Z1_far', 'ub'),
    ('tab:bounds Z1', (T, 'tab:bounds', r'$Z_1$', 0), 'E.Z1', 'ub'),
    ('tab:bounds Z2(r_min)', (T, 'tab:bounds', r'$Z_2(r_{\min})$, $Z_2(r_{\max})$', 0), 'E.Z2_rmin', 'ub'),
    ('tab:bounds Z2(r_max)', (T, 'tab:bounds', r'$Z_2(r_{\min})$, $Z_2(r_{\max})$', 1), 'E.Z2_rmax', 'ub'),
    ('tab:bounds caption Theta_+', ('re', r'In addition \$\\Theta_\+\\geq(250\.\d+)\$'), 'E.Theta_plus', 'lb'),
    ('prop:cap-existence Theta_+', ('re', r'and \$\\Theta_\+\\geq(250\.\d+)\$\. Moreover'), 'E.Theta_plus', 'lb'),
    # --- sec:post and tab:post
    ('grid points', ('re', r'on a grid of \$(\d+)\\times\d+\$ points of this domain'), 'P.nodes_x', 'eq'),
    ('grid points t', ('re', r'on a grid of \$\d+\\times(\d+)\$ points of this domain'), 'P.nodes_t', 'eq'),
    ('min over grid', ('re', r'The minimum over the grid is at least \$([0-9.]+)\$'), 'P.min_grid', 'lb'),
    ('grid remainder', ('re', r'the sum of the last two terms is at most \$([0-9.]+)\$'), 'P.lipschitz', 'ub'),
    ('tab:post min|Xbar_x|', (T, 'tab:post', r'$\min_{\mathbb{T}^2}|\bar X_x|$', 0), 'P.min_Xbar_x', 'lb'),
    ('tab:post sup|Xbar|', (T, 'tab:post', r'$\sup_{\mathbb{T}^2}|\bar X|$', 0), 'P.sup_Xbar', 'ub'),
    ('tab:post sup|Xbar_x|', (T, 'tab:post', r'$\sup_{\mathbb{T}^2}|\bar X_x|$', 0), 'P.sup_Xbar_x', 'ub'),
    ('tab:post E(Ubar)', (T, 'tab:post', r'$\mathcal{E}(\bar U)$', 0), 'P.E_Ubar', 'pm'),
    ('tab:post J3(Ubar)', (T, 'tab:post', r'$\mathcal{J}_3(\bar U)$', 0), 'P.J3_Ubar', 'pm'),
    # --- sec:geometry
    ('eq:pointwise |s|', ('re', r'\|s\|\\leq\\frac\{r_0\}\{\\vartheta\}\\leq([0-9.]+\\cdot10\^\{-10\})'), 'P.delta', 'ub'),
    ('immersion 0.1093', ('re', r'\\geq\|\\bar X_x\|-\|\\xi_x\|\\geq([0-9.]+)-r_0>0'), 'P.min_Xbar_x', 'lb'),
    ('kappa', ('re', r'we find \$\\kappa\\leq([0-9.]+)\$'), 'P.kappa', 'ub'),
    ('|E(U*)-E(Ubar)|', ('re', r'\|\\mathcal\{E\}\(U_\*\)-\\mathcal\{E\}\(\\bar U\)\|\\leq([0-9.]+\\cdot10\^\{-6\})'), 'P.dE', 'ub'),
    ('|J3(U*)-J3(Ubar)|', ('re', r'\|\\mathcal\{J\}_3\(U_\*\)-\\mathcal\{J\}_3\(\\bar U\)\|\\leq([0-9.]+\\cdot10\^\{-3\})'), 'P.dJ', 'ub'),
    ('eq:FI entropy', ('re', r'\|\\mathcal\{E\}\(U_\*\)-(1\.8525734)\|\\leq(6\.2\\cdot10\^\{-6\})'), 'P.E_star', 'pm'),
    ('eq:FI J3', ('re', r'\|\\mathcal\{J\}_3\(U_\*\)\+(21\.2233)\|\\leq(9\.7\\cdot10\^\{-3\})'), 'P.J3_star', 'pm_neg'),
    ('eq:ball-enclosures E', ('re', r'\\mathcal\{E\}\(U_\*\)\\in\[([0-9.]+),\\,([0-9.]+)\]'), 'P.E_star', 'enc'),
    ('eq:ball-enclosures J3', ('re', r'\\mathcal\{J\}_3\(U_\*\)\\in\[(-[0-9.]+),\\,(-[0-9.]+)\]'), 'P.J3_star', 'enc'),
    ('|c - sigma^-1/2|', ('re', r'\|c-\\bar\\sigma\^\{-1/2\}\|\\leq\\frac12\(\\bar\\sigma-\\delta\)\^\{-3/2\}\\delta\\leq([0-9.]+\\cdot10\^\{-11\})'),
     'P.dc', 'ub'),
    ('|sigma^-1/2 - 0.93006727552|', ('re', r'\|\\bar\\sigma\^\{-1/2\}-(0\.93006727552)\|\\leq\s*((?:[0-9.]+\\cdot\s*)?10\^\{-\d+\})'),
     'P.sigma_rsqrt', 'pm'),
    # --- Morse index (sec:index-computation)
    ('V_0 nonzero coefficients', ('re', r'The polynomial \$V_0\$ has \$([0-9\\,]+)\$ nonzero coefficients'), 'I.Vtrig_nonzero', 'eq'),
    ('Theta_V', ('re', r'The truncation in \\eqref\{eq:V0\} is \$\\Theta_V=(\d+)\$'), 'I.K_V', 'eq'),
    ('tab:eps |N(Ubar)|', (T, 'tab:eps', r'$|\mathcal{N}(\bar U)|_{1}$', 0), 'I.nu0', 'ub'),
    ('tab:eps |N2|', (T, 'tab:eps', r'$|\mathcal{N}_2(\bar X)|_{1}$, $|\bar X_{tt}|_{1}$', 0), 'I.n2', 'ub'),
    ('tab:eps |X_tt|', (T, 'tab:eps', r'$|\mathcal{N}_2(\bar X)|_{1}$, $|\bar X_{tt}|_{1}$', 1), 'I.btt', 'ub'),
    ('tab:eps rho_bar', (T, 'tab:eps', r'$\bar\varrho$', 0), 'I.rho_bar', 'ub'),
    ('tab:eps varsigma0', (T, 'tab:eps', r'$\varsigma_0$, $\varsigma_1$', 0), 'I.gamma0', 'ub'),
    ('tab:eps varsigma1', (T, 'tab:eps', r'$\varsigma_0$, $\varsigma_1$', 1), 'I.gamma1', 'ub'),
    ('tab:eps varsigma_xx', (T, 'tab:eps', r'$\varsigma_{xx}$, $\varsigma_{xt}$, $\varsigma_{tt}$', 0), 'I.gamma_xx', 'ub'),
    ('tab:eps varsigma_xt', (T, 'tab:eps', r'$\varsigma_{xx}$, $\varsigma_{xt}$, $\varsigma_{tt}$', 1), 'I.gamma_xt', 'ub'),
    ('tab:eps varsigma_tt', (T, 'tab:eps', r'$\varsigma_{xx}$, $\varsigma_{xt}$, $\varsigma_{tt}$', 2), 'I.gamma_tt', 'ub'),
    ('tab:eps q1', (T, 'tab:eps', r'$q_1$, $q_2$', 0), 'I.pi1', 'ub'),
    ('tab:eps q2', (T, 'tab:eps', r'$q_1$, $q_2$', 1), 'I.pi2', 'ub'),
    ('tab:eps q_P', (T, 'tab:eps', r'$q_{\mathcal{P}}$, $q_{xt}$, $q_{tt}$', 0), 'I.d2', 'ub'),
    ('tab:eps q_xt', (T, 'tab:eps', r'$q_{\mathcal{P}}$, $q_{xt}$, $q_{tt}$', 1), 'I.d_xt', 'ub'),
    ('tab:eps q_tt', (T, 'tab:eps', r'$q_{\mathcal{P}}$, $q_{xt}$, $q_{tt}$', 2), 'I.d_tt', 'ub'),
    ('tab:eps t_V', (T, 'tab:eps', r'$t_V$', 0), 'I.t_V', 'ub'),
    ('tab:eps |V0|', (T, 'tab:eps', r'$|V_0|_{1}$', 0), 'I.V0_l1', 'ub'),
    ('tab:eps eps_Delta', (T, 'tab:eps', r'$\varepsilon_\Delta$', 0), 'I.eps_Delta', 'ub'),
    ('tab:eps rho', (T, 'tab:eps', r'$\varrho$', 0), 'I.rho', 'ub'),
    ('tab:eps eps1', (T, 'tab:eps', r'$\varepsilon_1$', 0), 'I.eps1', 'ub'),
    ('tab:eps eps2', (T, 'tab:eps', r'$\varepsilon_2$', 0), 'I.eps2', 'ub'),
    ('tab:eps eps3', (T, 'tab:eps', r'$\varepsilon_3$', 0), 'I.eps3', 'ub'),
    ('tab:eps eps4', (T, 'tab:eps', r'$\varepsilon_4$', 0), 'I.eps4', 'ub'),
    ('tab:eps eps_V', (T, 'tab:eps', r'$\varepsilon_V$', 0), 'I.eps_V', 'ub'),
    ('tab:eps varpi', (T, 'tab:eps', r'$\varpi$', 0), 'I.varpi', 'ub'),
    ('Omega^2-|V0|-nu > 2193', ('re', r'\\Omega\^2-\|V_0\|_\{1\}-\\nu_s>(\d+)\$'), 'I.min_d_room', 'lb'),
    ('d', ('re', r'\\Omega=48,\\qquad d=(\d+)'), 'I.d', 'eq'),
    ('dominance margin', ('re', r'exceeds the right side by at least \$([0-9.]+)\$'), 'I.min_margin', 'lb'),
] + [
    (f'tab:sectors {lab} {col}', ('cell', 'tab:sectors', lab, k), f'I.{s}.{key}', rel)
    for s, lab in (('A_ee', "$A_1'$"), ('A_oe', "$A_2'$"), ('A_eo', "$A_2''$"), ('A_oo', "$A_1''$"),
                   ('E_e', r"$E'_{\mathrm{c}}$"), ('E_o', r"$E''_{\mathrm{c}}$"))
    for k, col, key, rel in ((1, 'order', 'dim', 'eq'), (2, 'nu', 'nu', 'eq'), (3, 'delta', 'delta_lower', 'lb'),
                             (4, 'n-(A+)', 'count_upper', 'eq'), (5, 'n-(A-)', 'count_lower', 'eq'), (6, 'm', 'm', 'eq'),
                             (7, 'z', 'z', 'eq'))
] + [
    ('index sum', ('re', r'n_-\(\\mathcal\{S\}_\*\)=3\+0\+1\+0\+2\\cdot3\+2\\cdot0=(\d+)'), 'I.index', 'eq'),
    ('nullity sum', ('re', r'\\dim\\ker\\mathcal\{S\}_\*=0\+1\+0\+0\+2\\cdot0\+2\\cdot1=(\d+)'), 'I.nullity', 'eq'),
    ('cor:gap ell_max', ('re', r'\\leq\\big\(\\sup_\{\\mathbb\{T\}\^2\}\|\\bar X_x\|\+r_0\\big\)\^2\\leq([0-9]+\.[0-9]+)'), 'D.ell_max', 'ub'),
    ('cor:gap delta_s >=', ('re', r'gives \$\\delta_s\\geq([0-9.]+)\$ in all six sectors'), 'I.delta_min', 'lb'),
    ('cor:gap final', ('re', r'\\frac\{[0-9.]+\}\{[0-9.]+\}>(1\.07\\cdot10\^\{-3\})'), 'D.gap', 'lb'),
    # --- rotational torus (sec:rot-computation)
    ('sigma_bar_rot', ('re', r'\\bar\\sigma_\{\\mathrm\{rot\}\}=([0-9.]+),'), 'R.sigma_bar', 'eq'),
    ('vartheta_rot', ('re', r'\\vartheta_\{\\mathrm\{rot\}\}=([0-9.]+)\.'), 'R.vartheta', 'eq'),
    ('unknowns rot', ('re', r'so the truncated problem has \$(\d+)\$ unknowns'), 'R.unknowns', 'eq'),
    ('eta(Ubar_rot)', ('re', r'(2\.1823\\cdot10\^\{-16\})\\leq\\eta\(\\bar U_\{\\mathrm\{rot\}\}\)\\leq(2\.1824\\cdot10\^\{-16\})'),
     'R.eta', 'enc'),
    ('shell columns rot', ('re', r'and for the \$(\d+)\$ indices in \$\\mathcal\{I\}_\{\\mathrm\{rot\}\}\$ with'), 'R.shell_columns', 'eq'),
    ('rows rot', ('re', r'the rows which occur are the \$(\d+)\$ indices'), 'R.rows', 'eq'),
    ('r_min rot', ('re', r'r\^\{\\mathrm\{rot\}\}_\{\\min\}=([0-9.]+\\cdot10\^\{-?\d+\}),'), 'R.r_min', 'rmin'),
    ('r_max rot', ('re', r'r\^\{\\mathrm\{rot\}\}_\{\\max\}=([0-9.]+\\cdot10\^\{-?\d+\})[,.]'), 'R.r_max', 'rmax'),
    ('p(r_min rot)', ('re', r'p\(r\^\{\\mathrm\{rot\}\}_\{\\min\}\)\\leq(-[0-9.]+\\cdot10\^\{-17\})'), 'R.p_rmin', 'ub'),
    ('p(r_max rot)', ('re', r'p\(r\^\{\\mathrm\{rot\}\}_\{\\max\}\)\\leq(-[0-9.]+\\cdot10\^\{-8\})'), 'R.p_rmax', 'ub'),
    ('tab:rot-bounds b0', (T, 'tab:rot-bounds', r'$b_0$, $b_1$, $b_2$', 0), 'R.b0', 'ub'),
    ('tab:rot-bounds b1', (T, 'tab:rot-bounds', r'$b_0$, $b_1$, $b_2$', 1), 'R.b1', 'ub'),
    ('tab:rot-bounds b2', (T, 'tab:rot-bounds', r'$b_0$, $b_1$, $b_2$', 2), 'R.b2', 'ub'),
    ('tab:rot-bounds |M0|', (T, 'tab:rot-bounds', r'$\|M_0\|$, $\|M_1\|$, $\|M_2\|$', 0), 'R.M0', 'ub'),
    ('tab:rot-bounds |M1|', (T, 'tab:rot-bounds', r'$\|M_0\|$, $\|M_1\|$, $\|M_2\|$', 1), 'R.M1', 'ub'),
    ('tab:rot-bounds |M2|', (T, 'tab:rot-bounds', r'$\|M_0\|$, $\|M_1\|$, $\|M_2\|$', 2), 'R.M2', 'ub'),
    ('tab:rot-bounds m0', (T, 'tab:rot-bounds', r'$m_0$', 0), 'R.m0', 'ub'),
    ('tab:rot-bounds m1', (T, 'tab:rot-bounds', r'$m_1$', 0), 'R.m1', 'ub'),
    ('tab:rot-bounds m2', (T, 'tab:rot-bounds', r'$m_2$', 0), 'R.m2', 'ub'),
    ('tab:rot-bounds tau', (T, 'tab:rot-bounds', r'$\tau$, $\bar\sigma_{\mathrm{rot}}^{1/2}$', 0), 'R.tau', 'ub'),
    ('tab:rot-bounds sigma^1/2', (T, 'tab:rot-bounds', r'$\tau$, $\bar\sigma_{\mathrm{rot}}^{1/2}$', 1), 'R.sqrt_sigma', 'ub'),
    ('tab:rot-bounds Y0', (T, 'tab:rot-bounds', r'$Y_0$', 0), 'R.Y0', 'ub'),
    ('tab:rot-bounds Z0', (T, 'tab:rot-bounds', r'$Z_0$', 0), 'R.Z0', 'ub'),
    ('tab:rot-bounds alpha_eta', (T, 'tab:rot-bounds', r'$\alpha_\eta$', 0), 'R.alpha_eta', 'ub'),
    ('tab:rot-bounds alpha_max', (T, 'tab:rot-bounds', r'$\alpha_{\max}$, $\alpha_{tt}$', 0), 'R.alpha_max', 'ub'),
    ('tab:rot-bounds alpha_tt', (T, 'tab:rot-bounds', r'$\alpha_{\max}$, $\alpha_{tt}$', 1), 'R.alpha_tt', 'ub'),
    ('tab:rot-bounds c_sigma', (T, 'tab:rot-bounds', r'$c_\sigma$', 0), 'R.c_sigma', 'ub'),
    ('tab:rot-bounds block max', (T, 'tab:rot-bounds', r'$\max\{c_i : i\in K_{\mathrm{rot}}\}$', 0), 'R.Z1_block', 'ub'),
    ('tab:rot-bounds shell max', (T, 'tab:rot-bounds', r"$\max\{c_i : \Theta_{\mathrm{rot}}<\theta_i\leq\Theta'\}$", 0),
     'R.Z1_shell', 'ub'),
    ('tab:rot-bounds Z1_far', (T, 'tab:rot-bounds', r'$Z_1^{\mathrm{far}}$', 0), 'R.Z1_far', 'ub'),
    ('tab:rot-bounds Z1', (T, 'tab:rot-bounds', r'$Z_1$', 0), 'R.Z1', 'ub'),
    ('tab:rot-bounds Z2(r_min)', (T, 'tab:rot-bounds', r'$Z_2(r^{\mathrm{rot}}_{\min})$, $Z_2(r^{\mathrm{rot}}_{\max})$', 0),
     'R.Z2_rmin', 'ub'),
    ('tab:rot-bounds Z2(r_max)', (T, 'tab:rot-bounds', r'$Z_2(r^{\mathrm{rot}}_{\min})$, $Z_2(r^{\mathrm{rot}}_{\max})$', 1),
     'R.Z2_rmax', 'ub'),
    ('tab:rot-bounds caption Theta_+', ('re', r'In addition \$\\Theta_\+\\geq(500\.\d+)\$'), 'R.Theta_plus', 'lb'),
    ('prop:cap-rot Theta_+', ('re', r'Table~\\ref\{tab:rot-bounds\}, \$\\Theta_\+\\geq(500\.\d+)\$'), 'R.Theta_plus', 'lb'),
    ('rot grid points', ('re', r'with a grid of \$(\d+)\\times\d+\$ points'), 'R.nodes_x', 'eq'),
    ('rot grid points t', ('re', r'with a grid of \$\d+\\times(\d+)\$ points'), 'R.nodes_t', 'eq'),
    ('rot min|X_x|', ('re', r'\\min_\{\\mathbb\{T\}\^2\}\|\\partial_x\\bar X_\{\\mathrm\{rot\}\}\|\\geq([0-9.]+)'), 'R.min_Xbar_x', 'lb'),
    ('rot sup|X|', ('re', r'\\sup_\{\\mathbb\{T\}\^2\}\|\\bar X_\{\\mathrm\{rot\}\}\|\\leq([0-9.]+)'), 'R.sup_Xbar', 'ub'),
    ('rot sup|X_x|', ('re', r'\\sup_\{\\mathbb\{T\}\^2\}\|\\partial_x\\bar X_\{\\mathrm\{rot\}\}\|\\leq([0-9]+\.[0-9]+)'), 'R.sup_Xbar_x', 'ub'),
    ('rot min over grid', ('re', r'minimum of \$\|\\partial_x\\bar X_\{\\mathrm\{rot\}\}\|\$\s+is at least \$([0-9.]+)\$'), 'R.min_grid',
     'lb'),
    ('rot grid remainder', ('re', r'and the remainder is at most \$([0-9.]+)\$'), 'R.lipschitz', 'ub'),
    ('E(Ubar_rot)', ('re', r'(1\.[0-9]+)\\leq\\mathcal\{E\}\(\\bar U_\{\\mathrm\{rot\}\}\)\\leq(1\.[0-9]+)'), 'R.E_Ubar', 'enc'),
    ('eq:rot-entropy', ('re', r'(1\.[0-9]+)\\leq\\mathcal\{E\}\(U_\{\\mathrm\{rot\}\}\)\\leq(1\.[0-9]+)'), 'R.E_star', 'enc'),
    ('lambda(Sigma) >= (rot proof)', ('re', r'we have \$\\lambda\(\\Sigma\)=\\mathcal\{E\}\(U_\*\)\\geq([0-9.]+)\$'), 'P.E_star', 'lb'),
    ('gap >= (rot proof)', ('re', r'\\geq[0-9.]+-[0-9.]+>(1\.35064\\cdot10\^\{-3\})'), 'R.gap_lower', 'lb'),
    ('gap <=', ('re', r'\\lambda\(\\Sigma\)-\\lambda\(\\Sigma_\{\\mathrm\{rot\}\}\)\\leq\s*([0-9.]+\\cdot\s*10\^\{-3\})'), 'R.gap_upper', 'ub'),
    ('c_rot', ('re', r'(0\.[0-9]+)\\leq c_\{\\mathrm\{rot\}\}\\leq(0\.[0-9]+)'), 'R.c_star', 'enc'),
]
# numbers of the old floating-point error analysis (no counterpart in the float-free computation)
OBSOLETE = [
    ('gamma_N term of Z0', r'contributes \$(2\.80\\cdot10\^\{-8\})\$',
     'second term of eq:Z0-enclosure (a priori floating-point inner-product bound); removed with the float error model'),
    ('relative factor 1+2^-28', r'multiplied by \$(1\+2\^\{-28\})\$', 'floating-point summation error factor; removed'),
    ('magnitude bound 10^7', r'smaller than \$(10\^7)\$ in modulus', 'overflow argument of the float error model; removed'),
    ('cos/sin accuracy 2^-100', r'with an accuracy of \$(2\^\{-100\})\$', 'old float tables; step 6 now uses Arb tables'),
]


# ------------------------------------------------------------------------------------------------ parsing
def tex_number(s):
    """exact Fraction and number of significant digits of a LaTeX number such as '8.19\\cdot10^{-9}', '45\\,812'."""
    s = s.strip().strip('$').replace('\\,', '').replace('{,}', '').replace(' ', '')
    m = re.fullmatch(r'([+-]?)(\d+/\d+)', s)
    if m:
        return Fr(s), None, s
    m = re.fullmatch(r'([+-]?)((\d*)\.?(\d*))(?:\\cdot|\\times)?(?:10\^\{?([+-]?\d+)\}?)?', s)
    if not m or not (m.group(3) or m.group(4)):
        m2 = re.fullmatch(r'10\^\{?([+-]?\d+)\}?', s)
        if m2:
            return Fr(10) ** int(m2.group(1)), 1, s
        raise ValueError('cannot parse number: %r' % s)
    sign = -1 if m.group(1) == '-' else 1
    mant = m.group(2); e = int(m.group(5)) if m.group(5) else 0
    digits = (m.group(3) + m.group(4)).lstrip('0') or '0'
    return sign * Fr(mant) * Fr(10) ** e, len(digits), s


def table_rows(tex, label):
    i = tex.find('\\label{%s}' % label)
    if i < 0:
        return None
    a = tex.rfind('\\begin{table}', 0, i); b = tex.find('\\end{table}', i)
    body = tex[a:b]
    body = body[body.find('\\midrule') + len('\\midrule'): body.find('\\bottomrule')]
    rows = {}
    for r in body.split('\\\\'):
        cells = [c.strip() for c in r.split('&')]
        if len(cells) >= 2 and cells[0]:
            rows[' '.join(cells[0].split())] = cells
    return rows


def numbers_in_cell(cell):
    """the numbers of a table cell: list of (kind, values); kind 'num', 'pm' (center, radius), 'geq', 'leq'."""
    out = []
    for m in re.findall(r'\$([^$]*)\$', cell) or [cell]:
        m = m.strip()
        if '\\pm' in m:
            c, r = m.split('\\pm'); out.append(('pm', (tex_number(c), tex_number(r))))
        elif m.startswith('\\geq'):
            out.append(('num', (tex_number(m[4:]),)))
        elif m.startswith('\\leq'):
            out.append(('num', (tex_number(m[4:]),)))
        elif m.startswith('-\\frac') or m.startswith('\\frac'):
            continue
        else:
            out.append(('num', (tex_number(m),)))
    return out


def locate(tex, loc):
    """returns (list of parsed numbers, line number) or raises LookupError."""
    if loc[0] == 're':
        ms = list(re.finditer(loc[1], tex))
        if len(ms) != 1:
            raise LookupError('pattern matched %d times' % len(ms))
        m = ms[0]
        return [tex_number(g) for g in m.groups()], tex.count('\n', 0, m.start()) + 1
    rows = table_rows(tex, loc[1])
    if rows is None:
        raise LookupError('table %s not found' % loc[1])
    key = ' '.join(loc[2].split())
    if key not in rows:
        raise LookupError('row %r not found in %s' % (loc[2], loc[1]))
    t0 = tex.rfind('\\begin{table}', 0, tex.find('\\label{%s}' % loc[1]))
    j = tex.find(loc[2], t0)
    line = tex.count('\n', 0, j if j >= 0 else t0) + 1
    cells = rows[key]
    if loc[0] == 'row':
        nums = numbers_in_cell(cells[1])
        kind, vals = nums[loc[3]]
        return list(vals), line
    return [tex_number(cells[loc[3]])], line


# ------------------------------------------------------------------------------------------------ comparison
def frv(v):
    if isinstance(v, int):
        return Fr(v)
    return Fr(str(v))


def bounds(q):
    v = q['value']
    if q['kind'] == 'enclosure':
        return frv(v[0]), frv(v[1])
    return frv(v), frv(v)


def rnd(x, k, up):
    """x rounded to k significant digits, upward or downward (exact, decimal module)."""
    ctx = decimal.Context(prec=k, rounding=decimal.ROUND_CEILING if up else decimal.ROUND_FLOOR)
    d = ctx.divide(decimal.Decimal(x.numerator), decimal.Decimal(x.denominator))
    return d


def fmt(d):
    return '{:e}'.format(d) if (abs(d) < decimal.Decimal('1e-3') or abs(d) >= decimal.Decimal('1e6')) and d != 0 else str(d)


def compare(nums, q, rel):
    """returns (status, detail); status in OK, TIGHTEN, FAIL, UPDATE."""
    lo, hi = bounds(q)
    cert = q['value']
    if rel in ('eq',):
        (P, k, s), = nums
        if q['kind'] == 'string':
            return ('OK' if s == str(cert) else 'FAIL'), f'certified input {cert}'
        ok = P == lo == hi
        return ('OK' if ok else 'FAIL'), f'certified {cert}'
    if rel in ('ub', 'lb'):
        (P, k, s), = nums
        if rel == 'ub':
            if P < hi:
                return 'FAIL', f'certified upper bound {cert if q["kind"] != "enclosure" else cert[1]} exceeds the paper value; ' \
                               f'smallest valid value at {k} digits: {fmt(rnd(hi, k, True))}'
            t = rnd(hi, k, True)
            return ('TIGHTEN', f'certified {fmt(rnd(hi, 17, True))}; could be {fmt(t)}') if Fr(t) < P else ('OK', f'certified {fmt(rnd(hi, 17, True))}')
        if P > lo:
            return 'FAIL', f'certified lower bound {fmt(rnd(lo, 17, False))} is below the paper value; largest valid value at {k} ' \
                           f'digits: {fmt(rnd(lo, k, False))}'
        t = rnd(lo, k, False)
        return ('TIGHTEN', f'certified {fmt(rnd(lo, 17, False))}; could be {fmt(t)}') if Fr(t) > P else ('OK', f'certified {fmt(rnd(lo, 17, False))}')
    if rel in ('rmin', 'rmax'):
        (P, k, s), = nums
        exact = frv(cert)
        if P == exact:
            return 'OK', f'certified radius {cert}'
        holds = P >= exact if rel == 'rmin' else P <= exact
        return ('UPDATE' if holds else 'FAIL'), (f'certified radius {cert}; the paper value {"is still valid as a radius of " + ("existence" if rel == "rmin" else "uniqueness") if holds else "is NOT covered by the certificate"}, '
                                                 f'but p(r) and Z2(r) are certified at {cert}')
    if rel == 'enc':
        (a, ka, sa), (b, kb, sb) = nums
        if not (a <= lo and hi <= b):
            return 'FAIL', f'certified [{fmt(rnd(lo, 17, False))}, {fmt(rnd(hi, 17, True))}] not contained in [{sa}, {sb}]; ' \
                           f'at the same digits: [{fmt(rnd(lo, ka, False))}, {fmt(rnd(hi, kb, True))}]'
        ta, tb = rnd(lo, ka, False), rnd(hi, kb, True)
        if Fr(ta) > a or Fr(tb) < b:
            return 'TIGHTEN', f'certified [{fmt(rnd(lo, 17, False))}, {fmt(rnd(hi, 17, True))}]; could be [{fmt(ta)}, {fmt(tb)}]'
        return 'OK', f'certified [{fmt(rnd(lo, 17, False))}, {fmt(rnd(hi, 17, True))}]'
    if rel in ('pm', 'pm_neg'):
        (c, kc, sc), (r, kr, sr) = nums
        if rel == 'pm_neg':
            c = -c
        dev = max(c - lo, hi - c)
        if dev > r:
            return 'FAIL', f'certified [{fmt(rnd(lo, 17, False))}, {fmt(rnd(hi, 17, True))}] has deviation {fmt(rnd(dev, 4, True))} > {sr} ' \
                           f'from {sc}'
        t = rnd(dev, kr, True)
        if Fr(t) < r:
            return 'TIGHTEN', f'certified [{fmt(rnd(lo, 17, False))}, {fmt(rnd(hi, 17, True))}]; deviation from {sc} at most {fmt(rnd(dev, 4, True))}, radius could be {fmt(t)}'
        return 'OK', f'certified [{fmt(rnd(lo, 17, False))}, {fmt(rnd(hi, 17, True))}], deviation {fmt(rnd(dev, 4, True))}'
    raise ValueError(rel)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('tex'); ap.add_argument('certificate'); ap.add_argument('--out', default=None)
    a = ap.parse_args()
    tex = open(a.tex).read()                                      # read only
    cert = json.load(open(a.certificate))
    Q = cert['quantities']
    rows, counts = [], {}
    for sid, loc, qn, rel in SPEC:
        try:
            nums, line = locate(tex, loc)
        except (LookupError, ValueError, IndexError) as e:
            rows.append((sid, '?', 'NOT FOUND', str(e), '', qn)); counts['NOT FOUND'] = counts.get('NOT FOUND', 0) + 1
            continue
        if qn not in Q:
            rows.append((sid, line, 'NO CERT', 'quantity %s not in certificate' % qn, '', qn))
            counts['NO CERT'] = counts.get('NO CERT', 0) + 1
            continue
        st, det = compare(nums, Q[qn], rel)
        counts[st] = counts.get(st, 0) + 1
        rows.append((sid, line, st, det, ', '.join(n[2] for n in nums), qn))
    obs = []
    for sid, pat, why in OBSOLETE:
        ms = list(re.finditer(pat, tex))
        for m in ms:
            obs.append((sid, tex.count('\n', 0, m.start()) + 1, m.group(1), why))
    order = {'FAIL': 0, 'UPDATE': 1, 'NOT FOUND': 2, 'NO CERT': 3, 'TIGHTEN': 4, 'OK': 5}
    L = ['# Numbers of the paper vs. the float-free certificate', '',
         f'Paper: `{a.tex}`  ', f'Certificate: `{a.certificate}` (assembled {cert.get("created")}; verdict: {cert.get("verdict")})', '',
         'Generated by `scripts/check_paper_numbers.py` (report only; the .tex file is not modified).', '',
         'Status: **FAIL** = the stated number is no longer covered by the certificate (wrong direction); **UPDATE** = a '
         'radius that is still valid but differs from the certified decimal at which p(r) and Z2(r) were evaluated; '
         '**TIGHTEN** = holds, but the certified bound rounded in the right direction to the same number of significant '
         'digits is sharper; **OK** = holds and is sharp at its precision; NOT FOUND = the locator did not match the .tex.', '',
         'Summary: ' + ', '.join(f'{k} {counts[k]}' for k in sorted(counts, key=lambda k: order.get(k, 9))), '']
    for st in ('FAIL', 'UPDATE', 'NOT FOUND', 'NO CERT', 'TIGHTEN', 'OK'):
        sel = [r for r in rows if r[2] == st]
        if not sel:
            continue
        L += [f'## {st} ({len(sel)})', '', '| item | line | paper | certificate | quantity |', '|---|---|---|---|---|']
        L += ['| %s | %s | %s | %s | `%s` |' % (r[0], r[1], r[4].replace('|', '\\|'), r[3].replace('|', '\\|'), r[5]) for r in sel]
        L.append('')
    if obs:
        L += ['## Numbers of the old floating-point error analysis (no counterpart; the text around them needs rewriting)', '',
              '| item | line | paper | remark |', '|---|---|---|---|']
        L += ['| %s | %s | %s | %s |' % o for o in obs]
        L.append('')
    rep = '\n'.join(L)
    if a.out:
        open(a.out, 'w').write(rep)
    print(rep)
    sys.exit(1 if counts.get('FAIL') or counts.get('NOT FOUND') else 0)


if __name__ == '__main__':
    main()
