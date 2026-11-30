"""Named certified quantities, read from the step JSONs (used by assemble.py; read by scripts/check_paper_numbers.py).

Each entry: name -> (kind, source).  kind is
  upper      the value is a certified upper bound (decimal rounded upward from an exact rational or Arb ball);
  lower      certified lower bound (rounded downward);
  enclosure  [lower, upper] (outward-rounded);
  exact      an exact number (integer, dyadic or decimal radius at which the inequalities were verified);
  string     a decimal string that identifies a binary64 input (shortest representation).
source is 'group/file:key.key.index' or a callable of the certificate directory (derived quantities, exact rationals).
"""
import json, os
from fractions import Fraction as Fr

SECTORS = ('A_ee', 'A_oe', 'A_eo', 'A_oo', 'E_e', 'E_o')


def _get(d, src):
    f, _, path = src.partition(':')
    p = os.path.join(d, f)
    if not os.path.exists(p):
        return None
    v = json.load(open(p))
    for k in path.split('.') if path else []:
        if isinstance(v, list):
            v = v[int(k)]
        elif isinstance(v, dict) and k in v:
            v = v[k]
        else:
            return None
    if isinstance(v, str) and v.startswith('[') and v.endswith(']'):      # a list written as a string
        v = [x.strip().strip("'\"") for x in v[1:-1].split(',')]
    return v


def _fr(v):
    if isinstance(v, (list, tuple)) and len(v) == 2:
        return Fr(int(v[0]), int(v[1]))
    return Fr(str(v))


def _sigma_repr(d, f, key):
    h = _get(d, f + ':' + key)
    return repr(float.fromhex(h)) if h else None


def _min_over_sectors(key, kind=_fr):
    def g(d):
        vals = [_get(d, f'index/sector_{s}.json:{key}') for s in SECTORS]
        return None if any(v is None for v in vals) else str(min(kind(v) for v in vals))
    return g


def _ell_max(d):
    sup = _get(d, 'post/d3_step6_postprocessing.json:immersion.sup_Xbar_x_upper')
    r0 = _get(d, 'post/d3_step6_postprocessing.json:r0_exact')
    return None if sup is None else str((_fr(sup) + _fr(r0)) ** 2)


def _gap(d):
    e, dm = _ell_max(d), _min_over_sectors('delta_lower')(d)
    return None if e is None or dm is None else str(Fr(dm) / Fr(e))


def _plus1(src):
    return lambda d: (_get(d, src) + 1) if _get(d, src) is not None else None


Q = {
    # ---- existence, D3 x Z2 torus (existence/)
    'E.sigma_bar': ('string', lambda d: _sigma_repr(d, 'existence/ex_s2.json', 'sigma_bar_hex')),
    'E.vartheta': ('string', 'existence/ex_radii.json:vartheta'),
    'E.r_min': ('exact', 'existence/ex_radii.json:r_min'), 'E.r_max': ('exact', 'existence/ex_radii.json:r_max'),
    'E.p_rmin': ('upper', 'existence/ex_radii.json:p_at_r_min'), 'E.p_rmax': ('upper', 'existence/ex_radii.json:p_at_r_max'),
    'E.eta': ('enclosure', 'existence/ex_s2.json:eta'),
    'E.nR3': ('exact', 'existence/ex_s2.json:nR3'), 'E.nK': ('exact', 'existence/ex_s2.json:nK'),
    'E.unknowns': ('exact', _plus1('existence/ex_s2.json:nK')),
    'E.K_W': ('exact', 'existence/z1prep_prep.json:K.0'), 'E.K_3': ('exact', 'existence/z1prep_prep.json:K.1'),
    'E.shell_columns': ('exact', 'existence/z1_z1.json:shell_columns'),
    'E.block_columns': ('exact', 'existence/z1_z1.json:block_columns'),
    'E.rho0': ('exact', 'existence/z1_z1.json:rho0'),
    'E.b0': ('upper', 'existence/ex_radii.json:b0'), 'E.b1': ('upper', 'existence/ex_radii.json:b1'),
    'E.b2': ('upper', 'existence/ex_radii.json:b2'),
    'E.M0': ('upper', 'existence/z1prep_prep.json:M_norm.0'), 'E.M1': ('upper', 'existence/z1prep_prep.json:M_norm.1'),
    'E.M2': ('upper', 'existence/z1prep_prep.json:M_norm.2'),
    'E.m0': ('upper', 'existence/z1prep_prep.json:m_tail.200.0'), 'E.m1': ('upper', 'existence/z1prep_prep.json:m_tail.200.1'),
    'E.m2': ('upper', 'existence/z1prep_prep.json:m_tail.200.2'),
    'E.tau': ('upper', 'existence/ex_radii.json:tau'), 'E.sqrt_sigma': ('upper', 'existence/ex_radii.json:sqrt_sigma'),
    'E.Y0': ('upper', 'existence/ex_radii.json:Y0'), 'E.Y0_block': ('upper', 'existence/ex_alpha.json:Y0_block'),
    'E.Y0_tail': ('upper', 'existence/ex_alpha.json:Y0_tail'),
    'E.Z0': ('upper', 'existence/ex_z0.json:Z0'),
    'E.alpha_eta': ('upper', 'existence/ex_alpha.json:alpha_eta'), 'E.alpha_max': ('upper', 'existence/ex_alpha.json:alpha_max'),
    'E.alpha_tt': ('upper', 'existence/ex_alpha.json:alpha_tt'),
    'E.c_sigma': ('upper', 'existence/z1_z1.json:c_sigma'), 'E.Z1_block': ('upper', 'existence/z1_z1.json:Z1_block_max'),
    'E.Z1_shell': ('upper', 'existence/z1_z1.json:Z1_shell_max'), 'E.Z1_far': ('upper', 'existence/z1_z1.json:Z1_far'),
    'E.Z1': ('upper', 'existence/z1_z1.json:Z1'),
    'E.Z2_rmin': ('upper', 'existence/ex_radii.json:Z2_at_r_min'), 'E.Z2_rmax': ('upper', 'existence/ex_radii.json:Z2_at_r_max'),
    'E.Theta_plus': ('lower', 'existence/ex_alpha.json:Theta_plus_lower'),
    # ---- step 6, D3 x Z2 torus (post/d3_*)
    'P.nodes_x': ('exact', 'post/d3_step6_postprocessing.json:immersion.grid.0'),
    'P.nodes_t': ('exact', 'post/d3_step6_postprocessing.json:immersion.grid.1'),
    'P.min_grid': ('lower', 'post/d3_step6_postprocessing.json:immersion.min_grid_lower'),
    'P.lipschitz': ('upper', 'post/d3_step6_postprocessing.json:immersion.lipschitz'),
    'P.min_Xbar_x': ('lower', 'post/d3_step6_postprocessing.json:immersion.min_Xbar_x_lower'),
    'P.sup_Xbar': ('upper', 'post/d3_step6_postprocessing.json:immersion.sup_Xbar_upper'),
    'P.sup_Xbar_x': ('upper', 'post/d3_step6_postprocessing.json:immersion.sup_Xbar_x_upper'),
    'P.E_Ubar': ('enclosure', 'post/d3_step6_postprocessing.json:entropy.F_Ubar'),
    'P.J3_Ubar': ('enclosure', 'post/d3_step6_postprocessing.json:I3.I3_Ubar'),
    'P.E_star': ('enclosure', 'post/d3_step6_postprocessing.json:entropy.F_Sigma'),
    'P.J3_star': ('enclosure', 'post/d3_step6_postprocessing.json:I3.I3_Sigma'),
    'P.c_star': ('enclosure', 'post/d3_step6_postprocessing.json:c_star'),
    'P.kappa': ('upper', 'post/d3_post_quantities.json:perturbation.kappa'),
    'P.dE': ('upper', 'post/d3_post_quantities.json:perturbation.dE'),
    'P.dJ': ('upper', 'post/d3_post_quantities.json:perturbation.dJ'),
    'P.dc': ('upper', 'post/d3_post_quantities.json:perturbation.dc'),
    'P.delta': ('upper', 'post/d3_post_quantities.json:perturbation.delta'),
    'P.sigma_rsqrt': ('enclosure', 'post/d3_post_quantities.json:perturbation.sigma_bar_rsqrt'),
    # ---- Morse index (index/)
    'I.Vtrig_nonzero': ('exact', 'index/s2_exact.json:Vtrig_nonzero'),
    'I.K_V': ('exact', 'index/s2_exact.json:K_V'), 'I.K_mat': ('exact', 'index/s2_exact.json:K_mat'),
    'I.nu0': ('enclosure', 'index/s2_exact.json:values.nu0'), 'I.n2': ('enclosure', 'index/s2_exact.json:values.n2'),
    'I.btt': ('enclosure', 'index/s2_exact.json:values.btt'), 'I.rho_bar': ('enclosure', 'index/s2_exact.json:values.rho_bar'),
    'I.gamma0': ('enclosure', 'index/s2_exact.json:values.gamma0'), 'I.gamma1': ('enclosure', 'index/s2_exact.json:values.gamma1'),
    'I.gamma_xx': ('enclosure', 'index/s2_exact.json:values.gamma_xx'),
    'I.gamma_xt': ('enclosure', 'index/s2_exact.json:values.gamma_xt'),
    'I.gamma_tt': ('enclosure', 'index/s2_exact.json:values.gamma_tt'),
    'I.pi1': ('enclosure', 'index/s2_exact.json:values.pi1'), 'I.pi2': ('enclosure', 'index/s2_exact.json:values.pi2'),
    'I.d2': ('enclosure', 'index/s2_exact.json:values.d2'), 'I.d_xt': ('enclosure', 'index/s2_exact.json:values.d_xt'),
    'I.d_tt': ('enclosure', 'index/s2_exact.json:values.d_tt'), 'I.t_V': ('enclosure', 'index/s2_exact.json:values.t_V'),
    'I.V0_l1': ('enclosure', 'index/s2_exact.json:values.Vtrig_l1'),
    'I.eps_Delta': ('upper', 'index/s3_eps.json:values.eps_Delta'), 'I.rho': ('upper', 'index/s3_eps.json:values.rho'),
    'I.eps1': ('upper', 'index/s3_eps.json:values.eps1'), 'I.eps2': ('upper', 'index/s3_eps.json:values.eps2'),
    'I.eps3': ('upper', 'index/s3_eps.json:values.eps3'), 'I.eps4': ('upper', 'index/s3_eps.json:values.eps4'),
    'I.eps_V': ('upper', 'index/s3_eps.json:values.eps'), 'I.varpi': ('upper', 'index/s3_eps.json:values.eta'),
    'I.index': ('exact', 'index/index_certificate.json:index'), 'I.nullity': ('exact', 'index/index_certificate.json:nullity'),
    'I.d': ('exact', 'index/sector_E_e.json:d_lo'),
    'I.min_margin': ('lower', lambda d: min(_min_over_sectors('margin_upper_lower')(d), _min_over_sectors('margin_lower_lower')(d),
                                            key=Fr)),
    'I.min_d_room': ('lower', _min_over_sectors('d_nu_plus_lower')),
    'I.delta_min': ('lower', _min_over_sectors('delta_lower')),
    # derived (exact rationals): cor:gap
    'D.ell_max': ('exact', _ell_max), 'D.gap': ('exact', _gap),
    # ---- rotational torus (rot/, post/rot_*, post/step7_*)
    'R.sigma_bar': ('string', 'rot/step2_exact.json:sigma_bar'), 'R.vartheta': ('string', 'rot/step3_linear.json:vartheta'),
    'R.eta': ('enclosure', 'rot/step2_exact.json:eta'),
    'R.r_min': ('exact', 'rot/step5_radii_certificate.json:r_min'), 'R.r_max': ('exact', 'rot/step5_radii_certificate.json:r_max'),
    'R.p_rmin': ('upper', 'rot/step5_radii_certificate.json:p_at_r_min_decimal'),
    'R.p_rmax': ('upper', 'rot/step5_radii_certificate.json:p_at_r_max_decimal'),
    'R.unknowns': ('exact', 'rot/step3_linear.json:unknowns'), 'R.rows': ('exact', 'rot/step4_z1.json:rows'),
    'R.shell_columns': ('exact', 'rot/step4_z1.json:shell_columns'),
    'R.b0': ('upper', 'rot/step5_radii_certificate.json:b0'), 'R.b1': ('upper', 'rot/step5_radii_certificate.json:b1'),
    'R.b2': ('upper', 'rot/step5_radii_certificate.json:b2'),
    'R.M0': ('upper', 'rot/step4_z1.json:M_norm.0'), 'R.M1': ('upper', 'rot/step4_z1.json:M_norm.1'),
    'R.M2': ('upper', 'rot/step4_z1.json:M_norm.2'),
    'R.m0': ('upper', 'rot/step4_z1.json:m_tail.0'), 'R.m1': ('upper', 'rot/step4_z1.json:m_tail.1'),
    'R.m2': ('upper', 'rot/step4_z1.json:m_tail.2'),
    'R.tau': ('upper', 'rot/step5_radii_certificate.json:tau'),
    'R.sqrt_sigma': ('upper', 'rot/step5_radii_certificate.json:sqrt_sigma'),
    'R.Y0': ('upper', 'rot/step5_radii_certificate.json:Y0'), 'R.Z0': ('upper', 'rot/step5_radii_certificate.json:Z0'),
    'R.alpha_eta': ('upper', 'rot/step5_radii_certificate.json:alpha_eta'),
    'R.alpha_max': ('upper', 'rot/step5_radii_certificate.json:a'), 'R.alpha_tt': ('upper', 'rot/step5_radii_certificate.json:a2'),
    'R.c_sigma': ('upper', 'rot/step4_z1.json:c_sigma'), 'R.Z1_block': ('upper', 'rot/step4_z1.json:Z1_block_max'),
    'R.Z1_shell': ('upper', 'rot/step4_z1.json:Z1_shell_max'), 'R.Z1_far': ('upper', 'rot/step4_z1.json:Z1_far'),
    'R.Z1': ('upper', 'rot/step4_z1.json:Z1'),
    'R.Z2_rmin': ('upper', 'rot/step5_radii_certificate.json:Z2_at_r_min'),
    'R.Z2_rmax': ('upper', 'rot/step5_radii_certificate.json:Z2_at_r_max'),
    'R.Theta_plus': ('lower', 'rot/step3_linear.json:Theta_plus_lower'),
    'R.nodes_x': ('exact', 'post/rot_step6_postprocessing.json:immersion.grid.0'),
    'R.nodes_t': ('exact', 'post/rot_step6_postprocessing.json:immersion.grid.1'),
    'R.min_grid': ('lower', 'post/rot_step6_postprocessing.json:immersion.min_grid_lower'),
    'R.lipschitz': ('upper', 'post/rot_step6_postprocessing.json:immersion.lipschitz'),
    'R.min_Xbar_x': ('lower', 'post/rot_step6_postprocessing.json:immersion.min_Xbar_x_lower'),
    'R.sup_Xbar': ('upper', 'post/rot_step6_postprocessing.json:immersion.sup_Xbar_upper'),
    'R.sup_Xbar_x': ('upper', 'post/rot_step6_postprocessing.json:immersion.sup_Xbar_x_upper'),
    'R.E_Ubar': ('enclosure', 'post/rot_step6_postprocessing.json:entropy.F_Ubar'),
    'R.E_star': ('enclosure', 'post/rot_step6_postprocessing.json:entropy.F_Sigma'),
    'R.c_star': ('enclosure', 'post/rot_step6_postprocessing.json:c_star'),
    'R.gap_lower': ('lower', 'post/step7_entropy_comparison.json:certified_gap_lower'),
    'R.gap_upper': ('upper', 'post/step7_entropy_comparison.json:certified_gap_upper'),
}


def collect(d):
    """name -> {kind, value, source}; value is a string, an integer, or a [lower, upper] pair of strings."""
    out = {}
    for name, (kind, src) in Q.items():
        try:
            v = src(d) if callable(src) else _get(d, src)
        except Exception:
            v = None
        if v is None:
            continue
        if kind == 'sector':
            continue
        out[name] = dict(kind=kind, value=v, source=(src if isinstance(src, str) else 'derived (exact rational)'))
    for s in SECTORS:
        for key, kind in (('dim', 'exact'), ('nu', 'exact'), ('delta_lower', 'lower'), ('count_upper', 'exact'),
                          ('count_lower', 'exact'), ('m', 'exact'), ('z', 'exact')):
            v = _get(d, f'index/sector_{s}.json:{key}')
            if v is not None:
                out[f'I.{s}.{key}'] = dict(kind=kind, value=v, source=f'index/sector_{s}.json:{key}')
    return out
