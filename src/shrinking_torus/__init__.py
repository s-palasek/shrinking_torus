"""Verification code for "A shrinking torus without rotational symmetry" (S. Palasek).

Subdirectories (plain script directories, run by shrinking_torus.verify as subprocesses):
  existence/  existence proof for the D3 x Z2 torus (Prop. prop:existence)
  post/       step 6: immersion, Gaussian integrals, conformal modulus, for both tori (Sec. sec:post, sec:geometry)
  rot/        existence proof and entropy comparison for the torus of revolution (Sec. sec:rot)
  index/      Morse index and nullity (Sec. sec:index-computation)
  rigorous/   two helper modules imported by index/ (exact trigonometric polynomials, outward decimal rounding)
"""
__version__ = '1.0.0'
