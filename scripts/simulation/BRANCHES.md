# ROOT branch dictionary

Tree: DecayTree. event is Int64; selection and fit_ok flags are Boolean; all other branches Float64. k1,pi1 are D1 daughters; k2,pi2 are D2 daughters; bach is the bachelor pion. kaon charges −1, all pion charges +1. Identical D labels are randomized by the symmetric generator. Track fit covariance is not stored; the stored covariance is the measurement covariance used by the fit.

| Branch | Unit | Meaning |
|---|---|---|
| event | dimensionless | Sequential generated event identifier (Int64) |
| weight | dimensionless | Conditional Dalitz importance weight; use for every physics histogram |
| M_true | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| e_true | MeV | Generated mass minus D*+ D0 threshold |
| parent_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| parent_y | dimensionless | Generated parent rapidity |
| parent_phi | rad | Generated parent azimuth in [0,2pi) |
| production_pdf | GeV⁻¹ rad⁻¹ | Normalized generated joint density in dpT dy dphi |
| s12 | GeV² | Truth bachelor pion + D1 (s12) or D2 (s13) invariant mass squared |
| s13 | GeV² | Truth bachelor pion + D1 (s12) or D2 (s13) invariant mass squared |
| M_raw | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| M_fit | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D1_M_raw | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D2_M_raw | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D1_M_fit | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D2_M_fit | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D1pi_M_true | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D2pi_M_true | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D1pi_M_fit | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| D2pi_M_fit | GeV | Invariant mass; raw=unconstrained, fit=D-mass constrained, true=generated |
| M_bach_only | GeV | Truth D candidates plus smeared bachelor; diagnostic only |
| M_D_only | GeV | Fitted D candidates plus truth bachelor; diagnostic only |
| fit_ok | dimensionless | Both D mass fits converged (Boolean) |
| chi2_1 | dimensionless | Minimized Cartesian correction chi squared, one mass constraint |
| chi2_2 | dimensionless | Minimized Cartesian correction chi squared, one mass constraint |
| iterations1 | dimensionless | Mass-fit iterations |
| iterations2 | dimensionless | Mass-fit iterations |
| D1_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| D2_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| parent_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| parent_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| parent_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| parent_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D1_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| D2_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k1_cov_regularization | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k1_p | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| k1_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| k1_eta | dimensionless | Measured track pseudorapidity |
| k1_u1 | GeV⁻¹ | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| k1_sigma_u1 | GeV⁻¹ | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| k1_pull1 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| k1_cov11 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k1_cov12 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k1_cov13 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k1_u2 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| k1_sigma_u2 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| k1_pull2 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| k1_cov22 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k1_cov23 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k1_u3 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| k1_sigma_u3 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| k1_pull3 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| k1_cov33 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi1_cov_regularization | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_p | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| pi1_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| pi1_eta | dimensionless | Measured track pseudorapidity |
| pi1_u1 | GeV⁻¹ | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| pi1_sigma_u1 | GeV⁻¹ | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| pi1_pull1 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| pi1_cov11 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_cov12 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_cov13 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_u2 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| pi1_sigma_u2 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| pi1_pull2 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| pi1_cov22 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_cov23 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi1_u3 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| pi1_sigma_u3 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| pi1_pull3 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| pi1_cov33 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| k2_cov_regularization | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_p | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| k2_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| k2_eta | dimensionless | Measured track pseudorapidity |
| k2_u1 | GeV⁻¹ | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| k2_sigma_u1 | GeV⁻¹ | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| k2_pull1 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| k2_cov11 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_cov12 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_cov13 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_u2 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| k2_sigma_u2 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| k2_pull2 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| k2_cov22 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_cov23 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| k2_u3 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| k2_sigma_u3 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| k2_pull3 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| k2_cov33 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| pi2_cov_regularization | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_p | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| pi2_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| pi2_eta | dimensionless | Measured track pseudorapidity |
| pi2_u1 | GeV⁻¹ | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| pi2_sigma_u1 | GeV⁻¹ | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| pi2_pull1 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| pi2_cov11 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_cov12 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_cov13 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_u2 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| pi2_sigma_u2 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| pi2_pull2 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| pi2_cov22 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_cov23 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pi2_u3 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| pi2_sigma_u3 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| pi2_pull3 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| pi2_cov33 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_true_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_true_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_true_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_true_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_raw_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_raw_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_raw_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_raw_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_fit_px | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_fit_py | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_fit_pz | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_fit_E | GeV | Four-vector component; true=generated, raw=smeared, fit=mass-constrained |
| bach_cov_regularization | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_p | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| bach_pt | GeV | Momentum magnitude or transverse momentum; parent truth, tracks measured, D candidates constrained |
| bach_eta | dimensionless | Measured track pseudorapidity |
| bach_u1 | GeV⁻¹ | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| bach_sigma_u1 | GeV⁻¹ | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| bach_pull1 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| bach_cov11 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_cov12 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_cov13 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_u2 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| bach_sigma_u2 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| bach_pull2 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| bach_cov22 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_cov23 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| bach_u3 | dimensionless | Measured parameter u1=q/p, u2=px/pz, u3=py/pz |
| bach_sigma_u3 | dimensionless | Measured-parameter resolution; u1=q/p, u2=px/pz, u3=py/pz |
| bach_pull3 | dimensionless | Gaussian deviate used in truth-level smearing, diagnostic only; not used in fit |
| bach_cov33 | GeV² | Cartesian covariance upper-triangle element, axes 1=x,2=y,3=z, evaluated at measured track; regularization is added diagonal floor |
| pass_acceptance | dimensionless | Boolean reconstructed selection flag; see config and source |
| pass_tracks | dimensionless | Boolean reconstructed selection flag; see config and source |
| pass_bachelor | dimensionless | Boolean reconstructed selection flag; see config and source |
| pass_D | dimensionless | Boolean reconstructed selection flag; see config and source |
| pass_mass | dimensionless | Boolean reconstructed selection flag; see config and source |
| pass_Dpi | dimensionless | Boolean reconstructed selection flag; see config and source |
| pass_nominal | dimensionless | Boolean reconstructed selection flag; see config and source |
