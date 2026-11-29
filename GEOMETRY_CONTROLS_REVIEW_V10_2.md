# Geometry controls and model policy — V10.2

The V10.2 supplement preserves the V10.1 engine, its baseline arrays and reports, the existing manuscript architecture, the earlier two-dimensional numerical work and the arithmetic scope. It resolves the three review decisions at their stated levels: an exterior constitutive control (NR), an explicit normalization and selector convention (prospective MAP), and retention of the fixed beta=0.45 candidate for a future joint test (prospective MAP). It does not construct a nonuniform coupled source or execute an observational fit.

## Verified constitutive sensitivity — NR

The matched controls use the same source, a_star=0.13270503772713213, U_star=0.1706249626380529, lambda=0.08 and nu=0.45 on odd grids 33^3 and 65^3. At 65^3, e_fb is 0.9774656105 for AQUAL and 0.9774653279 for Newtonian gravity, while their density minima are 0.9085565369 and 0.9766185867. Thus the original global headline scarcely tests the constitutive law, whereas the minimum density and exterior gradients do.

At 65^3 the r>=0.8 relative vector-gradient difference is 0.16620211. In the shell 2.8<=r<pi the gradient ratio is 1.55128749 and the equivalent-speed ratio is 1.24550692. These are periodic-cube diagnostics. The core r<0.8 carries 94.5730% of the squared source L2 norm. The quoted approximately 76% low-y volume uses the Newtonian reference gradient; actual AQUAL y<1 occupies 68.4457% on the fine grid and carries only 0.7958% of the squared source norm.

The sampled density maxima change with refinement and are not presented as continuum extrema. Complete tables, shell definitions and unrenormalized mass diagnostics are in `NUMERICAL_CONTROL_SUMMARY.md` and `tcgs_constitutive_control_comparison_results.json`.

## Mathematical deductions and prospective convention

The amplitude/shape identity and constant-permeability finite-selector gain are MD statements under their explicit hypotheses. The scale lambda_star=mu_c U_star |Omega|/(4 pi G) is a local response scale, not an exact nonlinear closure equation. At finite lambda the first-order Fourier gain includes exp(-nu lambda |k|^2); the regularized homogeneous tangent uses mu_c=delta. Feedback may restrict the selector to an admissible subset, whose existence and size depend on declared source constraints. A unique universal selector does not follow, and the uniform periodic branch remains possible.

The unregularized exponential family has a strictly increasing fixed-scale analytic-template RMS distance for beta>=0, with minimum beta=0 (MD). The primary prospective candidate nevertheless retains beta=0.45 with point-mass support and no added softening parameter (MAP). The six beta values are descriptive sensitivity, not fitted alternatives. Physical normalization, nonuniform feedback, global external-field Q2 and empirical joint inference remain OQ. Read the complete conditions in `constitutive_feedback_registration_v10_2.json` and `CONSTITUTIVE_FEEDBACK_POLICY_V10_2.md`.

## Numerical admissibility and rejected inference

At the Newtonian lambda_star=3.3680017643764684, nu=0.45 gives e_fb=0.9868947142 on both grids; matching the small-selector amplitude scale does not restore the profile under this heat evolution. At nu=0.05 the samples pass positivity and mass screens, but the two-grid density L2 difference is 2.79457%; results remain single-grid diagnostics under the explicit 2% convention. At nu=0.02 heat minima are near roundoff on both grids, and the fine grid also fails Hessian positivity and the mass screen. Those readouts are REJ and their feedback errors and peaks are withheld.

The screen choices are explicit conservative numerical conventions, recorded after preliminary inspection, not independently preregistered thresholds or convergence proofs. No density is renormalized and no heat field is floored. Four prescribed one-pass controls establish neither nonuniform fixed-point impossibility nor a reliable collapse/overshoot conclusion.

## Reproducibility and preservation

Run `python tcgs_constitutive_control_comparison.py --output-dir .` beside the unchanged baseline engine. All 15 supplemental checks pass. Engine SHA256: `93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e`.

The claim ledger preserves its 94 prior rows and appends 14 V10.2 rows. The numerical summary retains every earlier result block and list; prior top-level metadata is additionally recorded in the new v10_2 block. Exact superseded copies of the six edited root metadata files are in `baseline/v10_1_before_controls/`. Original filenames and source links are retained. Publication metadata identifies V10.2 / 10.0.2-predeposit; no DOI or empirical acceptance is assigned to this revision.
