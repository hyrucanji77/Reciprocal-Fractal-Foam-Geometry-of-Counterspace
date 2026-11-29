# Constitutive and feedback policy — V10.2

**Recorded:** 2026-11-29 UTC. **Status:** prospective design record following inspection of the existing template diagnostics. This is not an independently timestamped preregistration or a completed Gate-F2 protocol. The machine-readable record is `constitutive_feedback_registration_v10_2.json`.

The governing framework remains `TCGS-SEQUENTION_core19.pdf`. Existing status codes apply: **MAP** for a cartographic proposal, **MD** for a mathematical derivation, **NR** for a numerical report and **OQ** for an open question.

## Declared constitutive choice — MAP

Use `mu_beta(y) = 1 - exp(-y - beta*y^3)` with **beta fixed at 0.45** for the primary prospective joint test. The parameter support is `{0.45}`, equivalently a point-mass prior at 0.45; beta is not fitted. The six values `{0, 0.05, 0.10, 0.20, 0.45, 1.00}` are descriptive sensitivity calculations. They carry no model-selection weight. Add no softening parameter.

This retains the existing illustrative candidate and accepts its larger fixed-scale RAR-template discrepancy. It does not establish a source derivation, empirical preference or Solar-System pass. A revised family needs an independently justified, separately versioned protocol.

## Feedback and selector convention — MAP

Freeze `U_star` from the declared source/reference rule before closure evaluation. Keep it independent of both lambda and nu, including across separately declared nu controls and all feedback iterates. The retained code-unit reference value is `0.1706249626380529`, originally `std(U)` on the primary nonlinear fixture. It is not a physical calibration.

Feedback restricts lambda to the subset admitting a coupled solution under the declared domain, mass, boundary, source and regularization constraints. That subset can be empty, a singleton, multiple or continuous. No unique universal lambda follows. In particular, the periodic unit-mass uniform branch `U=0`, `rho_b=1/|Omega|`, `rho_sh=1` satisfies self-source closure at every admissible lambda unless independently specified nonuniform/source constraints exclude it. Under a relabeling `a=h(lambda)`, the admissible subset becomes its image under `h`.

Keep nu fixed within each heat-semigroup comparison. The existing theorem compares the **same initial potential and normalization**. Freezing `U_star` alone does not extend it to distinct coupled solutions `U_lambda`; that comparison needs an additional transported source identification or an appropriate theorem.

The constant-permeability, small-selector scale `lambda_star=mu_c*U_star*|Omega|/(4*pi*G)` is a local response scale, not an exact closure equation. At finite lambda the linear mode gain also contains `exp(-nu*lambda*|k|^2)`. For the regularized law, the homogeneous tangent uses `mu(0)=delta`. A coarse one-pass scan proves neither existence nor impossibility of nonuniform feedback.

## Fixed-scale template result — MD

For the unregularized family, a common fixed acceleration scale, `x>0` and `beta>=0`, inversion of `x=y*mu_beta(y)` gives

`1 < nu_beta(x) <= nu_0(x) < nu_RAR(x)` and `partial_beta nu_beta(x) < 0`.

Every nonempty fixed positive-weight RMS of `log10(nu_beta/nu_RAR)` therefore increases strictly with beta; its unique minimum is beta zero. This theorem does not optimize an independent acceleration-scale recalibration, supply a galaxy-catalogue likelihood, or order the physical Solar-System quadrupole.

## Still open before observational fitting — OQ

- Physical `a_star` and source/`U_star` normalization, with any allowed calibration parameters and priors.
- Catalogue release/hashes, exclusions, immutable calibration/held-out galaxy lists and split rule.
- Galaxy geometry and likelihood; distance, inclination, mass-to-light and environmental priors; covariance and selection treatment.
- A global external-field `Q2` calculation in the adopted field theory, using the same frozen law and normalization. The local proxy is insufficient.
- Measurement release, inference procedure, predictive scores, multiplicity treatment and rejection thresholds. Overlapping Cassini analyses are not independent factors.
- Nonuniform coupled-solution admissibility, regularization limits, convergence and resolution criteria.

If the registered joint test fails, its rejection applies to the fixed candidate under the declared assumptions. Preserve the failure and its scope when recording any subsequent revision.

### Source context

The analytic comparator is from [McGaugh, Lelli and Schombert (2016)](https://doi.org/10.1103/PhysRevLett.117.201101). The need for a global quadrupole calculation and the empirical joint-test context are documented by [Desmond, Hees and Famaey (2024)](https://doi.org/10.1093/mnras/stae955) and [Park et al. (2026)](https://doi.org/10.1103/r7n8-kw38). Their observational significance estimates are not assigned to this candidate.
