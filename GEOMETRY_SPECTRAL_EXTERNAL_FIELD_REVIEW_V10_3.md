# Spectral and external-field review — V10.3

The V10.3 revision adds mathematical and manufactured numerical controls to the existing geometry programme. It preserves the established engines and results, earlier constitutive controls, manuscript architecture, bibliography and arithmetic material. No nonuniform nonlinear feedback solution or observational result is asserted.

## Mathematical results — MD

For `z=nu|k|^2 lambda_star`, linear unit gain has two positive selectors when `0<z<1/e`, given by the real Lambert-W branches. They merge at a tangency when `z=1/e`; above it there is no positive unit-gain selector. The first neutral shell in the isotropic cubic-torus comparison is fundamental, with six real modes. Its wavelength belongs to the box. Fixed modes have a small-viscosity limit, but convergence is not uniform over the unbounded spectrum. None of these linear results proves a nonlinear branch or physical temporal instability.

The nonzero-background tensor is `A_e=mu_e I+y_e mu'_e e tensor e`. With the explicitly background-subtracted readout, the response scale is directional. Transverse modes have the lowest scale at the same wavelength when such directions belong to the lattice. Individual planar level sets can be parallel to the field; nonlinear wall selection does not follow. At fixed positive delta the zero-field tangent remains uniformly elliptic. The factor-two anisotropy requires the intermediate window `delta<<y_e<<1`; it returns to one in the floor-dominated limit.

The exact total-affine identity translates the Hessian and density by `lambda b`. It does not preserve the density at the same coordinate. Fixed-coordinate feedback therefore requires both unit real gain and phase `lambda k.b` equal to an integer multiple of `2*pi`. The source-relative assignment and a transported-source comparison are distinct registrations.

Changing `a_star` at fixed baryonic acceleration can increase the predicted enhancement, so the fixed-scale beta-ordering result cannot be treated as an unrestricted fitted-scale obstruction. The physical acceleration normalization must be fixed by the registered source rule before physical execution.

## Manufactured controls — NR

All 27 verification checks pass. They cover the two roots and double tangency, fixed-mode series, nonuniform small-viscosity limit, flux and readout derivatives for four Fourier modes, external-field anisotropy and regularization regimes, and an independent Gaussian-quadrature verification of the affine identity.

The retained code-unit normalization gives the Newtonian fundamental threshold `nu_critical=0.1092278054`; the heuristic source-bandwidth threshold is `0.01747644886`. The latter is not a grid-size rule or an AQUAL threshold. Centered derivative differences converge quadratically; finest relative errors are at most approximately `4.84e-7` for flux and `1.54e-6` for the readout. The independently evaluated affine Hessian and density agree with translated periodic evaluation to approximately `2.28e-14` and `1.45e-14`. Density at the same untranslated coordinate changes by as much as `0.006671`.

Complete numerical definitions, signs, manufactured amplitudes and checks are in `SPECTRAL_EXTERNAL_FIELD_CONTROL_SUMMARY.md` and `tcgs_feedback_spectrum_external_field_results.json`. The script checks the unchanged baseline engine hash and records its own hash. It makes no nonlinear-branch, physical external-field or quadrupole claim.

## Prospective choices and blocking requirements — MAP/OQ

The primary physical boundary choice is a localized source in a declared nonzero external field. Periodic boxes are auxiliary verification problems. The auxiliary control maps the perturbation `u` while retaining the total background gradient plus `grad u` in the constitutive flux. The total-affine map remains a distinct comparison with its drift phase retained.

An isolated coupled readout requires a registered reference measure and mass normalization. The uniform unit-mass torus reference `1/V` has no normalized uniform counterpart on all of `R^3`. A weighted measure changes the readout derivative and requires a stationary source/background registration; none is invented in this revision.

The physical acceleration scale uses the source/embedding route only. Its coefficient, physical carrier, curvature average, numerical value and provenance are still undetermined. No free empirical `a_star` fit or prior is added, and the physical run remains blocked until the source rule and other open requirements are supplied. Primary beta remains 0.45; U_star remains independent of lambda, nu and trial iterates. The complete protocol, nonuniform physical feedback, isolated reference measure, physical external field, global Q2 and observational joint test remain open.

The claim ledger retains 108 prior rows byte-for-byte and adds 18 scoped rows. Exact copies of all six superseded root metadata files are retained in `baseline/v10_2_before_spectral_review/`. This version is 10.0.3-predeposit; no DOI, completed preregistration, or physical acceptance is assigned.
