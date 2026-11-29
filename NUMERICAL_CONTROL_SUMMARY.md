# V10.2 supplemental numerical controls

The supplemental driver imports the unchanged V10.1 engine and retains all original outputs. It compares the prescribed mean-zero Gaussian source in the same periodic cube on odd grids, with the V10.1 values held fixed:

- `a_star = 0.13270503772713213`;
- `U_star = 0.1706249626380529`;
- `beta = 0.45`, `delta = 1e-4`, `lambda = 0.08`, `nu = 0.45`;
- cube side `2*pi`, `G = 1`, Gaussian width `sigma_b = 0.4`.

No separate Newtonian normalization is introduced. No density is renormalized, no nonpositive heat field is floored, and no rejected density enters an accepted comparison. The roundoff-margin, mass-defect, and two-grid diagnostic thresholds are explicit conservative screening conventions recorded in the output protocol; preliminary results were inspected, and these conventions were not independently preregistered. Passing them is not a proof of continuum convergence or convexity between samples.

## Constitutive control

`e_fb` compares the prescribed source contrast with `(rho_shadow - mean(rho_shadow))/|Omega|`. This mean projection defines the compatible-source diagnostic; it does not alter the readout density, whose unrenormalized mass defect is reported separately.

| Grid | Law | e_fb | Minimum density | Sampled maximum density | Best amplitude rescaling | Shape-only residual |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 33^3 | AQUAL beta=0.45, delta=1e-4 | 0.9774666393 | 0.9086190328 | 12.71931534 | 33.82561511 | 0.4848462179 |
| 33^3 | Newtonian mu=1 | 0.9774663587 | 0.9766185867 | 12.71952258 | 34.04652585 | 0.4797350302 |
| 65^3 | AQUAL beta=0.45, delta=1e-4 | 0.9774656105 | 0.9085565369 | 18.25670602 | 33.55899762 | 0.4908974917 |
| 65^3 | Newtonian mu=1 | 0.9774653279 | 0.9766185867 | 18.25671944 | 33.77664077 | 0.4859246699 |

At either resolution the feedback norm and sampled peak barely distinguish the two laws. The density minimum and exterior field do distinguish them. Sampled peaks themselves change appreciably with resolution and must retain the word “sampled”; even the potential-interpolated center density changes by approximately 6.7% from 33^3 to 65^3. The corresponding relative density L2 refinement differences are 1.04706% (AQUAL) and 1.04678% (Newtonian), after Fourier interpolation to the fine grid.

At 65^3, the AQUAL-minus-Newtonian minimum-density difference is -0.06806205. Over the exterior `r >= 0.8`, the RMS density difference is 0.01722107 and the vector-gradient difference divided by the Newtonian gradient L2 norm is 0.16620211. Over `0.8 <= r < pi`, the latter diagnostic is 0.10170523. These values support a constitutive-sensitive exterior control, independently of the near-identical global feedback errors.

The core `r < 0.8` occupies only 0.8448% of the fine-grid volume but carries 94.5730% of the squared source L2 norm and 94.5198% of the squared AQUAL feedback error. The reviewer's approximately 76% low-acceleration volume is obtained using the Newtonian ratio `y_N = |grad U_N|/a_star`: 76.3141% at 33^3 and 76.3954% at 65^3. Using the actual AQUAL gradient gives 69.1460% and 68.4457%, respectively. At 65^3 this AQUAL low-y region contains only 0.7958% of the squared source L2 norm. These distinct definitions should not be conflated.

## Exterior shell diagnostic

All shell quantities below refer to the periodic cube, using minimum-image radius. The equivalent-speed ratio is the square root of the ratio of shell-mean gradient magnitudes. It is a useful field diagnostic; it is not an isolated spherical orbit prediction.

| Shell | Gradient ratio, 33^3 | Gradient ratio, 65^3 | Equivalent-speed ratio, 33^3 | Equivalent-speed ratio, 65^3 |
| --- | ---: | ---: | ---: | ---: |
| 0.8 <= r < 1.2 | 1.00003446 | 1.00001340 | 1.00001723 | 1.00000670 |
| 1.2 <= r < 1.6 | 1.00004986 | 1.00005876 | 1.00002493 | 1.00002938 |
| 1.6 <= r < 2.0 | 1.00519656 | 1.00550217 | 1.00259491 | 1.00274731 |
| 2.0 <= r < 2.4 | 1.08758932 | 1.08739955 | 1.04287550 | 1.04278452 |
| 2.4 <= r < 2.8 | 1.29216508 | 1.29059818 | 1.13673439 | 1.13604497 |
| 2.8 <= r < pi | 1.54732660 | 1.55128749 | 1.24391583 | 1.24550692 |

The first exterior shells remain nearly Newtonian; the nonlinear signal is strongest farther out. A “beyond 2 sigma_b” diagnostic should preserve its radius dependence rather than imply that the signal begins sharply at that boundary.

## Amplitude and shape

For prescribed source `s` and projected readout contrast `d`, the driver computes `a=||d||/||s||`, `r=<d,s>/(||d||||s||)`, `c*=max(0,r/a)`, and `e_shape=||c*d-s||/||s||`. It checks `e_fb^2=1+a^2-2ar` and `e_shape^2=1-max(r,0)^2` to roundoff. Rescaling is diagnostic only and is not applied to the model.

For the Newtonian constant-mu small-selector linearization, the common normalization gives `lambda_star=U_star*|Omega|/(4*pi*G)=3.3680017643764684`. This scale does not establish a coupled fixed point. At finite selector, the linearized Fourier gain also includes heat smoothing, `lambda/lambda_star * exp(-nu*lambda*|k|^2)`; the actual regularized homogeneous AQUAL state has constant coefficient `mu_0=delta`, not 1.

## Four requested Newtonian selector points

All points retain the same source and U_star. No exponential underflow occurred. Heat minima, Hessian minima and mass defects are checked before interpreting feedback norms or peaks. The `nu=0.02` heat minima are too close to floating-point roundoff to support the logarithmic readout; those feedback errors and density extrema are withheld. Its Hessian diagnostics are included only to expose additional numerical failure.

| N | lambda | nu | Heat minimum | Minimum sampled Hessian eigenvalue | Unrenormalized mass defect | Diagnostic status |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 33 | 0.08 | 0.45 | 7.4984e-4 | 0.768737 | 3.9744e-7 | Passes stated numerical screens |
| 65 | 0.08 | 0.45 | 6.0055e-4 | 0.767127 | 4.6497e-11 | Passes stated numerical screens |
| 33 | 3.3680017644 | 0.45 | 0.427126 | 0.725237 | 0 | Passes stated numerical screens |
| 65 | 3.3680017644 | 0.45 | 0.426653 | 0.724987 | 0 | Passes stated numerical screens |
| 33 | 3.3680017644 | 0.05 | 1.2407e-6 | 0.350173 | 1.8195e-6 | Admissible samples; refinement unresolved under stated screen |
| 65 | 3.3680017644 | 0.05 | 1.0576e-6 | 0.347468 | 3.5018e-11 | Admissible samples; refinement unresolved under stated screen |
| 33 | 3.3680017644 | 0.02 | 1.4523e-16 | 0.315893 | 2.6069e-5 | Rejected: heat roundoff margin |
| 65 | 3.3680017644 | 0.02 | 4.9888e-17 | -0.338392 | 1.3641e-4 | Rejected: heat margin, Hessian, mass |

At `lambda_star, nu=0.45`, `e_fb=0.9868947142` at both resolutions; sampled peaks are 2.35907846 and 2.36889009, and the Fourier-interpolated relative density L2 difference is 5.9e-13. The source amplitude scale alone therefore does not restore its profile under this heat evolution.

At `lambda_star, nu=0.05`, the admissible sampled values are `e_fb=0.6845339434` and `0.6849821196`, with sampled peaks 188.2448349 and 260.8560753. The relative density L2 difference is 2.79457%, exceeding the explicit 2% screening convention; these values are retained only as single-grid diagnostics and do not constitute a converged readout result. The data do not establish “collapse.” No assertion that no pair `(lambda,nu)` can reproduce the source follows from these four controls, and the rejected `nu=0.02` values do not establish a reliable overshoot.

## Fixed analytic-template beta comparison

This comparison uses the unregularized `mu_beta(y)=1-exp(-y-beta*y^3)` and the same 200 equally weighted logarithmic x points in `[0.01,100]` as V10.1. It uses no observational data, fitted acceleration scale, nuisance parameters, likelihood or physical Cassini prediction.

| beta | RMS distance from the fixed analytic RAR template (dex) |
| ---: | ---: |
| 0 | 0.03998959726012952 |
| 0.05 | 0.04568281634498090 |
| 0.1 | 0.04938459168692323 |
| 0.2 | 0.05471277446934861 |
| 0.45 | 0.06336333974526082 |
| 1 | 0.07468622997753326 |

The driver also checks 101 beta values on `[0,1]`; every adjacent RMS increment is positive. The stronger analytic statement is valid on the whole `beta>=0` family: if `x=t^2`, then `y_R=t^2/(1-exp(-t))>t`, and hence `y_R*mu_0(y_R)>x`, so `y_0<y_R`. Increasing beta strictly decreases the unique y solving `y*mu_beta(y)=x`. Therefore `log10(nu_beta/nu_R)<0` strictly decreases, and every positive-weight fixed-scale RMS distance strictly increases with beta. This proves beta=0 minimizes this particular template distance. It does not establish monotonicity of physical external-field quadrupoles or a data-fit ranking with fitted nuisance parameters.

## Reproduction and verification

With the unchanged engine beside the supplemental driver:

```bash
python tcgs_constitutive_control_comparison.py --output-dir .
```

In the present review tree:

```bash
python review/v10_2/numerics/tcgs_constitutive_control_comparison.py --engine deliverables/packages/methods/tcgs_v10_complete_geometry_verification.py --output-dir review/v10_2/numerics
```

The engine SHA256 is `93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e`. The run verifies the frozen baseline scaling rules, scalar solver residuals, exact agreement of the guarded baseline formula with the unchanged engine's density arrays, amplitude/shape identities, agreement of six template inversions with the original engine, the monotonicity check, and an unchanged engine hash. Runtime is approximately six seconds in the supplied environment. The PNG/PDF figure was visually checked for readable labels and accurate correspondence to the JSON values.

Artifacts are the driver, protocol JSON, results JSON, PNG/PDF figure, and this integration summary. The results JSON is the numerical source of truth; every table above is a rounded presentation of it.
