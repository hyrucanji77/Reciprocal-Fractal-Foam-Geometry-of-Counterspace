# V10.3 spectral and external-field controls

The supplemental driver `tcgs_feedback_spectrum_external_field.py` imports the unchanged V10 engine. It checks spectral formulas, manufactured derivatives about a nonzero constant potential gradient, and the affine Hopf–Cole identity. It does not solve a nonlinear feedback branch, an isolated-source boundary problem, a regularization limit, or a physical Solar-System quadrupole.

All **27 checks pass**. The numerical calculations take approximately one second in the recorded environment. The figure was visually inspected. An independent read-only review confirmed the derivative conventions, Gaussian quadrature, phase sign, branch-point treatment, and reporting scope.

The original `a_star = 0.13270503772713213`, `U_star = 0.1706249626380529`, cube side `2*pi`, `G=1`, `beta=0.45`, and `delta=1e-4` remain fixed. These are code-unit references, not physical calibrations. The test protocols are reproducible design records, not independently preregistered experiments.

## Constant-permeability spectral controls

Write `q=|k|^2`, `lambda_star=mu_c*U_star*V/(4*pi*G)`, and `z=nu*q*lambda_star`. The gain is

`m_k = (lambda/lambda_star)*exp(-nu*lambda*q)`.

For `0<z<1/e`, unit gain has two positive roots,

`lambda_minus = -W_0(-z)/(nu*q)` and `lambda_plus = -W_{-1}(-z)/(nu*q)`.

At `z=1/e`, they merge at the tangency `lambda=e*lambda_star=1/(nu*q)`. Above this threshold there is no real positive unit-gain selector. The code treats the exact branch point analytically rather than relying on a potentially ill-conditioned floating-point Lambert-W evaluation.

For the Newtonian reference:

- `lambda_star = 3.3680017643764684`;
- fundamental-mode threshold `nu_critical = 0.10922780535999788`;
- heuristic `|k|=1/sigma_b=2.5` threshold `nu <= 0.01747644885759966`.

The last quantity is a Newtonian amplification condition for a bandwidth heuristic. It is not an actual AQUAL threshold, an exact lattice wavevector selection, or a sufficient prescription for the spatial grid.

| nu | q | Lower unit-gain selector | Upper unit-gain selector | Status |
|---:|---:|---:|---:|---|
| 0.02 | 1 | 3.620958580 | 205.574425897 | Two roots |
| 0.02 | 2 | 3.943457704 | 78.821726340 | Two roots |
| 0.02 | 4 | 5.040958987 | 25.113647580 | Two roots |
| 0.02 | 5 | 6.365094352 | 14.809476798 | Two roots |
| 0.02 | 6 | — | — | Maximum gain is 0.910232 |
| 0.45 | 1 | — | — | Maximum gain is 0.242728 |
| 0.1092278054 | 1 | 9.155177994 | Same root | Double tangency |

The largest numerical unit-gain residual is `2.22e-16`. The lower root increases with `q` at fixed positive `nu`; its expansion is checked against

`lambda_minus/lambda_star = 1+z+(3/2)z^2+(8/3)z^3+O(z^4)`.

On a cubic torus the fundamental `q=1` real eigenspace has six modes (sine and cosine on each coordinate axis). A first neutral eigenspace therefore does not select a unique plane or nonlinear morphology. The script makes no physical-time instability claim.

The small-`nu` limit is explicitly nonuniform over the unbounded Fourier spectrum. Fixed modes approach `m_k=lambda/lambda_star`, while integer modes increasing as `nu^{-1/2}` retain finite attenuation. The formal infinite-dimensional neutrality at `nu=0`, `lambda=lambda_star` is not a constructed nonlinear branch.

At fixed `delta>0`, the actual regularized zero-field tangent is uniformly elliptic with coefficient `delta`. Its response scale here is `0.00033680017643764685`, and its fundamental spectral threshold is approximately `1092.2780536`. Its singular degeneration concerns `delta -> 0`; the Newtonian threshold cannot simply be transferred to it.

## External-field tangent and readout derivative

The manufactured background is specified as the **potential gradient**

`p_e=(0,0,-1.8*a_star)`.

Thus the total-gradient ratio is `y_e=|p_e|/a_star=1.8`. This is deliberately distinct from the earlier algebraic Newtonian-reference convention `y_e*mu(y_e)=1.8`; no observed Galactic field is assigned. In the manuscript's sign convention gravitational attraction follows `+grad U`.

For `U=p_e.x+u`, the periodic control uses the explicit source-relative assignment `Phi_0=-u/U_star`. The flux retains the full gradient `p_e+grad u`. The tangent is

`A_e=mu_e*I + y_e*mu'_e*e_e e_e^T`,

with

- `mu_e = 0.9880198001564251`;
- `y_e*mu'_e = 0.11588686912686903`;
- `A_parallel/A_perpendicular = 1.1172920513420093`.

At `lambda=0.4`, `nu=0.2`, the controls give:

| Integer mode k | Directional lambda_star | Predicted residual-map gain | Total-affine phase, radians |
|---|---:|---:|---:|
| (1,0,0) | 3.3276524302 | 0.1109630727 | 0 |
| (0,0,1) | 3.7179596099 | 0.0993142953 | 0.5599862159 |
| (1,0,1) | 3.5228060200 | 0.0967573899 | 0.5599862159 |
| (2,0,0) | 3.3276524302 | 0.0872866445 | 0 |

The central finite difference of the nonlinear flux operator is compared with `-div(A_e grad u)` for cosine modes. The central finite difference of the determinant readout is separately compared with the analytical heat-attenuated response. Amplitudes `epsilon=1e-3,5e-4,2.5e-4` give quadratic error reduction. At the smallest amplitude:

- maximum relative flux-tangent error: `4.8427054e-7`;
- maximum relative readout-tangent error: `1.5444571e-6`;
- maximum relative complex phase/gain error: `3.7477437e-7`.

All input heat fields and sampled convex Hessians remain positive. No heat floor or density renormalization is used. These are derivative controls about manufactured inputs, not solutions of the nonlinear field/readout feedback equation.

For equal `|k|`, the perpendicular direction has the smaller directional scale and larger real residual-map gain. Ordering actual lattice modes also requires their available directions and eigenvalue shells. No nonlinear wall pattern is inferred from this directional linear statement.

## Anisotropy factor and the regularization floor

The factor `1+y*mu'(y)/mu(y)` approaches two in the unregularized deep-field limit. With a fixed positive regularization floor, the relevant intermediate regime is `delta << y << 1`; the factor instead returns to one when `y << delta`.

For the retained `delta=1e-4`:

| y | delta/y | Anisotropy factor |
|---:|---:|---:|
| 1e-8 | 10000 | 1.0000999800 |
| 1e-4 | 1 | 1.4999375068 |
| 1e-3 | 0.1 | 1.9085877230 |
| 1e-2 | 0.01 | 1.9851958089 |
| 1.8 | 0.00005556 | 1.1172920513 |

These are constitutive evaluations. They do not establish convergence of a PDE solution as the regularization floor is removed.

## Affine Hopf–Cole comparison

Define `b=-p_e/U_star` and the distinct total-affine initial datum `b.x+v(x)`. On the universal cover,

`C_lambda^nu[b.x+v](x) = b.x + lambda*|b|^2/2 + C_lambda^nu[v](x+lambda*b)`.

Consequently,

`T_b(x)=T_0(x+lambda*b)` and `rho_b(x)=rho_0(x+lambda*b)`.

The Hessian and determinant translate; they are generally **not equal at the same coordinate**. For a fixed-coordinate Fourier comparison, the linear multiplier acquires `exp(i*lambda*b.k)`. Linear unit gain therefore needs both the real-amplitude condition and phase compatibility `lambda*b.k in 2*pi*Z`. The source-relative residual assignment used in the primary periodic control removes the affine drift by an explicit definition of the map, not by silently treating translation as pointwise invariance.

The independent verification uses

`v=0.04*cos(x)+0.03*sin(y)+0.02*cos(x+z)`.

A direct Gaussian heat-kernel quadrature retains `b.delta_q` in its unshifted integration weights. It is compared with a separate periodic Fourier evaluation at `x+lambda*b`. Thus the test does not merely evaluate the claimed identity twice. Quadrature orders 24 and 32 per coordinate agree to roundoff.

Over six declared points:

- maximum scalar identity error: `4.44e-16`;
- maximum map identity error: `8.88e-16`;
- maximum Hessian translation error: `2.28e-14`;
- maximum determinant translation error: `1.45e-14`;
- maximum density difference at the **same**, untranslated coordinate: `0.0066710026`.

The computed shift is `(0,0,0.5599862159)`. The figure explicitly shows the translated density profile. A wrapped affine potential is never passed to a periodic FFT: its exponential is not a periodic scalar.

## Reproduction

Place the supplemental driver beside the unchanged engine and run:

```bash
python tcgs_feedback_spectrum_external_field.py --output-dir .
```

The existing requirements already include NumPy, SciPy and Matplotlib. The required engine SHA256 is `93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e`. The output JSON records the supplement's own hash, environment, fixed parameters, raw diagnostics and every check.

The results JSON is the numerical source of truth. This summary presents rounded values. The prospective isolated formulation still needs its own reference measure, mass normalization, domain/boundary registration and physical external field; none is inferred from the unit-total-mass periodic formulas.
