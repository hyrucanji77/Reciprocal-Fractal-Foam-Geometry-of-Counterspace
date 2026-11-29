# Feedback boundary, background and physical-scale policy — V10.3

**Recorded:** 29 November 2026. **Status:** prospective design record extending the V10.2 constitutive and feedback choices. This record is not an independently timestamped preregistration, a complete physical feedback model, or a completed observational protocol. Physical execution remains blocked by the specific source-calibration and reference-measure requirements stated below.

The machine-readable companion is `feedback_boundary_background_registration_v10_3.json`. The existing classifications are retained: **MAP** for a declared cartographic proposal, **MD** for a conditional mathematical derivation, **NR** for a numerical report and **OQ** for an open requirement.

## 1. Primary physical boundary and external background — MAP/OQ

The chosen physical target is a **localized isolated perturbation in an independently declared nonzero external field**. Write `U=p_e·x+u`, with `p_e=grad U_e` the constant potential gradient and `grad u -> 0` at large distance. A finite outer boundary is a numerical truncation of that problem; its position must be varied independently of the source scale.

The periodic cube remains an auxiliary operator and implementation control. Its fundamental wavelength is not identified with source structure. Register the external field's magnitude, physical-versus-Newtonian convention, sign, units, orientation, environmental provenance and relation to the source independently of the target kinematics. For periodic controls, also register its orientation relative to the reciprocal lattice. If the convention `U_e=-g_e·x` is used, then `p_e=-g_e`; the sign linking this symbol to measured acceleration must be stated explicitly.

The nonzero-background tangent is `A_e=mu_e I+y_e mu'_e e_hat⊗e_hat`. Its directional response can support controlled tests. It does not determine a nonlinear feedback branch or select a unique physical wall pattern. At a fixed wave-number magnitude, the transverse direction minimizes the response scale only when that direction is available on the declared reciprocal lattice. The factor-two constitutive anisotropy requires the window `delta << y_e << 1`; a fixed positive regularization floor gives an isotropic zero-field tangent.

## 2. Perturbation assignment and affine translation — MAP/MD

The new periodic external-field control evaluates the constitutive flux with the **total gradient** `p_e+grad u`, while its readout input is explicitly `Phi_0=-(u-mean(u))/U_star`. Background subtraction is a new declared source assignment. It is not merely the previously admitted additive-constant gauge freedom, and its transfer to an isolated physical readout is not automatic.

For the distinct total-affine assignment, the exact identity is

`C_lambda^nu[b·x+v](x)=b·x+(lambda/2)|b|²+C_lambda^nu[v](x+lambda b)`.

Consequently, `T_b(x)=T_0(x+lambda b)` and the determinant density is translated by `lambda b`. It is not pointwise invariant at fixed source coordinates. The Fourier multiplier acquires the phase `exp(i lambda k·b)`; unit eigenvalue requires both unit real gain and phase one. A source transported by the same translation defines a separate registered comparison. An ordinary periodic FFT of the affine exponential does not implement the required quasiperiodic or universal-cover heat operation.

## 3. Isolated reference measure and normalization — OQ

The isolated reference measure, its physical mass normalization and its stationary background have **not yet been derived or selected**. They block physical coupled execution. The periodic contrast uses uniform reference density `1/V`; sending `V` to infinity changes that density and the corresponding response scale. There is no normalized uniform reference measure on all of three-dimensional Euclidean space.

A weighted pullback `r_0(T(x)) det DT(x)` is an available construction once `r_0`, its mass and its background are independently registered. Its derivative contains gradients of `r_0` and generally is not diagonal in Fourier modes. It therefore does not inherit the uniform-torus gain formula without further analysis.

The existing normalization policy remains: `U_star` is fixed independently of **lambda, nu and every feedback iterate**. The retained numerical value `0.1706249626380529` is a fixture normalization, not a physical calibration. Coupled source and branch conditions constrain the admissible selector set, which can be empty or nonunique. The scalar semigroup still compares one fixed input at one fixed nu.

## 4. Acceleration scale: source rule only — MAP/OQ

The primary physical route is explicitly

`a_star = xi c² <|H|>_Sigma = kappa c²/L_src`,

with `kappa=xi L_src <|H|>_Sigma`. **There is no free a_star fit and no invented a_star prior.** The immersion, curvature scalar and normalization, carrier and averaging measure, coefficient xi, source length, physical units and common transfer rule must be specified independently of the target kinematics. Indirect retuning of xi, kappa, L_src or the averaging prescription to absorb a discrepancy is equally excluded.

The numerical physical value and its provenance remain open. This record does not claim a completed `(kappa,L_src)` calibration. The foundational formulation explicitly distinguishes explaining the scale geometrically from deriving its measured numerical value; see [Arellano-Peña, §8.2, equations (30)–(31), printed page 13](https://doi.org/10.20944/preprints202511.1472.v2). Missing geometry, averaging or coefficient data must be supplied before an observational fit can be executed under this source-only policy.

The older `1.2e-10 m/s²` algebraic plotting convention and the code-unit fixture value `0.13270503772713213` are retained at their original illustrative roles. Neither is adopted as the physical calibration of this protocol.

The scale sensitivity is mathematically explicit. For the unregularized algebraic comparison at fixed beta and fixed positive g_bar, define `L_mu=y mu'_beta(y)/mu_beta(y)`. Then

`d ln nu_beta(g_bar/a_star)/d ln a_star = L_mu/(1+L_mu) > 0`.

It follows from `d ln x/d ln y=1+L_mu`, `nu_beta=y/x` and `x=g_bar/a_star`. Raising a_star can partially compensate the fixed-scale boost deficit, which is why independent scale registration is necessary. This identity neither licenses fitting that scale nor shows that a single rescaling matches every template point; it is not the response formula for a general global external-field boundary problem.

## 5. Constitutive and numerical obligations retained

The primary constitutive candidate remains **beta fixed at 0.45**, with singleton support, no fitted beta and no additional softening parameter. The six beta values remain descriptive sensitivity calculations.

Unit-gain bounds restrict modal criticality in a declared tangent. They do not prescribe grid size or establish a nonlinear branch. Representation of the modal band, nonlinear harmonic and Hessian convergence, heat-field precision, raw mass residual, density refinement and isolated-boundary truncation must be checked separately. The rejected low-nu readout is not automatically repaired by increasing N. Positive-kernel or higher-precision evaluation may be needed where FFT cancellation controls the logarithm. The numerical screens are not described as independently preregistered.

## 6. Relation to the observational joint test

Constitutive implementation, unit conventions, external-field registration and an independently calibrated physical scale can be shared with the Solar-System analysis. One periodic background cube does not solve the Cassini problem. The localized source, global boundary solution, matching conditions and signed quadrupole prediction remain separate requirements. Measurement release, nuisance treatment, sample selection and held-out decision rules must also be completed; overlapping Cassini analyses cannot be multiplied as independent evidence.

The present decision fixes the intended boundary, background and source-scale route. It does not close the outstanding isolated measure, physical calibration, nonuniform feedback or quadrupole problems. Those missing inputs are explicit execution conditions, rather than parameters available for unregistered target-specific adjustment.
