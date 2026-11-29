# Joint Gate-0 provenance and calibration order — V10.4

## What this revision specifies

The prospective registration structure now treats the source geometry, reference measure and physical mass, acceleration scale, potential normalization, external field, boundary setting, units, and shared data dependencies as one package. It also places coefficient identification before evaluation of the target curvature. The V10.3 registration remains historical evidence and is not overwritten.

This closes the structure of the registration requirement. It does not supply missing physical data. The machine-readable record therefore distinguishes registration_structure_specified=true from physical_values_registered=false and physical_execution_ready=false. No independently timestamped preregistration is claimed.

The governing source is Core19, Section 2.4 (A4) and Section 8.2, equations (30)–(31), printed page 13. Its relation a_star=xi*c^2*mean(|H|) explains a possible source of the scale but does not derive a numerical coefficient or acceleration. The rule, geometry, averaging and coefficient must be independently fixed; target-by-target retuning would defeat transfer.

## Coefficient identification must precede target curvature

The registered order is:

1. Freeze the entire rule package, including the complete coefficient rule, all free constants, immutable reference inputs, and excluded target information.
2. Resolve and freeze xi through the independently justified channel. Audit direct and transitive input dependencies.
3. Evaluate the target source geometry and curvature under the fixed rules, then compute a_star and the other physical reference outputs.
4. Check the dimensions, mass, background equations, boundary assignment, uncertainty dependencies, and compatibility of the entire package.
5. Execute an admissible physical forward or coupled calculation with all normalizations held fixed.
6. Compare with the registered observables, likelihood and held-out criteria.

Merely coding a rule before evaluation is insufficient. A rule equivalent to xi=a_target/(c^2*mean(|H|)) still imports the desired answer, even when that ratio has been written down early. Neither target acceleration nor realized target curvature may appear as a direct or hidden upstream input of the coefficient channel. A named “independent” channel must be demonstrably distinct from those excluded data.

The finite-radius boundary candidate in methods Proposition 9.1, label prop:vten-boundary-candidate, does not determine xi. It derives field and shape variations from a functional with prescribed coefficients, target values and material current. The presence of a curvature term in its traction is not a relation identifying the acceleration coefficient, averaging measure, or physical potential normalization.

The earlier freeze is a prospective model restriction implementing A4, not an additional theorem attributed to Proposition 9.1 or a claim that Core19 already determines the numerical coefficient. If a target has already informed a choice, that history must remain visible; a new filename or date does not create independent preregistration.

## One package with explicit provenance

The joint package includes:

| Object | Required registration |
|---|---|
| Source geometry | Source package, metric, immersion, carrier, source length and immutable identifiers |
| Curvature | Scalar definition, sign and normalization, averaging measure/domain, fixed evaluation rule |
| Coefficient xi | Independent value or complete independent reference rule, all constants, input exclusions, provenance and uncertainty |
| Reference measure | Probability or mass-density type, volume form, weighting rule, physical mass and stationary background |
| Acceleration a_star | Derived value and units, with xi and the curvature calculation as explicit parents |
| Potential scale U_star | Independent rule and value, potential units, fixed across selector, regularization and iterate |
| External field | Magnitude, direction, sign, physical versus Newtonian convention, conversion and source provenance |
| Coordinates and units | Physical and code coordinates, length and mass units, G and c conventions, dimensional selector conversion |
| Boundary and equations | Isolated setting, source or excess density, background balance, reference pullback, regularization policy |
| Shared inputs | One node per input, its downstream uses and covariance, one measurement likelihood factor |

Every input record must identify its quantity, units, source/data release, immutable identifier or content hash, upstream dependencies, role, uncertainty model, and independence from excluded target data. Every rule records its full formula or code, constants, input list, hash, freeze record and transfer scope. Every output records its value or field file, parents, evaluation record and uncertainty dependencies.

The actual physical input and output records are still empty. The dependency skeleton is an audit structure, not a claim that an executable source recipe already exists.

## Probability, physical mass density, and a cosmic background

The earlier weighted expression r0(T)det(DT) is incomplete as a physical source until r0 is typed. If r0 is a probability density, its integral is one and its physical dimension in three Euclidean spatial coordinates is L^-3. Physical mass density is rho0=M0*r0_probability, with dimension M L^-3 and a separately registered M0. Alternatively rho0 itself may be a finite physical reference density whose integral is M0. On a general carrier, the Jacobian must refer to the registered volume forms.

A constant positive physical cosmic density on all of R3 has infinite total mass. It is neither a normalized probability density nor an isolated finite-mass reference. It can appear in a separately specified background or cosmological setting, where the field equation sources an excess density, the background has its own balance, and the mass and far-field conditions are defined. The uniform external gradient alone has zero flux divergence, so it cannot satisfy a field equation with an unsubtracted positive uniform mass source.

The current primary boundary remains the localized isolated perturbation in a registered nonzero external field. No cosmological-background model is selected by the algebra below, and the unresolved isolated reference measure is not silently replaced.

## Directional scale with a physical reference density

Take physical coordinates X, dimensionless readout input Phi0=-u/U_star, dimensionless regularization nu, and a dimensional selector Lambda of units L^2. For a separately declared constant physical density rhobar, the linear readout is

    delta rho_shadow = -(Lambda*rhobar/U_star) Delta_X exp(nu*Lambda*Delta_X) u.

The external-field tangent is

    -div_X(A_e grad_X u) = 4*pi*G*delta rho_source,
    mu_eff(Khat) = Khat^T A_e Khat
                 = mu_e + y_e*mu'_e*(Khat.ehat)^2.

Consequently

    Lambda_star,e(Khat) = mu_eff(Khat)*U_star/(4*pi*G*rhobar),
    m_e,K = (Lambda/Lambda_star,e)*exp(-nu*Lambda*|K|^2).

If x=X/L0 is the code coordinate, its selector is lambda=Lambda/L0^2 and

    lambda_star,e(Khat) = mu_eff(Khat)*U_star/(4*pi*G*rhobar*L0^2).

The factor L0^-2 is required for the dimensionless selector. For finite uniform reference mass M0=rhobar*Vphys, the dimensional expression is mu_eff*U_star*Vphys/(4*pi*G*M0). This exposes the unit-mass convention in the previous torus formula without changing its code-unit results. A variable reference density generally changes the operator and does not inherit this diagonal Fourier gain.

## Conditional cosmological identities

At a registered present epoch, define the FLRW critical mass density and matter parameter by

    rho_crit,0 = 3*H0^2/(8*pi*G),
    Omega_m = rhobar_m/rho_crit,0.

Then, purely algebraically,

    4*pi*G*rhobar_m = (3/2)*Omega_m*H0^2,
    Lambda_star,e = 2*mu_eff*U_star/(3*Omega_m*H0^2)

when the selected background density is actually rhobar_m. These are definitions and conditional identities, requiring no numerical H0 or Omega_m. The density convention is given in David W. Hogg, Distance measures in cosmology, equation (5): https://arxiv.org/abs/astro-ph/9905116v4 .

An input energy density epsilon must be converted to mass density epsilon/c^2. The component must match the source: if the gravitational source is baryonic, its reference uses the corresponding baryonic density parameter. A total-matter density is not silently substituted. The cosmological model, epoch and identification of the background with the source remain explicit assumptions.

A separate embedding bridge mean(|H|)=gamma*H0/c would imply

    a_star = xi*gamma*c*H0.

Thus the particular expression c*H0/(2*pi) requires the independent product xi*gamma=1/(2*pi). It is not derived by the boundary traction, the scale ansatz, or dimensional analysis. Comparison with the user-supplied length expression 2*c^2/Theta requires

    Theta = 2*c/(xi*gamma*H0).

If the product equals 1/(2*pi), the required length is 4*pi*c/H0. An unspecified horizon convention therefore does not establish equality. No alternative-gravity ontology or extra theory is imported by this dimensional comparison. No gamma, horizon convention, cosmological data value or numerical xi is adopted here.

## Shared input does not automatically mean double counting

A single independently specified cosmological input may generate both a density and a geometric scale through fixed rules. That is a common dependency, and the outputs are correlated. It is not automatically statistical double counting.

For a reference parameter vector theta and fixed derived-output map f, one possible conditional formulation is

    p(D_target|D_ref)
      = integral L_target(D_target|f(theta))*p(theta|D_ref) dtheta,

provided the stated conditional independence applies. The reference likelihood must not be multiplied again after it has already been used to form p(theta|D_ref). Derived reexpressions of the same datum are not independent measurements. Any overlap between reference and target observations requires the appropriate joint likelihood or covariance.

The record allows multiple deterministic outputs from one independent input. It prohibits separately adjusting xi, r0 and U_star to absorb the same target, duplicating a measurement likelihood, or presenting a shared calibration as independent confirmation. Shared cosmological provenance also does not by itself derive the source-to-readout bridge.

## Remaining physical requirements

The coefficient value or executable independent rule, physical source geometry and curvature average, isolated reference measure and background, physical mass, U_star, external field, and physical coordinate registration remain undetermined. Their null entries are intentional and block physical execution. Beta remains 0.45, no empirical a_star prior or target fit is added, and U_star retains its independence from the selector, regularization and feedback iterate.

The new record therefore answers the joint-registration and ordering issue completely at the protocol level while preserving the distinction between a specified requirement and a solved physical source.
