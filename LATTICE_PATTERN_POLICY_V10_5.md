# Lattice and pattern policy — V10.5

## Registered auxiliary comparison

This extension uses the same positive-floor constitutive law, external field and perturbation-only readout as the preceding periodic calculation. It changes the primitive reciprocal lattice to columns `(1,0,0)`, `(-1/2,sqrt(3)/2,0)`, and `(0,0,2/sqrt(3))`. The corresponding direct-coordinate map is `x=theta1`, `y=(theta1+2*theta2)/sqrt(3)`, `z=sqrt(3)*theta3/2`, with every angular coordinate of period `2*pi`. The determinant is one, so the physical cell volume remains `(2*pi)^3` and the probability reference remains `1/V` with mass one.

The longitudinal period is explicitly `sqrt(3)*pi`. It is part of this new mathematical domain registration, not a physical length prediction. Keeping volume fixed preserves the inherited transverse response scale and lower unit-mode crossing. Beta stays at 0.45; nu stays at 0.05; U_star remains independent of selector, viscosity, branch amplitude and iterate. The inherited code-unit acceleration and external-field values are not physical calibration.

The domain, reciprocal metric, field orientation and boundary conditions determine available modes. The equations and the declared iteration determine their couplings and stability. The earlier square/stripe result remains valid on its original cubic torus; its claim-ledger entry is extended to state that condition explicitly. Only the original critical transverse shell excludes the relevant triad. This does not say that no other shell of a cubic reciprocal lattice contains a triad.

The primitive triangular shell contains six unit wavevectors and a resonant 120-degree triad. An unrestricted Cartesian rectangle of sides `4*pi` and `4*pi/sqrt(3)` would also admit a half-unit subharmonic and would change the onset problem. Such a rectangle may be used for display, but the solver and spectra must retain the primitive triangular periodicity. In rectangular reciprocal indices that restriction is `m+n` even.

## Coefficient and stability convention

The normalized unknown is `h=u/U_star` and the residual is `F_norm=A-D`. Each real cosine amplitude equals signed `s` on the symmetric branch. The quadratic coefficient is `gamma=lambda_star_perp*(1-r)/(4*nu)-3*lambda_star_perp^2/8`, with `lambda_star_perp=lambda_c*r`. A complex Fourier convention with coefficient `z=s/2` instead uses `2*gamma`. Both signs must be continued.

The transcritical relation is `lambda(s)-lambda_c=-(gamma/alpha)*s+O(s^2)`. Its existence alone is not a stability claim. The full critical Picard calculation retains amplitude differences, the locked triad phase and both translation phases. Its nontrivial leading multipliers are `1-gamma*s/lambda_star_perp`, `1+2*gamma*s/lambda_star_perp` twice, and `1+3*gamma*s/lambda_star_perp`; the two translations are exactly neutral. Therefore either sufficiently small nonzero sign has a growing direction. Small hexagons are saddles of the specified iteration, with no inferred physical time or preferred physical morphology.

Possible finite-amplitude stabilization, global continuation, physical pattern selection and physical foam-cell extraction remain separate questions. The periodic transverse planforms extend along the registered external field and retain a box-selected wavelength.

## Numerical record

The execution protocol is `tcgs_hexagonal_feedback_bifurcation_protocol.json`. It specifies branch amplitudes, symmetry spaces, physical reciprocal cutoffs, odd angular grids, independent residual controls and screening thresholds. Refinement may increase numerical resolution, but may not tune the constitutive law, viscosity, lattice normalization or acceptance thresholds to obtain a preferred outcome. Failed coarse screens remain visible. The final results and their hashes are recorded separately; a numerical `complete` flag never closes physical Gate 0.

This policy is recorded after the analytic triad proposal and is not represented as independently timestamped preregistration. Its execution-protocol hash records the file at policy creation; any later execution notes and final hashes remain identifiable in the numerical record.

## Isolated problem and unchanged physical obligations

For a nonuniform reference density, the pullback tangent is `-lambda*div(r0*grad(exp(nu*lambda*Delta)v))`. This is a variable-coefficient problem and does not inherit an exact critical Fourier circle. Even a separately normalized uniform whole-space background has gain `(lambda/c_b)*exp(-nu*lambda*kappa^2)` and first reaches threshold in the long-wave limit. At a later fixed selector, a neutral circle bounds an already amplified band; it is not the first isolated finite-dimensional kernel.

A positive constant density on all of space has infinite mass. The unit-mass torus cannot be sent to infinite volume with its response scale silently unchanged. The isolated reference, stationary background, physical mass, boundary compatibility and source-derived calibration remain unresolved.

The V10.4 joint Gate-0 files are preserved byte-for-byte. They retain the required order: freeze complete rules and independent inputs with target exclusions; identify xi independently; evaluate target curvature and joint outputs; check compatibility; solve; compare. Physical xi, a_star, reference mass and measure, U_star and external-field values remain null. No free a_star fit, prior, physical quadrupole or joint observational likelihood is introduced. `physical_execution_ready` and `physical_density_feedback_solved` remain false.
