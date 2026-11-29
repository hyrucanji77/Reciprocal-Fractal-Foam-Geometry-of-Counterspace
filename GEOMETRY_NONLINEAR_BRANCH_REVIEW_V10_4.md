# Nonlinear branch and joint registration review — V10.4

## What is now established

The registered periodic scalar feedback problem has analytic local nonuniform stripe and square branches. The proof restricts the four-dimensional real critical eigenspace to the relevant symmetry spaces, verifies the simple-eigenvalue and transversality hypotheses, and retains quadratic complement slaving in the cubic reduction. Both branches are supercritical. Their reference is the uniform probability density 1/V with total mass one; they are z-independent solutions of the declared three-dimensional periodic equation.

For the explicitly defined nonlinear field-inverse Picard map, the local criterion C_s>C_x gives transverse instability of stripes and linear orbital stability of squares modulo two translation phases. The remaining local spectrum is controlled by the noncritical gap. This is numerical-iteration stability. It does not assign physical time to the selector or identify the periodic wavelength with a source invariant.

Accordingly, local_periodic_feedback_branch_proved=true and local_periodic_feedback_branch_solved=true have a precise mathematical scope. The physical_density_feedback_solved flag remains false. Earlier ledger entries reporting feedback as open are retained as historical records; this revision advances their local periodic component.

## Analytic coefficients and numerical branches

The frozen numerical choice retains beta=0.45, delta=0.0001, a_star=0.1327050377271321, U_star=0.1706249626380529, G=1 and p_e=-1.8*a_star*e_z. The illustrative nu=0.05 is fixed before coefficient inspection. The lower critical selector is 4.080871940442; the transverse response scale is 3.327652430166.

In normalized h=u/U_star amplitudes, the self and cross cubic coefficients are 18.594648072690 and 9.608829135592. In literal potential amplitudes and the code-unit source-density residual, they are 15.091091428571 and 7.798357809186. These normalizations are not interchangeable. The nonlinear solver constrains the leading amplitude and solves the selector together with the complementary harmonics.

| Literal potential amplitude | Stripe selector | Square selector |
|---:|---:|---:|
| 0.0005 | 4.081117966441 | 4.081245342514 |
| 0.001 | 4.081856128932 | 4.082368558735 |
| 0.002 | 4.084810040696 | 4.086905574885 |
| 0.004 | 4.096645529493 | 4.105699871900 |
| 0.006 | 4.116439242142 | 4.138892765537 |

All 12 final verification checks pass. The numerical complete flag refers only to execution of this suite. Independent odd-grid and spectral-truncation refinements have a largest selector difference of 2.220e-14; the largest refined full collocation relative residual is 2.326e-11. All continued states pass the heat, Hessian and raw-mass screens. The minimum heat-to-peak ratio is 0.317370446, the minimum Hessian eigenvalue is 0.885364711, and the maximum raw mass defect is 0.000e+00.

Independent embedding into the unchanged three-dimensional engine gives a maximum full feedback residual of 2.341e-11 and an actual nonlinear Picard return error of 1.446e-11. Longitudinal perturbations check the constitutive and determinant Jacobians. The finite Fourier stability records include transverse phases and k_z=0,1,2; they support the stated behavior on the evaluated approximations and do not independently establish continuum existence or all-mode stability.

The coarse phase-screen failure and subsequent accepted refinement remain visible in the numerical record. Model parameters and the screening threshold were not altered to obtain the accepted result. This numerical history is not represented as independently timestamped preregistration.

## Joint registration and physical obligations

The new joint record specifies one package for the source geometry, curvature and averaging, reference measure and mass, a_star, U_star, external field, boundary conditions, coordinates, units and uncertainty dependencies. The required order is complete rule and input freeze; independent coefficient resolution; target-curvature and output evaluation; joint compatibility; physical solve; target comparison. A preencoded target-a_star/curvature ratio remains forbidden back-solving. The boundary-variation proposition does not derive xi.

A probability reference density requires a separately registered physical mass. A constant positive cosmic mass density on infinite space instead defines an infinite background and requires a distinct excess-density formulation. For a conditional uniform physical reference, Lambda_star,e=mu_eff*U_star/(4*pi*G*rhobar) has units of length squared. The dimensionless selector has an additional L0^-2. The FLRW identity 4*pi*G*rhobar_m=(3/2)*Omega_m*H0^2 follows from declared mass-density definitions and supplies no empirical value or automatic source identification.

The conditional bridge mean(|H|)=gamma*H0/c gives a_star=xi*gamma*c*H0. Obtaining c*H0/(2*pi) requires the independently fixed product xi*gamma=1/(2*pi), and equality to 2*c^2/Theta requires Theta=2*c/(xi*gamma*H0). No unspecified horizon convention supplies these conditions.

Shared cosmological inputs may generate multiple fixed outputs; their correlations must be propagated and their data likelihood used once. They are not automatically double counting or source derivation. The numerical physical xi, curvature, isolated reference measure, mass, U_star, acceleration scale and external field remain undetermined. No free a_star fit or prior is added. Physical isolated feedback, the global Solar-System quadrupole, and the observational joint test remain open.

## Preservation and version

This package is 10.0.4-predeposit, V10.4. All 126 earlier ledger rows are retained as an exact byte prefix and 20 scoped rows are appended. Previous numerical blocks remain unchanged. Exact copies of the six preceding root metadata files are in baseline/v10_3_before_bifurcation/. Earlier engines, outputs and arithmetic mathematics retain their achieved scope. No DOI or completed physical acceptance is assigned.
