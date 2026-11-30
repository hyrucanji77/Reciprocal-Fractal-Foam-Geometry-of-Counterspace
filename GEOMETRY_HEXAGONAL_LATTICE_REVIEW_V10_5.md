# Hexagonal lattice and pattern-scope review — V10.5

## What the new comparison establishes

The earlier local stripes and squares are retained as results for the original cubic torus, axis-aligned external field and critical transverse unit shell. The primitive triangular torus changes the allowed critical modes while keeping V=(2*pi)^3, reference mass one and all inherited constitutive and readout constants. Its reciprocal basis columns are (1,0,0), (-1/2,sqrt(3)/2,0), and (0,0,2/sqrt(3)). The actual wave-number norm is m^2+n^2-m*n+4*l^2/3. The six shortest transverse modes admit a resonant 120-degree triad.

The lattice determines which modes are possible. Nonlinear coefficients and the explicitly declared iteration determine their interactions and stability. Thus the former square/stripe comparison and the new hexagonal control are lattice-conditioned statements, rather than a universal hierarchy of physical forms. The cubic first critical shell has no triad; that does not exclude equal-length triads in all higher cubic shells.

## Quadratic coefficient and signed branches

With h=u/U_star and F_norm=A-D, literal cosine amplitudes have gamma=lambda_star_perp*(1-r)/(4*nu)-3*lambda_star_perp^2/8. The constitutive operator has no transverse quadratic term. A complex expansion with z=A/2 instead has resonant coefficient 2*gamma. The symmetric branch obeys lambda(s)-lambda_c=-(gamma/alpha)*s+O(s^2), with alpha=-r*(1-nu*lambda_c). Its local existence is an analytic periodic bifurcation result; both signed branches must be retained.

The full critical Picard multipliers include one radial direction, two amplitude-difference directions, one locked triad phase and two neutral translations. Their leading nonconstant corrections are -gamma*s/lambda_star_perp, 2*gamma*s/lambda_star_perp twice, and 3*gamma*s/lambda_star_perp. Hence either sufficiently small nonzero sign has a growing direction. These branches are Picard saddles; existence and transcriticality do not establish stable preference. Resonant partner modes also destabilize small stripes on this same triangular lattice. Stable finite-amplitude hexagons or a fold require a separate continuation/stability result.

## Numerical status

The finalized numerical suite has **18/18 passing checks**. Both signed branches are continued, full amplitude and phase spectra are retained, and the complete flag applies only to this numerical suite. See [HEXAGONAL_FEEDBACK_BIFURCATION_SUMMARY.md](HEXAGONAL_FEEDBACK_BIFURCATION_SUMMARY.md).


The frozen response scale is 3.327652430166 and the lower crossing is 4.080871940442. The independently checked real-cosine coefficient is gamma=-1.081499559991, with heat contribution 3.070976951005 and determinant contribution -4.152476510995. Its complex-amplitude coefficient is -2.162999119981; the signed selector slope is -1.666295703927.

| Signed normalized amplitude s | Refined selector | Full relative source/readout residual |
|---:|---:|---:|
| -0.008 | 4.099974224114 | 8.506e-11 |
| -0.004 | 4.088989258851 | 7.564e-13 |
| -0.002 | 4.084568811329 | 1.352e-12 |
| -0.001 | 4.082629467728 | 2.769e-12 |
| -0.0005 | 4.081727916768 | 6.498e-12 |
| +0.0005 | 4.080061662932 | 6.962e-12 |
| +0.001 | 4.079297211236 | 3.619e-12 |
| +0.002 | 4.077906306864 | 1.714e-12 |
| +0.004 | 4.075680288730 | 9.962e-13 |
| +0.008 | 4.073483645713 | 2.094e-10 |

Independent branch refinements have a largest selector discrepancy of 4.352e-14; the largest fine full relative residual is 2.094e-10. Every continued readout passes the registered heat, Hessian and raw-mass screens. The minimum heat-to-peak ratio is 0.744486916, the minimum Cartesian Hessian eigenvalue is 0.963293162, and the largest raw mass defect is 0.000e+00.

Independent three-dimensional controls give a largest full relative residual of 2.094e-10 and an actual nonlinear Picard return error of 1.481e-11. The maximum translation-vector residual is 1.879e-08. The tested positive small amplitudes have one growing nonphase direction and the negative small amplitudes have three, consistent with the analytical saddle splitting. These are finite numerical controls at the recorded amplitudes, not a global stability classification.

Reproduce from the package root:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_hexagonal_feedback_bifurcation.py --previous-driver tcgs_nonlinear_feedback_bifurcation.py --engine tcgs_v10_complete_geometry_verification.py

The unchanged V10.4 driver supplies kernels only; its old suite is not rerun. Script SHA-256: `e405678195c3a932fb9693b690713dd3384472e1a2c737e3f56d78f8cbc5b0c2`. Results SHA-256: `9a815ac87ace894817847dd5aeab97613c081a9b5497061d8b24ae30b5bab32b`.


The numerical implementation uses physical Cartesian gradients and Hessians for the primitive cell, including physical longitudinal wave number 2*l/sqrt(3). Numerical evidence remains separate from the continuum branch proof and from a physical dynamics law. Final code, protocol and result hashes, execution refinements and complete-scope wording are preserved in the numerical result and summary.

## Readout morphology and boundary scope

The leading sum cos(theta1)+cos(theta2)+cos(theta1+theta2) has one maximum of value 3, two minima of value -3/2 and three saddles of value -1 per primitive transverse cell. The normalized determinant is 1+lambda_star_perp*s*f+O(s^2), with probability density equal to that determinant divided by V. Small amplitude-sign reversal exchanges extrema. A honeycomb wall or foam-cell statement still requires a separately registered level-set, ridge or cell-extraction rule.

The rectangle of sides 4*pi and 4*pi/sqrt(3) is suitable for displaying copies of the primitive pattern. If instead used as an unrestricted periodic domain, it also admits the half-unit mode (1/2,0), changing the onset and reference-volume problem. The primitive periodicity imposes m+n even in rectangular reciprocal indices.

For a nonuniform isolated reference, the readout tangent is -lambda*div(r0*grad(exp(nu*lambda*Delta)v)); it is not Fourier diagonal. A separately normalized uniform whole-space comparison has m(kappa)=(lambda/c_b)*exp(-nu*lambda*kappa^2), with first threshold in the long-wave limit. A finite neutral circle then bounds already amplified lower wave numbers; it is not a first isolated finite-dimensional kernel. Uniform positive density on all space is an infinite background and cannot be substituted for a finite unit-mass reference.

## Physical obligations and preservation

The V10.4 joint Gate-0 files are unchanged. Complete immutable rules and independent inputs must precede independent xi identification, which precedes target-curvature evaluation and joint compatibility. The physical reference measure, mass, U_star, a_star, external field, stationary background and isolated boundary conditions remain unresolved. No target fit, physical wavelength, physical temporal stability, global Solar-System quadrupole or joint observational likelihood is supplied by the new periodic result.

This revision is 10.0.5-predeposit. All 146 previous ledger records remain in their original order. Of these, 145 rows retain their exact bytes; the one square/stripe stability row is extended only by an exact field-prefix append. The original six metadata files are archived under baseline/v10_4_before_triad/. Every prior numerical JSON value block remains byte-identical, and the new v10_5 block records the current scope. No DOI or physical acceptance is assigned.
