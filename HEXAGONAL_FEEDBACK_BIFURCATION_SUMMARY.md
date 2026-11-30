# V10.5: signed hexagonal branches on a true triangular reciprocal lattice

The new calculation verifies the resonant quadratic coefficient, continues both signed small-amplitude hexagonal branches, and restores amplitude-symmetry-breaking and phase perturbations in the actual nonlinear field-inverse Picard derivative. Both signed near-onset branches are saddles of that stated numerical iteration. A branch obtained in the D6 fixed space does not establish its stability in the full mode space, and no preferred physical hexagonal morphology is inferred.

## Lattice, volume, and mass registration

The reciprocal basis is $b_1=(1,0,0)$, $b_2=(-1/2,\sqrt3/2,0)$, $b_3=(0,0,2/\sqrt3)$. Integer Fourier indices therefore have physical squared wave number $m^2+n^2-mn+4\ell^2/3$. The six transverse critical vectors are $\pm(1,0)$, $\pm(0,1)$, and $\pm(1,1)$; there are no positive subcritical lattice wave numbers below one.

The dual physical cell has columns $(2\pi,2\pi/\sqrt3,0)$, $(0,4\pi/\sqrt3,0)$, and $(0,0,\sqrt3\pi)$. Thus the larger triangular planar-cell area is offset by the explicitly chosen height $L_z=\sqrt3\pi$, preserving $V=(2\pi)^3$, reference mass one, and reference density $1/V$. This preserves the inherited transverse response scale and lower critical selector. It is a declared mathematical torus, not a derived physical source geometry.

Computational angles satisfy $x=\theta_1$, $y=(\theta_1+2\theta_2)/\sqrt3$, $z=\sqrt3\theta_3/2$. All gradients, Hessians, flux divergences, and determinants use physical Cartesian components. Using an untransformed rectangular angular Hessian would give a different determinant and is explicitly rejected by a negative control. The figure displays the same primitive cell after a rigid planar rotation; it does not introduce a rectangular supercell or its subharmonics.

The constants remain beta=0.45, delta=0.0001, a_star=0.13270503772713213, U_star=0.1706249626380529, G=1, nu=0.05, and p_e=-1.8*a_star*e_z. The positive floor, code-unit external field, source-relative readout assignment, volume, and mass are all explicit. Physical Gate-0 calibration remains incomplete.

## Residual, amplitude normalization, and quadratic coefficient

The residual is $F_{\rm norm}(h,\lambda)=V\mathcal A(U_*h)/(4\pi G)-(\rho[h;\lambda]-1)$, where $h=u/U_*$, $\mathcal A(u)=-\nabla\cdot[\mu(|p_e+\nabla u|/a_*)(p_e+\nabla u)]$, and the perturbation-only heat readout has $\Phi_0=-h$. It is a normalized residual of the registered code-unit model, without physical calibration.

For real cosine amplitudes the critical residual is $G_i=\alpha(\lambda-\lambda_c)A_i+\gamma A_jA_k+O(3)$. At equal amplitudes $A_i=s$, the corrected branch is $h=s[\cos\theta_1+\cos\theta_2+\cos(\theta_1+\theta_2)]+w$. The complex Fourier amplitude is $z_i=A_i/2$, so its quadratic coefficient is $2\gamma$, not $\gamma$.

The transverse scale is 3.32765243016573; the lower critical selector is 4.08087194044235. The next transverse-shell gain is 0.664920899152, and the first longitudinal gain is 0.836170717909.

| Quantity | Value |
|---|---:|
| alpha | -0.649044198722937 |
| gamma, real cosine convention | -1.08149955999053 |
| Heat contribution to gamma | 3.07097695100492 |
| Cartesian determinant contribution | -4.15247651099545 |
| Complex-amplitude quadratic coefficient | -2.16299911998106 |
| Signed branch slope d lambda/ds at zero | -1.66629570392662 |

Explicitly, with $r=e^{-\nu\lambda_c}$ and $c=\lambda_{*,\perp}=\lambda_c r$, $\gamma=c(1-r)/(4\nu)-3c^2/8$. The signed branch slope is $-\gamma/\alpha$. A separate Fourier heat/determinant polynomial calculation and centered second differences in both the three-wave direction and a resonant two-wave direction verify this normalization.

The polynomial gamma error is at most 2.887e-15 relative. Centered-difference extrapolation gives a maximum relative error of 7.046e-12.

## Actual signed nonlinear continuation

The solver fixes signed s and solves the selector together with all retained D6-invariant complementary harmonics. It uses complete physical reciprocal-vector orbits rather than a rectangular selection of modes. It starts locally and follows corrected points of each polarity independently.

| Signed h amplitude s | Corrected lambda | Full refined relative residual |
|---:|---:|---:|
| -0.008 | 4.099974224114 | 8.506e-11 |
| -0.004 | 4.088989258851 | 7.564e-13 |
| -0.002 | 4.084568811329 | 1.352e-12 |
| -0.001 | 4.082629467728 | 2.769e-12 |
| -0.0005 | 4.081727916768 | 6.498e-12 |
| 0.0005 | 4.080061662932 | 6.962e-12 |
| 0.001 | 4.079297211236 | 3.619e-12 |
| 0.002 | 4.077906306864 | 1.714e-12 |
| 0.004 | 4.075680288730 | 9.962e-13 |
| 0.008 | 4.073483645713 | 2.094e-10 |

At the smallest signed pair s=+/-0.0005, the centered selector slope is -1.66625383565, with relative error 2.513e-05 from the predicted -gamma/alpha. This uses the already computed two branches and cancels their even selector correction; individual one-sided slopes have the expected O(s) correction.

Physical reciprocal radii 6 and 8 on odd angular grids 25 and 33 give a maximum selector difference 4.352e-14, a maximum coefficient difference 2.133e-11, and a refined full relative residual at most 2.094e-10. The minimum heat ratio is 0.744486916, the minimum physical Hessian eigenvalue is 0.963293162, and the maximum raw mass defect is 0.000e+00. No clipping or density renormalization is applied.

Independent 3D embeddings on grids 25 and 33 pass the physical metric through the unchanged field/readout engine. The largest full feedback relative residual is 2.094e-10; an actual nonlinear Picard step returns the branch to 1.481e-11 relative. Centered perturbations in nonzero physical longitudinal modes check the flux and readout Jacobians.

## Full critical Picard splitting and scope

At a computed branch fixed point $u=P(u)$, the actual iteration derivative is $DP=J_{\mathcal A}(u)^{-1}(4\pi G/V)D\rho(u)$, evaluated through a generalized Fourier eigenproblem. Away from a fixed point, the inverse field Jacobian is instead evaluated at $P(u)$. The formula in the frozen stability protocol is used only at the computed branch fixed points. Near equal signed amplitude s, the nontranslation multipliers are $1-\gamma s/c$ (radial amplitude), $1+2\gamma s/c$ (two amplitude-difference directions), and $1+3\gamma s/c$ (locked triad phase), plus $O(s^2)$. Exactly two independent translations are neutral. Removing all three phase directions would conceal the locked-phase instability.

Because gamma is negative, positive s has one growing radial direction, while negative s has two growing amplitude-difference directions and one growing locked-phase direction. Thus both sufficiently small signed branches are saddles of the specified iteration. This claim concerns numerical iteration, not physical time.

| Signed s | Nonphase multipliers outside unit circle | Largest nonphase modulus |
|---:|---:|---:|
| -0.004 | 3 | 1.003894009313 |
| -0.001 | 3 | 1.000975305086 |
| -0.0005 | 3 | 1.000487606730 |
| 0.0005 | 1 | 1.000153630842 |
| 0.001 | 1 | 1.000289455513 |
| 0.004 | 1 | 1.000724909647 |

The full complex tests use physical transverse reciprocal radii 4 and 6, restoring perturbations outside the D6 fixed space, and longitudinal sectors ell=0,1,2. The largest phase eigenvalue error is 1.010e-14; the largest projected translation-vector residual is 1.879e-08. The leading multiplier remainder is checked for quadratic small-amplitude scaling. Continuation reaches |s|=0.008, whereas the evaluated stability points reach |s|=0.004. The near-onset result does not exclude later folds or distant stable branches. These finite calculations do not alone prove a continuum existence theorem or certify every continuum perturbation.

The signed density sections are smooth peaks and columns. A negative polarity can place two maxima per primitive cell in a honeycomb arrangement, but that does not define a wall network. Walls, level sets, ridges, and their topology need a separately declared extraction rule. Neither the existence calculation nor the near-onset saddle result establishes a preferred physical morphology.

## Reproduction and provenance

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_hexagonal_feedback_bifurcation.py --previous-driver tcgs_nonlinear_feedback_bifurcation.py --engine tcgs_v10_complete_geometry_verification.py
```

The new driver imports only the unchanged V10.4 numerical kernels and the unchanged V10 engine. It does not rerun their previous suites or modify their files. NumPy, SciPy, and Matplotlib are the existing dependencies. All new numerical and plotting outputs use the V10.5 prefix.

All initially registered numerical screens passed; no cutoff, viscosity, lattice, acceptance-threshold, or physical-model refinement was required. The final refresh corrects figure labels, clarifies matrix serialization and the fixed-point derivative scope, and states provenance fields; it does not change the numerical algorithm.

The original pre-execution protocol and the final unchanged protocol both have SHA-256 `f50084ad87d63d0e27ddd4369f303277dddf4bfbe94246be3c596a2954df2bba`. The initial registration precedes this driver's numerical coefficient evaluation; it does not claim to precede the independently supplied analytic formula.

Unchanged V10.4 driver SHA-256: `9fdc56b3f93fb569b3822601cdc986e4ebc1b6ae64df35a330c04066a75d237f`. Unchanged V10 engine SHA-256: `93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e`.

Final check status: **18/18 checks passed**. `complete=true` means this numerical suite is complete only. Physical Gate-0, isolated physical feedback, source calibration, and observational tests remain incomplete.
