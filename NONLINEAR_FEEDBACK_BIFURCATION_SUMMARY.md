# V10.4: nonlinear feedback branches in the registered periodic model

The calculation finds and continues nonuniform stripe and square solutions of the previously registered positive-floor, external-field periodic feedback equation. Both families are supercritical at the lower transverse fundamental crossing. In the tested Fourier approximations of the actual source/readout Picard iteration, stripes have two amplifying transverse perturbations; squares have contracting nonphase perturbations and two neutral translations. These are mathematical results for the stated periodic model. The numerical controls alone are not a continuum existence proof, an isolated-source solution, or a physical-time stability calculation.

## Frozen model and viscosity

The equation is $F_{\rm phys}(u,\lambda)=\mathcal A(u)/(4\pi G)-(\rho[u;\lambda]-1)/V=0$, with $\langle u\rangle=0$, $\mathcal A(u)=-\nabla\cdot[\mu(|p_e+\nabla u|/a_*)(p_e+\nabla u)]$, and $V=(2\pi)^3$. Here $F_{\rm phys}$ denotes the source-density residual in registered code units; its symbol does not imply a physical calibration.

The constitutive law is $\mu(y)=\delta+(1-\delta)(1-e^{-y-\beta y^3})$, with $\beta=0.45$, $\delta=10^{-4}$, $a_*=0.13270503772713213$, $U_*=0.1706249626380529$, $G=1$, and $p_e=-1.8a_*e_z$. The value $y_e=1.8$ is a declared total-gradient code-unit convention; it is not an observed Galactic field.

The readout uses only the perturbation: $\Phi_0=-u/U_*$, $C=2\nu\log[e^{\nu\lambda\Delta}e^{\Phi_0/(2\nu)}]$, and $\rho=\det(I+\lambda D^2C)$. The full external gradient remains in the constitutive flux. The reference mass is fixed at one; no density normalization is applied after evaluation.

The viscosity nu=0.05 was fixed before cubic coefficient inspection. The lower transverse crossing is lambda_c=4.08087194044235. At that crossing, the next transverse shell has gain 0.815426820231, and the longitudinal fundamental has gain 0.895021135073. The four real transverse fundamental modes are therefore isolated from the remaining linear modes. This is an illustrative model choice, not a parameter fit or observational preregistration.

## Normalization and normal form

The literal potential amplitudes are defined by $u=A_u\cos x+B_u\cos y+w$, with $w$ orthogonal to the mean and both critical cosines. The source-density residual in registered code units has cosine projection $F_x=A_u[\alpha_u(\lambda-\lambda_c)+g_s A_u^2+g_c B_u^2+\cdots]$. Its exchanged equation gives $F_y$. Quadratic complement slaving is included; vanishing direct quadratic critical projection does not mean that quadratic nonlinearities vanish.

For comparison with the normalized mathematical formulation, let $h=u/U_*$ and $F_{\rm norm}(h)=V F_{\rm phys}(U_*h)$. Then $A_h=A_u/U_*$, $C_s=VU_*^3g_s$, $C_x=VU_*^3g_c$, and $\alpha_h=VU_*\alpha_u$. A coefficient multiplying $A_h^2$ in the selector shift equals the corresponding coefficient for $A_u^2$ multiplied by $U_*^2$.

| Quantity | Source-density residual in registered code units, potential amplitude | Normalized determinant residual, h amplitude |
|---|---:|---:|
| Linear parameter coefficient | -0.015335293705079 | -0.64904419872294 |
| Self cubic | 15.091091428571 | 18.59464807269 |
| Cross cubic | 7.7983578091862 | 9.6088291355916 |
| Stripe selector shift per amplitude squared | 984.07580048978 | 28.649278599635 |
| Square selector shift per amplitude squared | 1492.59933836 | 43.453862254335 |

The quadratic complement is $w=t_2(A_u^2\cos2x+B_u^2\cos2y)+t_m A_uB_u\cos x\cos y+O((|A_u|+|B_u|)^3)$.
Here t_2=8.7447743937196 and t_m=52.831969304551. In h amplitudes the corresponding values are 1.4920768042066 and 9.0144527886837.

An independent Fourier polynomial expansion of the heat/readout map agrees with the analytic cubic coefficients to 3.553e-15 relative. Centered positive/negative amplitude sequences solve the nonlinear complement before projection; extrapolation agrees to 2.790e-09 relative. The sequences retain the coarser amplitudes and explicitly show their higher-order contamination.

## Actual amplitude-constrained nonlinear continuation

The stripe subspace is independent of y and z and even in x. The square subspace is independent of z, even in x and y, and invariant under x-y exchange. These are exact invariant subspaces of the registered 3D equation. The branch solver fixes the critical cosine amplitude, solves all retained complementary cosine coefficients together with lambda, and corrects a predictor from the preceding branch point. No rescaling is applied to make a one-pass output resemble a source.

| Potential amplitude A_u | Stripe lambda | Square lambda |
|---:|---:|---:|
| 0.0005 | 4.081117966441 | 4.081245342514 |
| 0.001 | 4.081856128932 | 4.082368558735 |
| 0.002 | 4.084810040696 | 4.086905574885 |
| 0.004 | 4.096645529493 | 4.105699871900 |
| 0.006 | 4.116439242142 | 4.138892765537 |

Independent continuation calculations use cosine cutoffs 10 and 14 on odd grids 41 and 65. The maximum selector difference is 2.220e-14; the maximum coefficient difference is 1.653e-12. The largest refined full collocation relative residual, including modes outside the solved coefficient equations, is 2.326e-11.

All continued readouts pass the unchanged heat-floor, Hessian-positivity, and raw-mass screens. Across both grids, the minimum heat-to-peak ratio is 0.317370446, the minimum Hessian eigenvalue is 0.885364711, and the largest raw mass defect is 0.000e+00. No heat, density, or Hessian clipping is used.

The largest-amplitude stripe and square are independently embedded on odd 3D grids 33 and 49 and evaluated by the unchanged V10 engine. The maximum full feedback residual is 2.341e-11. Applying the actual nonlinear field inverse to the readout source returns the branch within 1.446e-11 relative. Centered 3D perturbations with nonzero longitudinal modes verify both the flux and determinant Jacobians with quadratic error reduction.

## Stability of the stated Picard iteration

The tested iteration is $P(u)=\mathcal A^{-1}[(4\pi G/V)(\rho[u]-1)]$, with the mean-zero gauge. At a branch, its derivative is $DP=J_{\mathcal A}^{-1}(4\pi G/V)D\rho$. The numerical calculation solves the generalized Fourier eigenproblem $Bv=zAv$, where $A=J_{\mathcal A}$ and $B=(4\pi G/V)D\rho$. Stability means amplification or contraction under this explicitly defined numerical iteration; no physical time is introduced.

The accepted transverse Fourier cutoffs are 6 and 8, with full complex modes, so the stability calculation restores both sine phases and perturbations outside the steady stripe/square symmetry restriction. Longitudinal Fourier sectors kz=0,1,2 are evaluated; negative sectors are conjugates. This finite numerical coverage does not by itself certify every continuum perturbation.

| Branch | A_u | Largest nonphase modulus, kz=0 | Largest modulus, kz=1 | Largest modulus, kz=2 | Neutral translations |
|---|---:|---:|---:|---:|---:|
| stripe | 0.002 | 1.0003695627 | 0.8952282914 | 0.4850204663 | 1 |
| stripe | 0.006 | 1.0032245365 | 0.8968213689 | 0.4828005387 | 1 |
| square | 0.002 | 0.9992647564 | 0.8950955741 | 0.4847083444 | 2 |
| square | 0.006 | 0.9938794118 | 0.8951332902 | 0.4787825014 | 2 |

The accepted-cutoff nonphase radii differ by at most 1.003e-12. The largest phase eigenvalue error at accepted cutoffs is 1.456e-12. The projected translation-vector residual is at most 3.065e-08 at both accepted cutoffs. Stripes have two growing transverse directions in these tests, while square nonphase multipliers remain inside the unit disk.

## Numerical refinement history and limits

The registered code-unit model and nu were frozen before inspecting the cubic coefficients. The initial cutoff-10 branch had a largest full residual of about 3.4e-8, which prompted the cutoff-14 refinement. The first cutoff-4 stability calculation had a projected translation-vector residual of about 3.3e-5 and failed the 2e-7 screen, despite accurate phase eigenvalues. Its records remain in the results as an unresolved coarse diagnostic; both accepted cutoffs 6 and 8 satisfy the original threshold. The smaller centered amplitude 0.00025 resolves the asymptotic coefficient convergence. These numerical error-control refinements are documented after execution and are not represented as independent preregistration.

The branch geometry is tied to the registered periodic box. The computation does not assign this wavelength to a physical source, determine a unique selector, solve the isolated-boundary/reference-measure problem, calibrate the physical acceleration scale, compute a Cassini quadrupole, or classify all viscosities and external fields. Any continuum branch-existence or local-stability theorem must be assessed separately from these numerical controls.

## Reproduction and provenance

Run the script beside the unchanged V10 engine, or pass its path:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_nonlinear_feedback_bifurcation.py --engine tcgs_v10_complete_geometry_verification.py
```

Dependencies are NumPy, SciPy, and Matplotlib, already present in the earlier numerical package. The script writes new results, the summary, and standalone PNG/PDF figures; it does not overwrite prior engines or prior outputs.

Initial pre-coefficient protocol SHA-256: `47729c0dd38c9a0c7aa51d5c249609bc2a2dd32c3888f55bba9a868bd343846f`. The protocol includes the deterministic reconstruction rule for that original registration plus separate post-execution refinement notes.

Unchanged V10 engine SHA-256: `93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e`.

Final check status: **12/12 checks passed**. The complete flag is `true` and means this numerical control suite is complete only. Physical Gate-0 registration remains incomplete.
