# Weighted response and clock checks

The physical box is periodic in space, with length one, operational duration one, speed 1 and diffusivity 0.01. All controls perturb a forcing density while fixing the initial numerical flux; the terminal face remains the outflow closure. The observable is the vector of nodal states in the earlier time window. It has zero direct dependence on the forcing. This section of the benchmark uses no concentrated impulse.

From this directory run:

```bash
OPENBLAS_NUM_THREADS=1 python fv_response.py
OPENBLAS_NUM_THREADS=1 python fv_response_precision.py
```

The latter command requires mpmath alongside NumPy and SciPy; its 90-digit checks are used only for selected numbers below a generic floating-point absolute error scale. The supplied configuration is `fv_response_config.json`. All runs are deterministic.

## Operators and time windows

Let P remove all but the earlier rows; let E insert arbitrary densities at every later node. The physical earlier window is [0, 1/4] and the forcing window is [3/4, 1]. The gap is 1/2. Each interval consists of whole nodal dual cells because N = 2 modulo 4. In particular, each window has temporal measure 1/4 on every mesh, including its endpoint half-volume. The quadrature on both spaces is the tensor product h*w[n] with the temporal dual widths. The state and input are taken constant on each dual cell for this norm.

J is the complete time-integrated operator per unit spatial measure. The modal weighted block is diag(sqrt(w_early)) P J(theta)^(-1) E diag(sqrt(w_late)). Each block is formed by solving for all late-time mass coordinates. Because the spatial discrete Fourier transform is unitary with a common spatial mass h, the largest singular value across all modes is the full real-space weighted operator norm. Complex conjugate modes share the same singular values. This calculation includes the incoming flux equation and the final outflow equation. It measures every distributed forcing in its discrete input space. Its convergence as the spatial/temporal samples become arbitrarily numerous remains an analytical question.

The file `data/response_operator.csv` contains both the upwind and central-time results for dt=h and dt=2 h². The 2-norm condition number belongs to the full integrated linear system in unscaled nodal Euclidean coordinates. The last column is a diagnostic scale eps*cond(J)*max(w)/sigma_min(J) for unstructured roundoff, not a certified bound on the error of any observed block. Frobenius residuals for each group of solved right-hand sides are normalized by ||J(theta)||₂ ||X||F + ||B||F. For the two upwind stresses below the diagnostic scale, `data/response_precision.csv` records the value from independently assembled modal temporal face stencils and spatial symbols, with all solves at 90 decimal digits. Before the final double SVD, each high-precision block is scaled to unit maximum absolute entry. Agreement of this check concerns the exact stencil specified in the configuration. It does not eliminate sensitivity to arbitrary perturbations of the full operator.

## Relabeling a fixed operational clock

For tau=g(s), the continuous pulled-back equation has coefficients g' a, g' D, and forcing density g' f. At the nodes its derivative is u_s=g' u_tau. The transformed discrete scheme evaluates reconstructed faces at the same physical times, using the mapped physical time offsets and u_s/g'. Label widths d[n] enclose the inverse images of physical half-faces; their exact average Jacobian is jbar[n] = w[n]/d[n]. Under cell integration the transformed coefficients are jbar[n]*(a,D). The label source density is jbar[n]*f_tau, so d[n]*f_label = w[n]*f_tau. The physical forcing mass for f_label is h*d[n]/jbar[n] and the state mass is h*d[n]*jbar[n]. The initial condition enters the same incoming flux; the final face takes the solved endpoint value. Window selection uses transformed boundary coordinates.

The clock tests independently assemble the full physical-space matrix from neighboring nodal values, gradient fits and spatial/temporal face fluxes. In addition to direct dense SVD of the full block, they solve with prescribed sinusoidal initial flux and a later spatially varying forcing, and compare the complete solution at corresponding physical nodes. The transformations are tau=1.75*s and tau=s+0.6*s*(1-s). The label grid of the latter is nonuniform. The negative control omits the cell Jacobian on the spatial coefficients, changing the equation. `data/response_clocks.csv` records integrated source strength, physical forcing norm, solution differences, matrix and operator discrepancies against the identity clock, and the negative control. Values concern a reparameterization of one physical mesh and clock; no change of spatial frame or foliation is tested.
