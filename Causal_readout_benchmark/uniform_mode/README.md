# Uniform temporal-mode response

Run the following command in this folder. The script can also be invoked by absolute path from any directory. It requires NumPy, SciPy and mpmath. The original environment uses Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python uniform_verification.py
```

The script writes three CSVs and one JSON file to its own `data/` subfolder. All mesh and coefficient lists are explicit near the start of the script. The computations are deterministic. The earlier and later windows are [0, 1/4] and [3/4, 1] in a periodic unit box with unit operational duration. The uniform grids use N = 4m + 2 time intervals, so both interior window edges coincide with dual faces. Each endpoint has time weight 1/(2N), every interior node has weight 1/N. All gains measure forcing-density L² in the later window to state L² in the earlier window. The initial incoming flux is fixed.

| File | How it is computed |
| --- | --- |
| `data/central_large_blocks.csv` | Assemble signed face contributions to every temporal balance, with the actual first and last internal faces and terminal outflow. Factor the full uniform-mode matrix. Solve every later basis vector, retaining every earlier state and both physical square-root mass factors. Compute the singular values of the fully assembled block after scaling by its largest entry. For N=4098 this entails 1025 solves on a 4099-row matrix and a 1025 × 1025 singular-value decomposition. |
| `data/upwind_exact_blocks.csv` | Integrate the conservative balances and solve the resulting tridiagonal face system for each unit integrated load using exact rational arithmetic. Check the face balances, outflow, and rank-one minors against a nonzero pivot. The physical spectral norm is then the square root of an exact weighted sum of squares. mpmath takes that square root at 90 decimal digits; the first 40 significant digits are reported. The paper’s explicit Green kernel is tested separately against every solved entry. |
| `data/spatial_modal_gains.csv` | Refit the eight interior or five endpoint neighbors with the literal least-squares design matrix. Reconstruct both spatial and temporal face fluxes. For each of the six original meshes solve every spatial Fourier index including the reflected indices, for both choices of temporal flux. Apply the same weighted block extraction and dense SVD. The Fourier zero mode gives the largest of the tested gains in each of the 12 configurations. |
| `data/signed_root_check.json` | Reconstruct the three contributions to the cubic from the interior symbol. Sample the reference nonnegative angular grid and its reflection separately at identical Courant and diffusion numbers. Handle the two explicit losses of polynomial degree as projective roots at infinity. |

For the upwind series the normalization is N times the measured gain divided by p^(N/2), with p = √5 − 2. It approaches 0.1809016994374947424. At N = 4098 the directly solved central gain is 0.1250754675106571, with N times the excess over 1/8 equal to 0.3092658587. The asymptotic coefficients and limiting constants in the note follow from its proofs.

In the floating-point computations, the reported columnwise residual is the infinity norm of the integrated balance error divided by the sum of the operator infinity norm times the solution infinity norm and the injected right-side infinity norm. The maximum is taken across all later right sides. Second singular values at the level of floating-point error are diagnostic only. The largest sampled value 0.2360679774997897 is the *reciprocal* exterior-root modulus. At its maximizing angle zero the exterior upwind root is −(2+√5). The spatially uniform theorems do not give upper bounds for all nonzero modes on arbitrary refinement paths.
