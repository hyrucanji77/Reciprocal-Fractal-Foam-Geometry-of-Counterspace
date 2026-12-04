# Finite-volume assembly and algebra checks

Run these commands from the directory containing `fv_system.py`, with Python, NumPy, SciPy and SymPy available.

```sh
python fourier_verification.py --output results
python literal_lsq_check.py --output results
```

The first command recreates `results/fourier_checks.json` and `results/fourier_root_sample.csv`. The second recreates `results/literal_lsq.json`. The one-line JSON fields report unrounded floating-point results. The quoted residuals below are maximum absolute values on the stated controls.

## Matrix convention

`fv_system.solve_grid(initial, forcing, h, dt, a, D, scheme)` returns the complete nodal solution on a periodic spatial grid including both time endpoints. Inputs have shapes `(M,)` and `(N+1, M)`. The forcing is a density. The incoming numerical flux equals the prescribed initial array. Each right-hand side contains the density multiplied by the temporal width of its dual cell, with the initial flux added to row zero. The half-widths at both endpoints are essential. The terminal exterior flux is the nodal terminal value. Choosing `"central"` in place of `"upwind"` averages the two reconstructed states on internal time faces. The spatial advection flux retains the upwind reconstruction in both cases.

The routine Fourier-transforms space, solves the complete coupled time system at each spatial frequency by sparse direct factorization, and recovers the physical nodal solution by inverse transform. `physical_balance` evaluates an independent physical-space flux residual per unit spatial measure. Multiplication by the spatial width gives the integrated cell balance.

## What the scripts verify

- `fourier_verification.py` substitutes the physical-root exponent through fourth order into the interior upwind Fourier symbol using exact polynomial arithmetic. The coefficients of orders zero through four vanish identically for fixed Courant and diffusion numbers. It checks the factorization of the three real parts on the unit circle. The CSV contains 14,762 sampled parameter triples, with zero and infinite projective roots retained at the explicit degree drops tested. The largest sampled inverse exterior-root modulus is 0.2360679774997897. The methods article gives the separate analytical root count and its scope.
- On real random arrays, the maximum difference between the direct face residual and the Fourier-matrix residual was 7.11e-15. The maximum discrepancy between an interior matrix row and the cubic coefficients was 1.78e-15.
- `literal_lsq_check.py` solves the unweighted fit directly from coordinate differences and neighbor-minus-node values. It uses all eight neighbors in the interior and five at each endpoint. It assembles a separate dense physical matrix by applying reconstructed face fluxes to every nodal unit vector. For seven spatial nodes and six temporal intervals with nonuniform forcing and nonzero incoming flux, the maximum fitted-gradient discrepancy against the analytical formulas was 1.43e-14. The two physical solves agreed with the independently assembled Fourier solves to 1.34e-15 (upwind) and 1.89e-15 (central). The absolute integrated mass defects were below 6.24e-16 and 3.03e-16, respectively.

The root sample is a finite sweep. The matrix and mass controls concern the specified grids and use floating-point arithmetic.
