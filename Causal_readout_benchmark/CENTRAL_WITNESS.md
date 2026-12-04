# Central-flux lower bound on the complete slab

Run `python central_witness.py` in the benchmark directory. The output is `data/central_witness.csv`. The input is a forcing density in physical space–time L². The output is the earlier state on a spatial circle of unit length. The two time windows are [0, 1/4] and [3/4, 1]. This calculation uses the spatially uniform Fourier mode, an invariant subspace of the periodic spatial system.

## Construction

Let `ρ = 3 − 2√2`. On the uniform mode the reconstructed interior central face applied to a sequence is

    F_n(u) = (−u_{n−1} + 5u_n + 5u_{n+1} − u_{n+2})/8.

Both `(−1)^n` and `ρ^n` annihilate this interior face. On the first face the one-sided gradient adds `(z + z⁻¹ − 2)/8` for the sequence `z^n`. These contributions are −1/2 and +1/2. Thus `v_n = (−1)^n + ρ^n` satisfies the zero incoming-flux condition exactly. The extra decaying term is required at the physical boundary.

Choose an interval [a,b] strictly inside the later window. Let χ equal one up to a, decline linearly to zero at b, and stay zero afterwards. Set `u_n = v_n χ(n Δt)`. The terminal reconstructed face and outflow both vanish once the grid resolves the right plateau. The difference of the neighboring face fluxes divided by the physical dual width defines the forcing density. Once the grid resolves the temporal margins, this load is supported entirely in the later window. For the computation, the interior face subtracts the same envelope value from each sample before summation, using the exact identity `F_n(v) = 0`. This preserves exact zero support on both plateaux in floating-point arithmetic.

In the interior of the ramp, the alternating part of the forcing is exactly `2(−1)^n/(b−a)`. The boundary layer has exponentially small magnitude there. The finitely many corner rows have bounded forcing because χ is Lipschitz, so their total squared weighted contribution is of order Δt. The forcing norm tends to `2/√(b−a)`, and the earlier state norm tends to `√|I−|`. The limiting response produced by a unit-norm input is therefore `√(|I−|(b−a))/2`. Taking the supremum over interior ramps gives `liminf ‖Kcentral‖ ≥ √(|I−||I+|)/2 = 1/8` wherever the full operator is defined. The forcing sequence oscillates on the grid scale. This bound concerns the induced norm of the strong, physically weighted response.

For completeness, zero forcing and the fixed incoming flux set all face fluxes to zero. The interior null sequences have the form `A(−1)^n + Bρ^n + Cρ^(N−n)`. The two one-sided reconstructed faces give `−A+B+Cρ^N=0` and `−A(−1)^N+Bρ^N+C=0`. Zero terminal outflow gives `A(−1)^N+Bρ^N+C=0`, hence A=0. Since 0 < ρ < 1, the remaining equations force B=C=0. This establishes uniqueness of the complete central solve on the uniform mode.

## Numerical checks

The three prescribed physical ramps are unchanged through five refinements. At every refinement, the first and last nonzero load cells fall inside the declared later window. The script constructs the forcing with the stencil above, normalizes it in the physical norm, assembles the complete central system with the one-sided endpoint closures, and solves for its state. Each row records the support, input norms, solved earlier norm, predicted limit, independent balance error, state discrepancy, and linear residual. The value 1/8 is obtained by taking the supremum over ramps. Each of the three finite-ramp tests has its own analytic limit.
