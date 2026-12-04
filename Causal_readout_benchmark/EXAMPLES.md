# Accuracy, physical loads and finite-interval controls

From the directory containing `fv_system.py` run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python experiments.py
```

This command requires NumPy, SciPy and Matplotlib. It reads `examples_config.json` and writes four CSV tables and a vector PDF. All source and solution arrays are deterministic. Each spatial Fourier block is solved by sparse direct LU on the entire time interval, with independent right-hand sides batched for efficiency. The real solution is recovered before applying the observation or independently evaluating the physical-space face fluxes.

| Output | Contents |
|---|---|
| `data/fv_accuracy.csv` | 16 upwind cases. Final, maximum-over-time and space–time errors, exact-solution initial defect, refinement slopes and solved balances. |
| `data/fv_sources.csv` | 128 complete solves for individual perturbations. Input support and strength, density norms, fixed-gap readout, numerical resolution flag and local/global balance. |
| `data/fv_uniform_coefficients.csv` | 18 finite-interval solutions tested against independent exact formulas for both temporal fluxes, including odd and even interval counts. |
| `data/fv_figure3.csv` | Nishikawa Fig. 3(b) and the second parameter choice discussed in the text. All 41 times, two temporal fluxes, uniform and one-node residual changes. Both dimensional and normalized readouts are tabulated. |
| `figures/refinement_response.pdf` | Final-time sinusoidal error and earlier response to a uniform terminal load at fixed integrated strength and fixed density. |

The separate distributed-input operator experiment and clock relabelings are documented in `RESPONSE.md`. After running `fv_response.py` and `fv_response_precision.py`, run `python plot_response.py` for `figures/weighted_operator_response.pdf`. This second figure shows complete weighted future-to-past norms and rings the two points checked by 90-digit solves.

## Spatial and temporal registration

The periodic box and operational interval both have length one. The grid has M equally spaced spatial nodes and N time intervals. The time centers are the N+1 nodes, with widths w[0]=w[N]=dt/2 at the ends and w[n]=dt in the interior. The source integral is Q = sum(h w[n] f[n,j]). Initial data enter as the prescribed incoming flux. The initial nodal state is solved, as is the final outflow. The earlier observable is the spatial L2 norm of the difference from the zero-input solution, evaluated one eighth of a unit of physical time before the impulse time or the support onset of the continuous smooth profile. The CSV also records its signed spatial integral and maximum norm. At a smooth support endpoint, nodal densities may still be exactly zero. The next nonzero node is reported separately.

The smooth runs use speed 1 and diffusivity 0.01. The pure-diffusion comparison sets speed to zero. The integer spatial frequencies used here consist of one full sine wave, with k = 2π. The exact solution is exp(−D k² t) sin(k(x−a t)). M takes 16, 32, 64 and 128. The linear refinement has N=2M, dt=h/2. The quadratic refinement has N=M²/16, dt=16h². The two paths meet at M=32. All reported orders are adjacent base-two logarithmic ratios of errors in the indicated norm.

## Sources and numerical resolution

Both temporal fluxes see the same eight sources. At an interior event t=3/4 and at the terminal event t=1, three instantaneous density profiles are prescribed. A unit uniform density integrates to w[n]. A uniform impulse on that time node has density 1/w[n] and Q=1. A pulse restricted to the spatial node x=1/2 has density 1/(h w[n]) and Q=1. Its measure norm sum(h w[n] |f[n,j]|) equals one. Its forcing L2 norm (h w[n])^(−1/2) grows as the supporting dual cell shrinks. The uniform impulse has L2 norm w[n]^(−1/2).

The other two sources have compact smooth profiles. Let b(z)=exp(−1/(1−z²)) for |z|<1 and zero otherwise. Their common spatial factor is b((x−1/2)/(1/8)). The interior temporal factor is b((t−5/8)/(1/8)), supported on [1/2,3/4]. The terminal temporal factor is b((t−1)/(1/4)), restricted to [3/4,1] and smooth up to the outflow. Each full product is divided by its discrete integral. This keeps Q=1 on all meshes and leaves the physical widths fixed. All examples are nonnegative. For signed perturbations the reported L1 measure gives total variation even if Q cancels. The response of an individual source does not give an upper bound for a complete distributed-input operator.

Direct LU has no user-specified iteration stopping criterion. Each result is checked against physical flux balances. Integrated residuals are per unit spatial measure. The global mass defect is |h sum_j(U[N,j]−U_in[j])−Q|. Across the 128 perturbations, the largest cell defect is 1.51×10^−14 and the largest global defect is 1.78×10^−15. The example figure omits response norms at or below 64 eps (N+1) max(1, max|U|). This is a conservative floating-point reporting threshold, not a rigorous forward-error bound. Raw values and flags remain in the CSV. The full operator experiment has an independent condition-number diagnostic and high-precision stress checks.

## Accuracy and initial boundary

For the mixed advection–diffusion problem, final L2 errors along the linear refinement are 0.04936, 0.009025, 0.001927 and 0.0004583. Along the quadratic refinement they are 0.08235, 0.009025, 0.002298 and 0.0005935. The last adjacent orders are 2.07 and 1.95.

For pure diffusion with dt=16h², errors at t=1 have final observed order 4.00. Along the same path the maximum-in-time spatial L2 error has order 2.00 on the last pair and space–time L2 has order 3.00. These distinctions concern the complete boundary system. To see the scope of the fourth-order claim, set θ=kh and hold Fo=D dt/h² fixed. The exact Fourier coefficient is U[n]=exp(−Fo n θ²). The first reconstructed upwind face is (U[0]+A U[1])/2, with A=(1+2 cosθ)/3. The spatial flux divergence integrated over the initial half-volume is +Fo θ²/2+O(θ⁴). After subtracting the incoming unit flux, the initial-row defect is therefore −θ²/6+O(θ⁴). The integrated row coefficients are uniformly bounded at fixed Fo, so the nodal errors cannot all be o(h²) for this mode. Physical-space evaluation at the sinusoid's initial maximum gives defect/θ² = −0.159259, −0.164784, −0.166194 and −0.166548. The CSV distinguishes this exact-field consistency defect from the computed solution's roundoff-sized balance.

## Uniform terminal impulse

For zero incoming flux and integrated uniform terminal strength Q, every internal numerical time flux vanishes and U[N]=Q. The exact finite-interval solutions used for validation, with n=N−k and the powers interpreted literally for integer indices, are

```text
p = sqrt(5)−2,  b = −(2+sqrt(5)),  g = −(1+b)/(1+p)
upwind:  U[n]/Q = (b^(n−N) + g b^(−N) p^n)/(1 + g b^(−N) p^N)
r = 3−2sqrt(2)
central: U[n]/Q = 0.5 ((−1)^k + (r^k + (−1)^N r^n)/(1 + (−1)^N r^N))
```

The uniform upwind face equations yield U[1]=−U[0] and the two remaining powers p and b. For central flux the interior zero-flux recurrence has roots −1, r and 1/r. The bottom and top internal faces read 3U[0]+6U[1]−U[2]=0 and −U[N−2]+6U[N−1]+3U[N]=0. Substitution gives the displayed solution. Its initial-layer term is important near n=0; in particular U[0]=(−1)^N Q. The even/odd numerical tests through N=64 differ from the exact formulas by at most 6.67×10^−16. No analytic response is used to fill the solved-data tables.

At t=7/8 with Q=1 and dt=16h², the central response magnitude on the four meshes is 0.514719, 0.5000004, 0.5000000 and 0.5000000. With fixed terminal density one, Q=dt/2 and the response scales accordingly. Upwind gives 0.055728 and 0.0000096449 on the first two meshes, with the remaining two below the example reporting threshold. The one-space-node, fixed-Q interior tests and fixed-width bump tests in the CSV distinguish a concentration limit from a smooth distributed disturbance.
