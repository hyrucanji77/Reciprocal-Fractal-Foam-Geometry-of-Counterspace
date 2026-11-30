# V10.10: algebra, cubical cochains and prescribed scalar controls

The amended program executes three distinct mathematical comparisons. It does not couple the electromagnetic cochain fixture to the scalar density, reconstruct a physical four-dimensional source, extract output topology, or close physical Gate 0. The canonical input is the normalized trigonometric interpolant of the submitted 33³ samples. The descriptive legacy JSON keys are retained for traceability; they are not verified topological or physical classifications.

## Reciprocal mass-scale identities

The stated reduced-Compton and Schwarzschild formulas give the exact algebraic involution `D(m)=hbar*c/(2*G*m)`, their constant product, and the unique coincidence point. The logarithmic epigraph `u >= |mu|` additionally assumes `r >= max(r_S,reduced_Compton)`. Its convex indicator conjugate is an analytic calculation, not a numerical discovery or a common-action symmetry. The floating checks range over six entered masses through 1e41 kg; the largest fresh relative arithmetic error is 3.3306690738754696e-16. Separate exact rational calculations verify the product and exchange identities for five rational masses and the entered decimal constants. No physical-constant uncertainty assessment is implied.

## Prescribed scalar readouts

The operator parameters remain `lambda=0.12`, `nu=0.25`, `L=2*pi`; each source is normalized once to oscillation two on the 33³ input grid. No output mass renormalization is used. The original five numerical controls reproduce to floating roundoff; the table reports full-precision-derived values rather than treating rounded lower bounds as rigorous bounds.

| Prescribed input | Minimum heat value | Minimum sampled Hessian eigenvalue | Raw mean-mass error | Minimum density | Maximum density |
|---|---:|---:|---:|---:|---:|
| Localized Gaussian input | 0.018315639 | 0.624107175 | 3.1213e-12 | 0.24670114 | 1.1154551 |
| Ring-shaped input | 0.018315604 | 0.467233437 | 4.0735e-09 | 0.21802448 | 2.1683287 |
| Transverse Gaussian input (z-invariant) | 0.0183156 | 0.455771515 | 0 | 0.21180191 | 1.3504742 |
| Band-limited multiscale input | 0.044127135 | 0.543816854 | 1.1881e-07 | 0.31601395 | 2.4125294 |
| Mixed prescribed input | 0.03795873 | 0.534900589 | 7.1218e-08 | 0.31641635 | 2.2926218 |

The positive localized, ring and transverse Gaussian profiles describe the input geometry; their positive potential maxima produce depleted density cores in this sign convention. They do not identify a halo, a material container, or a singular stratum. The Fourier fixture and mixed input are signed after the common zero-mean normalization. The periodic representatives are defined by the frozen finite trigonometric interpolants, not by an assertion that minimum-image Gaussian formulas are smooth across every box seam.

### Same-source refinement

The N=65 and N=97 calculations interpolate the same normalized N=33 Fourier coefficients. They do not regenerate the random source or rescale its amplitude. Across all fixtures, the largest raw mass error is 1.1880776251693703e-7 at N=33 and 8.104628079763643e-13 at N=65; the N=97 errors round to zero in this execution. Those zeros are floating arithmetic, not exact continuum certificates.

The largest relative discrepancy between a spectral Hessian of `2*nu*log(psi)` and its separately evaluated chain-rule expression decreases from 5.245172476237139e-4 through 9.058943848231715e-7 to 2.347416044067571e-9. Successive maximum relative L2 differences of the density, evaluated at the original grid points, are 2.7976074892975224e-4 and 7.41272186223097e-6. The minimum sampled Hessian eigenvalue across the five fixtures is 0.45159669511146194 at N=97. Finite-grid consistency and sampled positivity do not replace a continuum error bound, output topology rule, or the hypotheses of the analytic convexity theorem.

The regenerated six-panel figure shows the conditional algebraic wedge and all five density fixtures. It uses the actual odd-grid slice `z=pi-pi/33=3.0463928762`, includes the previously unplotted transverse fixture, and omits the unsupported electromagnetic overlay. A vector PDF and a PNG are supplied under the original basename.

## Cubical cochain comparison

The original potential defines an exact 2-cochain `F=d1 A` on the full periodic cubical T³. The amended execution records `max|d2 F|=1.1102230246251565e-16`, gauge error 1.8388068845354155e-15, and maximum coordinate-two-torus period 4.007085868630231e-15. The core-circle line integral is 7.5398223686092205, with 8.333053265434414e-13 relative discrepancy from `2*pi*R0`. This circle is contractible in the unexcised T³; the integral is not a linking-meridian test, flux quantization, or a nonzero H² class.

The independent matrix construction on the 3×3×3 periodic cubical complex gives exact integer nilpotence, ranks `(26,52,26)` and Betti numbers `(1,3,3,1)`. It confirms the incidence and adjoint indexing. A separate constant 2-cochain, `F_xy=1/N²`, has unit xy period and zero discrete closure and codifferential. That is an explicitly labelled harmonic T³ comparison; it does not construct a field on `S⁴ \ S¹` or couple the field to the scalar input.

For the exact nonconstant fixture, `max|d1^T F|=0.10259736237814528`; with the declared uniform Euclidean cubical Hodge, `max|delta F|=2.8301166665167496`. This is the 2-form codifferential, not the codifferential of `b=star F` and not an interface residual. The compatible dual coclosure associated with `d2 F=0` is algebraic. No separately registered interface restriction, junction matching, source-free constitutive problem, or reciprocal-source field solve is performed.

## Provenance and reproduction

The original seven submitted files are preserved separately by the integration workflow. Their JSON lacks the electromagnetic block and Planck-length key written by their driver; the unmodified-driver reproduction and comparison record preserve this distinction. Roundoff changes in the algebra diagnostics do not alter the exact analytic identities.

Run `python tcgs_v10_10_duality_morphology_and_torus_em.py --output-dir .` for the amended suite. The protocol is written before its amended run, after the supplied evidence was inspected. No independent or pre-observation preregistration is asserted. All 47 declared finite numerical controls pass. The protocol and results record source-driver, input-array, runtime and protocol hashes. The compact independent matrix/rational/Fourier check is in `v10_10_independent_verification.py` and its JSON; it additionally requires SymPy. Both Python drivers should be placed alongside one another for that independent command.
