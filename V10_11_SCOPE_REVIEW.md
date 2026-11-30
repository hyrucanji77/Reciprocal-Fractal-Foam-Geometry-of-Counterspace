# V10.11: literature attribution, dimensional scope and appendix placement

**Mode:** Surgical update of existing manuscripts. **Date:** 30 November 2026. **Governing framework:** TCGS–SEQUENTION Core19. **License:** CC BY 4.0.

## Purpose and changes

This revision addresses attribution and scope in the V10.10 reciprocal-scale and prescribed-morphology material. It adds the relevant Compton–Schwarzschild literature, identifies the dimensional assumptions of the exact exchange, corrects an interpretation of the sampled heat minima, and moves the detailed comparison into appendices. The established numerical outputs and the open Gate-0 requirements retain their previous status.

The companion's former Sections 12.7–12.8 now form Appendix A. The methods paper retains a concise Section 14.10 statement of registration consequences and places its detailed comparison in Appendix F. The original included-file names and scientific labels are retained; exact V10.10 sources remain archived. The relocation changes the following displayed section and proposition numbers:

| Existing label | V10.10 location | V10.11 location |
|---|---|---|
| `sec:cs-duality` | Companion §12.7 | Companion §A.1 |
| `sec:stratified-morphology` | Companion §12.8 | Companion §A.2 |
| `prop:cs-involution` | Proposition 12.2 | Proposition A.1 |
| `prop:morphology-taxonomy` | Proposition 12.3 | Proposition A.2 |
| `sec:methods-duality-morphology` | Methods §14.10, detailed comparison | Methods §14.10, concise summary |
| `app:methods-duality-morphology` | Not previously used | Methods Appendix F, detailed comparison |

The proof and control material is retained. The new appendix placement makes its supporting role explicit without changing the frozen numerical inputs, numbered equations or recorded control results.

## Established correspondence and coefficient conventions

The reciprocal comparison is now attributed to the established Compton–Schwarzschild or Black Hole Uncertainty Principle correspondence. Carr's 2014 preprint and its published chapter discuss the correspondence and its coefficient conventions. The Frontiers review published in 2022 and the arXiv posting numbered 2302.12609 are the same work, so they are represented by one bibliography entry. [1,2]

For the conventions used in these papers, $M_P^2=\hbar c/G$, $r_S=2Gm/c^2$ and $\bar\lambda_C=\hbar/(mc)$. The schematic inversion $m\mapsto M_P^2/m$ sends $r_S$ to $2\bar\lambda_C$ and $\bar\lambda_C$ to $r_S/2$. The exact exchange therefore uses $m\mapsto M_P^2/(2m)$, with $m_*=M_P/\sqrt2$. The revised wording presents this as an explicit normalization of a known correspondence. It does not claim a new duality, a new localization law or invariance of the complete source action. [1,2; the manuscript's algebraic proposition]

## Dimensional qualification

The proposition combines the $3+1$ Schwarzschild radius with the standard inverse-mass Compton length. For the separately specified Lorentzian Einstein-gravity comparison considered by Tangherlini, a horizon radius in $d>2$ spatial dimensions scales as $m^{1/(d-2)}$. The inverse-mass exchange matches the standard Compton exponent only at $d=3$; at $d=4$, the gravitational-radius relation is quadratic in radius. [3,4]

This is a statement about the declared pair of radius formulas. It is not a universal prohibition of higher-dimensional correspondence: Lake and Carr also investigate effective localization laws associated with anisotropic wavefunctions that restore reciprocal exponents. Those modified laws are not assumed in the present proposition. [2,3]

The paper also states that four source coordinates do not by themselves impose a $4+1$ Lorentzian black-hole model. A source gravitational radius would require its own constitutive, metric and boundary specification. Thus the radius comparison remains on the carrier side of the existing Core19 source–readout distinction.

## Heat-minimum clarification

The rounded values near $e^{-4}$ in the retained numerical table do not establish exact attainment of a continuum lower bound. On the connected torus, the positive heat kernel gives

\[
 H_tg(x)-\min g
 =\int K_t(x,y)\,[g(y)-\min g]\,dy>0
\]

for nonconstant continuous $g$ and positive time. This concerns the true global initial minimum. The control suite normalizes the original **sampled** oscillation to two, and its spectral collocation heat step need not preserve every sampled lower bound.

The original result record already contains the ring and tube undershoots relative to the original sampled exponential minimum: approximately $3.44\times10^{-8}$ and $3.91\times10^{-8}$. The values, driver, protocol, frozen inputs and figures remain unchanged. The new text clarifies their interpretation; it does not replace the finite diagnostics with a continuum equality claim. The mathematical review of both new heat paragraphs found no correction necessary.

## Preserved record and critical path

The V10.10 scientific outputs and original submitted files remain historical evidence. This revision adds no new control-suite result, periodic continuation, physical calibration or coupled-existence theorem. Supplement II's mass/metric compatibility, prescribed-source admissibility, continuous-spectrum obstruction and nonlinear heat–log sharp-limit qualifications retain their established assumptions.

Gate 0 still requires an independent channel for $\xi$, the complete source reduction $R_{\mathfrak m_0}[\Xi]$, the reference measure with its background/excess formulation, physical scale registration, and the external-field background that fixes $A_e$ and the matched readout metric. The isolated nonlinear self-source existence question remains open. The appendix relocation and literature correction do not assign those inputs or advance an empirical gate.

## Added references

1. B. J. Carr, “The Black Hole Uncertainty Principle Correspondence,” in *1st Karl Schwarzschild Meeting on Gravitational Physics*, Springer Proceedings in Physics 170, 159–167 (2016). [Published chapter](https://doi.org/10.1007/978-3-319-20046-0_19); [2014 preprint](https://arxiv.org/abs/1402.1427).
2. B. J. Carr, “The Generalized Uncertainty Principle and Higher Dimensions: Linking Black Holes and Elementary Particles,” *Frontiers in Astronomy and Space Sciences* 9, 1008221 (2022). [Published article](https://doi.org/10.3389/fspas.2022.1008221); [arXiv posting](https://arxiv.org/abs/2302.12609).
3. M. J. Lake and B. Carr, “Does Compton–Schwarzschild Duality in Higher Dimensions Exclude TeV Quantum Gravity?”, *International Journal of Modern Physics D* 27(16), 1930001 (2018). [Published article](https://doi.org/10.1142/S0218271819300015); [version 2 preprint](https://arxiv.org/abs/1808.08386v2). The 2018 volume designation is retained; the online publication date is January 2019.
4. F. R. Tangherlini, “Schwarzschild Field in n Dimensions and the Dimensionality of Space Problem,” *Il Nuovo Cimento* 27, 636–651 (1963). [Published article](https://doi.org/10.1007/BF02784569).

The registration file `appendix_scope_registration_v10_11.json` records this revision's scope and unchanged scientific artifact hashes. Final compilation and preservation results are supplied separately by the package verification records.
