# Reciprocal Fractal-Foam Geometry of Counterspace

**Research papers, numerical experiments, data, and claim-status records for the TCGS–SEQUENTION geometry programme.**

**[Main Python calculation](convex_hull_shadow_foam_v9.py)** · **[Companion paper](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf)** · **[Methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf)** · **[Arithmetic supplement](papers/reciprocal_fractal_foam_arithmetic_supplement.pdf)**

**Henry Arellano-Peña**  
NUEVO ESTANDAR BIOTROPICAL NEBIOT, Colombia  
[harellano@unal.edu.co](mailto:harellano@unal.edu.co)

**Version:** `9.0.2-predeposit` · **Manuscripts:** V9-B revised, 28 November 2026 · **License:** [CC BY 4.0](LICENSE.txt)

This repository accompanies two papers on reciprocal-foam geometry, conservative four-dimensional discretization, and conditional convex scalar readouts, together with a separate arithmetic supplement. It contains the compiled PDFs, Python programs, numerical records, figures, bibliographies, and the claim-status ledger. **LaTeX source documents are not included.**

## Papers

| Document | Title and scope |
|---|---|
| [Companion paper — PDF](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf) | **Reciprocal Fractal-Foam Geometry of Counterspace: Core Geometry, Conservative Discretization, Domain-Merger Benchmark, and Falsification Guide — Convex-Hull and Hopf–Cole Shadow Readouts.** Geometry, model interpretation, numerical examples, and explicit falsification conditions. |
| [Methods paper — PDF](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf) | **Conservative Discrete Source-to-Readout Maps in Four Dimensions: Accountability Conditions, Median-Dual Geometry, Convex-Hull Cellular Readouts, Singular-Orbit Topology, and Boundary Completion, with a TCGS–SEQUENTION Application.** Conservative geometry, source-to-readout registration, exact scalar comparisons, transport, and boundary obligations. |
| [Arithmetic supplement — PDF](papers/reciprocal_fractal_foam_arithmetic_supplement.pdf) | **Reciprocal Fractal-Foam Geometry of Counterspace: Supplementary Material: Primitive-Scale and Spectral Readouts.** Standalone context in Sections S1–S3 and arithmetic material in Appendix SA. Finite algebraic checks are distinguished from open source-selected continuum constructions. |

The current revision fixes the sign of the gravitational candidate to $s_U=-1$, gives its local sign checks, and makes the arithmetic supplement self-contained. The numerical programs, data, and figures retain the previously executed V9-B results. **No numerical program or physical experiment was rerun for version 9.0.2.**

## Scientific scope

The convex sector establishes a scalar readout **conditional on a prescribed smooth periodic input** $\Phi_0$. At positive selector and regularization parameters, its Hopf–Cole representation gives strict convexity, a degree-one torus gradient map, and exact continuum conservation of a declared reference measure. Finite weighted-site constructions give power cells dual to a regular subdivision. These are mathematical results, with their hypotheses stated in the [methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf).

The papers derive exact scalar comparison and composition laws, reference-mass transport, and examples of noncommuting sharp-first and large-selector limits. Within the framework, $\lambda$ is an ordering label for the readout, and $\nu$ is map regularization. Finite-regularization density transport includes a correction to the Burgers velocity. The derivations and their qualifications are developed in the papers; no additional numerical experiment accompanies these results.

### Source assignment and the fixed gravitational sign

Gate 0 requires a registered assignment $[\Phi_0]=\mathcal R_{\mathfrak m_0}[\Xi]$, with the scalar input considered modulo additive constants. The gravitational candidate has **required sign $s_U=-1$**, fixed by the convention $-\nabla\!\cdot(\mu\nabla U)=\text{positive source}$ and $\Phi_N=-U$. Its initial comparison velocity follows the attractive direction. The additional initial-density sign check requires the registered Euclidean, **constant-positive-$\mu$** contrast problem. See the source-assignment discussion in the [methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf).

The source assignment remains unexecuted, and the coupled $U\to\Phi_0\to\rho\to U$ problem remains unsolved; the coupled problem must satisfy periodic compatibility. Source equilibrium, reciprocal-field and boundary coupling, dimensional mechanical traction, viscosity removal, and physical transfer remain subject to the declared gates. The arithmetic supplement does not claim a proof of the Riemann hypothesis. These limits are recorded in the papers and claim ledgers.

## Reproduce the convex-readout calculation

Run from the repository root with a Python environment containing the pinned dependencies:

```sh
python -m pip install -r requirements.txt
python convex_hull_shadow_foam_v9.py
python code/verify_convex_hull_shadow_foam_v9.py
python code/refine_convex_hull_shadow_foam_v9.py
```

The recorded runtime is **CPython 3.12.14**, **NumPy 2.3.5**, **SciPy 1.17.0**, and **Matplotlib 3.10.8**; an environment specification is provided in [environment.yml](environment.yml). These commands were used for the retained V9-B numerical records. Floating-point tails may differ across platforms.

No external dataset is required for these three programs. The main program constructs a filtered Fourier scalar input using seed `20261128`, spectral exponent `2.1`, grid size $N=256$, and periodic side length $L=2\pi$. It evaluates the same input at $\lambda=0.045,\ 0.160,\ 0.450$, with fixed $\nu=0.095$.

| Program | Inputs and outputs |
|---|---|
| [convex_hull_shadow_foam_v9.py](convex_hull_shadow_foam_v9.py) | Generates the deterministic input internally. Writes [`convex_hull_shadow_foam_v9_results.json`](convex_hull_shadow_foam_v9_results.json), [`convex_hull_shadow_foam_v9_fields.npz`](convex_hull_shadow_foam_v9_fields.npz), the [PNG figure](convex_hull_shadow_foam_v9.png), and the [PDF figure](convex_hull_shadow_foam_v9_figure.pdf) to the current working directory. |
| [code/verify_convex_hull_shadow_foam_v9.py](code/verify_convex_hull_shadow_foam_v9.py) | Imports the root calculation and regenerates its source. Compares spectral evaluation with positive periodized Gaussian-kernel quadrature; records positivity, topology controls, discrete equivariance checks, and ancillary radial diagnostics in [`data/independent_verification.json`](data/independent_verification.json). |
| [code/refine_convex_hull_shadow_foam_v9.py](code/refine_convex_hull_shadow_foam_v9.py) | Samples one fixed Fourier source at $N=128,256,512$; records spectral/kernel comparisons and a Nyquist-line diagnostic in [`data/refinement_v9.json`](data/refinement_v9.json). The $N=512$ input uses Fourier interpolation without regenerating or renormalizing the source. |

Running these programs replaces their named output files. The NPZ archive contains the source, regularized potentials, heat fields, raw densities, Hessian components, and display blend. The result JSON records numerical conventions, complete diagnostic arrays, and runtime metadata.

### Recorded numerical results

For the retained $N=256$ calculation, all three sampled Hessian minima and raw-density minima are positive. No density renormalization is applied. The following values are drawn from the [main result record](convex_hull_shadow_foam_v9_results.json) and [independent verification](data/independent_verification.json):

| $\lambda$ | Minimum sampled Hessian eigenvalue | $\lvert\langle\rho\rangle-1\rvert$ | Euler count at the reported proxy peak |
|---:|---:|---:|---:|
| 0.045 | 0.037294 | $2.00\times10^{-7}$ | −156 |
| 0.160 | 0.016965 | $3.11\times10^{-11}$ | −47 |
| 0.450 | 0.011149 | 0 in the stored floating-point result | −12 |

The coarse $N=128$, $\lambda=0.045$ spectral calculation stops at a nonpositive sampled heat field; the refinement script records that failure and continues the comparisons. The results establish the reported finite-grid diagnostics. A mean-density residual alone cannot certify local geometry, as the null-Lagrangian argument and Nyquist diagnostic explain. Spatial refinement at fixed $\nu$ is not a numerical viscosity-removal study.

![Six-panel V9-B convex-readout figure](convex_hull_shadow_foam_v9.png)

**Figure interpretation.** The computation is two-dimensional. Its regime names are descriptive labels for the three selectors. The topology diagnostic is negative Euler-characteristic density of a declared periodic grid complex; the historical `genus` JSON key retains that specific meaning. The logarithmic mixture is a display blend. The radial panels use a two-dimensional enclosed-density sum in a three-dimensional inverse-square ansatz, followed by an imposed algebraic AQUAL response. They do not solve a gravitational boundary-value problem or establish a dimensional reduction; their sampled acceleration range does not probe the deep-acceleration regime. The figure supplies no asymptotic fractal-spectrum determination or empirical gravitational validation. Details are in the [companion paper](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf) and exported records.

## Additional programs and records

| Program or record | Purpose |
|---|---|
| [code/median_dual_gate_a_preflight.py](code/median_dual_gate_a_preflight.py) | Regular and affine-distorted four-ball numerical-geometry checks: hypervolumes, directed hyperareas, antisymmetry, and boundary-corrected nodal closure. |
| [code/manufactured_circle_curvature_test.py](code/manufactured_circle_curvature_test.py) | Manufactured-circle curvature calibration; outputs JSON, CSV, and a figure. The historical $R^2=0.0067$ inference is marked **REJ** in the ledger after the estimator correction. |
| [code/reciprocal_foam_2d_prototype.py](code/reciprocal_foam_2d_prototype.py) | Retained two-dimensional prototype and its exported fields, metrics, and diagnostic figures. Its proxy quantities do not establish total mechanical traction. |
| [code/run_resolution_probe.py](code/run_resolution_probe.py) | Fixed-interface-width grid probe for the prototype; the numerical relaxation index is not physical time. Its default output is `data/phase_field_resolution_probe_reproduced.csv`. |
| [code/primitive_spectral_audit.py](code/primitive_spectral_audit.py) | Finite algebra and source-mesh diagnostics, separating exact symbolic checks from finite-precision checks. |
| [code/consistency_recipe_audit.py](code/consistency_recipe_audit.py) | Manufactured normalization, boundary, coverage, and recipe-conformance checks. The fixture does not solve the physical source problem or select source data from primes or zeta zeros. |
| [GATE_M_LIQUID_LENS_PROTOCOL.md](GATE_M_LIQUID_LENS_PROTOCOL.md) | Domain-merger comparison protocol; no reciprocal-foam fit to the external experiment is reported. |
| [NUMERICAL_RESULTS_SUMMARY.json](NUMERICAL_RESULTS_SUMMARY.json) | Companion numerical summary with historical results and the explicitly scoped revision statements. |

The arithmetic programs require the additional pinned dependencies:

```sh
python -m pip install -r requirements-arithmetic.txt
python code/primitive_spectral_audit.py
python code/consistency_recipe_audit.py
```

These requirements specify NumPy 2.3.5, SymPy 1.14.0, and mpmath 1.3.0. The programs write `data/primitive_spectral_audit.json` and `data/consistency_recipe_audit.json`, respectively. Their retained reports predate the current sign revision.

The separate [code/verify_z1_report.py](code/verify_z1_report.py) checks reporting fidelity against a manuscript source, the manufactured Z1 data, and its CSV. It requires a separately supplied manuscript source through `--tex`; its default `main.tex` is intentionally absent from this repository. It is not required to run the numerical experiments above.

### Claim status and provenance

The root [claim ledger](CLAIM_STATUS_LEDGER.csv) and [numerical summary](NUMERICAL_RESULTS_SUMMARY.json) are the companion records. The distinct [methods claim ledger](metadata/methods/CLAIM_STATUS_LEDGER.csv) and [methods numerical summary](metadata/methods/NUMERICAL_RESULTS_SUMMARY.json) are under `metadata/methods/`. The shared [status vocabulary](CLAIM_STATUS_VOCABULARY.csv) distinguishes mathematical derivations, numerical reports, conditional proposals, open questions, and rejected inferences. Scientific records retain original provenance filenames and historical references, including manuscript-source and earlier-version paths not distributed in this repository.

## Geometrical-adhesion lineage

The Hopf–Cole, convex-conjugation, and power-diagram construction belongs to the established geometrical-adhesion lineage. The papers attribute that construction and specify its conditional placement within TCGS–SEQUENTION. Relevant sources include:

- Gurbatov, Saichev, and Shandarin (1989), *The large-scale structure of the Universe in the frame of the model equation of non-linear diffusion*, [doi:10.1093/mnras/236.2.385](https://doi.org/10.1093/mnras/236.2.385).
- Vergassola, Dubrulle, Frisch, and Noullez (1994), *Burgers’ equation, Devil’s staircases and the mass distribution for large-scale structures*, [Astronomy and Astrophysics 289, 325–356](https://adsabs.harvard.edu/pdf/1994A%26A...289..325V).
- Valageas and Bernardeau (2011), *Density Fields and Halo Mass Functions in the Geometrical Adhesion Toy Model*, [doi:10.1103/PhysRevD.83.043508](https://doi.org/10.1103/PhysRevD.83.043508).
- Hidding, van de Weygaert, Vegter, and Jones, *Adhesion and the Geometry of the Cosmic Web*: [2012 preprint, arXiv:1211.5385](https://arxiv.org/abs/1211.5385), published as a [2015 proceedings chapter](https://doi.org/10.1142/9789814623995_0380).

The manuscripts state the correspondence between the adhesion growth factor and $\lambda$, including the sign convention for power weights. Full reference lists are provided in the [companion bibliography](references/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B_references.bib) and [methods bibliography](references/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B_references.bib). The standalone supplement includes its numbered references. Third-party publication PDFs are not distributed here.

## Citation and license

Please cite the relevant manuscript, its **V9-B revised, 28 November 2026** version, and this repository when using its code or numerical records. The [CITATION.cff](CITATION.cff) file provides machine-readable citation metadata. **No DOI has been assigned to this revision.**

Copyright © 2026 Henry Arellano-Peña. The authored manuscript material and supporting material are distributed under the [Creative Commons Attribution 4.0 International License](LICENSE.txt). Cited third-party works retain their own authorship and rights.
