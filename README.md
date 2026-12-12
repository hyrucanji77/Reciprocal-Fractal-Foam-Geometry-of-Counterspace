# Reciprocal Fractal-Foam Geometry of Counterspace

**Research papers, numerical experiments, data, and claim-status records for the TCGS–SEQUENTION geometry programme.**

**Henry Arellano-Peña**  
NUEVO ESTANDAR BIOTROPICAL NEBIOT, Colombia  
[harellano@unal.edu.co](mailto:harellano@unal.edu.co)

**Code V10.16 · 11 December 2026** · Repository version `10.0.16-predeposit` · [CC BY 4.0](LICENSE.txt)

The [V10.16 control](Numerical_controls/tcgs_slope_anisotropy.py) checks the relation between spherical acceleration slopes and the angular response to an external field. It compares AQUAL and QUMOND for each of three matched spherical laws. The calculation uses 80 decimal digits and prescribed inputs. It fits no galaxy or binary data.

[Reproduce the calculation](Numerical_controls/README.md#matched-acceleration-responses-in-v1016) · [Recorded output](Numerical_controls/tcgs_slope_anisotropy.txt) · [Optional volume assembly utilities](Rebuild_complete/README.md)

[**Read the V10.15 six-paper collection (245-page PDF)**](papers/TCGS_Geometry_and_Vortex_V10_15.pdf)

The companion and methods papers develop reciprocal-foam geometry, conservative four-dimensional discretization, and conditional convex scalar readouts. Two supplements give the arithmetic and scalar-feedback results. The vortex paper studies when a filament section admits a global superfluid phase. The finite-slab note computes how later forcing affects an earlier observable in a coupled scalar discretization.

## Papers in the V10.15 collection

| Document | Title and scope | Pages in collection |
|---|---|---:|
| [Companion paper — PDF](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf) | **Reciprocal Fractal-Foam Geometry of Counterspace: Core Geometry, Conservative Discretization, Domain-Merger Benchmark, and Falsification Guide — Convex-Hull and Hopf–Cole Shadow Readouts.** Geometry, model interpretation, numerical examples, and explicit falsification conditions. | 1–60 |
| [Methods paper — PDF](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf) | **Conservative Discrete Source-to-Readout Maps in Four Dimensions: Accountability Conditions, Median-Dual Geometry, Convex-Hull Cellular Readouts, Singular-Orbit Topology, and Boundary Completion, with a TCGS–SEQUENTION Application.** Conservative geometry, source-to-readout registration, exact scalar comparisons, transport, and boundary obligations. | 61–185 |
| [Arithmetic supplement — PDF](papers/reciprocal_fractal_foam_arithmetic_supplement.pdf) | **Reciprocal Fractal-Foam Geometry of Counterspace: Supplementary Material: Primitive-Scale and Spectral Readouts.** Standalone context in Sections S1–S3 and arithmetic material in Appendix SA. Finite algebraic checks are distinguished from open source-selected continuum constructions. | 186–194 |
| [Supplement II — PDF](papers/TCGS_periodic_feedback_bifurcation_supplement.pdf) | **Periodic Scalar Feedback, Local Bifurcations, and Lattice-Conditioned Patterns.** Periodic branch proofs and controls, the whole-space linear scale limit, isolated finite-excess compatibility, and the separately registered constant-metric readout candidate. | 195–228 |
| [Vortex paper, version 2](papers/Quantized_Vortex_Filaments.pdf) | **Quantized Vortex Filaments as Sections of a Reciprocal Two-Current.** Integral phase criteria, sectional transport and the helium-4 interscale transfer test. | 229–238 |
| [Finite-slab note, version 1](papers/Finite_Slab_Response.pdf) | **Finite-Slab Response of a Coupled Space–Time Finite-Volume Scheme.** Exact spatially uniform response for upwind and central temporal fluxes. | 239–245 |

The [filament controls](Numerical_controls/README.md) reproduce the geometric, phase and shell-transfer examples. The [finite-volume benchmark](Causal_readout_benchmark/README.md) gives the reference scheme and experiments. The [uniform-mode verification](Causal_readout_benchmark/uniform_mode/README.md) reproduces the two theorems’ numerical tables and gives finite-grid comparisons over the spatial modes. A uniform upper bound over nonzero spatial frequencies remains open.

The [V10.15 changelog](CHANGELOG_V10_15.md) locates the additions in the manuscripts. The [V10 geometry program](tcgs_v10_complete_geometry_verification.py) and [V9-B convex-hull program](convex_hull_shadow_foam_v9.py) retain their original numerical records.

## Historical V10.12 update

The methods and companion papers adopt the foundational logical derivation and A1–A4 source–Shadow architecture of TCGS–SEQUENTION as their starting point. They develop conservative source-to-readout constructions and state the mathematical and physical registration requirements specific to those constructions. The papers retain their established filenames.

| Document | Extent at V10.12 |
|---|---|
| [Methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf) | **116 pages; 53 numbered references** |
| [Companion paper](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf) | **53 pages; 62 numbered references** |
| [Supplement II](papers/TCGS_periodic_feedback_bifurcation_supplement.pdf) | **34 pages; 12 numbered references; unchanged** |
| [Arithmetic supplement](papers/reciprocal_fractal_foam_arithmetic_supplement.pdf) | **9 pages; unchanged** |

**V10.10 controls are included with their original execution records.** The [Python driver](tcgs_v10_10_duality_morphology_and_torus_em.py) evaluates five prescribed scalar inputs, refines the same [frozen Fourier inputs](tcgs_v10_10_duality_morphology_frozen_inputs.npz), and separates exact-sector cochain checks from a nonzero-period control on the full three-torus. The [recorded results](tcgs_v10_10_duality_morphology_results.json), [protocol](tcgs_v10_10_duality_morphology_protocol.json), [independent checker](v10_10_independent_verification.py), and [reproduction guide](README_V10_10_CLOSURE.md) retain their finite-grid and prescribed-source scope. These examples do not establish an exhaustive morphology classification or a coupled electromagnetic solution.

**V10.11 corrects attribution and contains the auxiliary discussion.** The mass involution is identified as an exact normalization of the established Compton–Schwarzschild/BHUP correspondence. Its dimensional scope concerns the stipulated ordinary Compton law and the three-dimensional carrier radius; it does not assign a Lorentzian black-hole model from four source coordinates. Rounded heat minima near $e^{-4}$ are reported as sampled diagnostics, without a continuum equality claim. The detailed comparison and morphology discussion are in **companion Appendix A and methods Appendix F**, with a concise registration summary in methods §14.10. Previous reference numbers and recorded numerical outputs are preserved. See the [V10.11 review](V10_11_SCOPE_REVIEW.md), [scope registration](appendix_scope_registration_v10_11.json), and [changelog](CHANGELOG_V10_11.md).

**V10.12 involved no numerical or physical rerun.** Physical Gate 0 still requires an independent channel for $\xi$, the complete registered source reduction, the reference measure and background/excess formulation, physical scales, and the external-field background fixing the matched readout metric. Isolated nonlinear self-source existence remains open; the [Gate-0 handoff](GATE0_HANDOFF_V10_9.md) and Supplement II retain these qualifications.

The [manifest](manifest.json), [SHA-256 list](SHA256SUMS) and [bibliographies](references/README.md) identify the current files. LaTeX documents, Overleaf/source archives, build logs and third-party publication PDFs are excluded. Earlier revision descriptions below are retained as history; their page counts and statements about new computations refer to those named revisions.

The preceding **V9-B revised / 9.0.2-predeposit** release fixed the sign of the gravitational candidate to $s_U=-1$, supplied its local sign checks, and made the arithmetic supplement self-contained. No numerical program or physical experiment was rerun for that release. **V10 adds separately executed cochain and three-dimensional scalar calculations**, while preserving the V9-B numerical files and the arithmetic mathematics. The established paper filenames are retained for compatibility; the PDFs and citation metadata identify their respective revisions.

## Historical V10.9 stable mathematical record and Gate-0 handoff

This update brings the repository from V10.4 to the **frozen V10.9 mathematical record**. The compiled methods paper has **114 pages and 49 numbered references**, the companion **48 pages and 58 references**, and Supplement II **34 pages and 12 references**. The **9-page arithmetic supplement is unchanged**. Canonical PDF filenames are retained. Supplement II is placed beside the methods PDF so its existing cross-document links can resolve; shared Equations (180) and (181), Figure 8, and supplementary Equations (S2.1)–(S2.22) retain their established meanings.

The repository now includes the V10.5 triangular-lattice continuation and the V10.7–V10.8 isolated-source controls. **V10.9 itself adds no numerical execution or physical calibration.** It qualifies the remaining existence problem, preserves the earlier programs and recorded outputs, and identifies the physical registration work that remains. See the [stable mathematical record](stable_mathematical_record_v10_9.json), [Gate-0 handoff](GATE0_HANDOFF_V10_9.md), and repository [manifest](manifest.json). Source filenames and archived-package paths mentioned in the retained provenance records identify the separately maintained manuscript stack; those sources and archives are not distributed in this repository.

| Result carried into the freeze | Scope and supporting records |
|---|---|
| Lattice-conditioned periodic branches | The cubic-torus stripe/square result and the primitive triangular-torus hexagonal result concern their respective admitted wavevectors and the stated Picard iteration. Both sufficiently small signed hexagonal branches are saddles. The triangular suite records 18 passing checks; this does not establish a stable physical hexagonal morphology. [Summary](HEXAGONAL_FEEDBACK_BIFURCATION_SUMMARY.md), [Python control](tcgs_hexagonal_feedback_bifurcation.py), [results](tcgs_hexagonal_feedback_bifurcation_results.json), [protocol](tcgs_hexagonal_feedback_bifurcation_protocol.json), [figure](tcgs_hexagonal_feedback_bifurcation.pdf), and [lattice policy](LATTICE_PATTERN_POLICY_V10_5.md). |
| Whole-space scale and source specification | The separately normalized uniform whole-space linear comparison has a long-wave first threshold and no positive finite onset wavenumber. Nonlinear processing can contribute scale, and Fourier power alone does not specify source phases or a complete realization. [Source and scale registration](gate0_source_scale_registration_v10_6.json) and Supplement II, Section 6. |
| Euclidean finite-excess obstruction | Under the stated uniform-background/excess and integrable-remainder hypotheses, a nonscalar external-field tangent excludes nonzero total integrable self-source excess for the original Euclidean readout. A finite spherical monopole flux is insufficient: the anisotropic angular tail is not absolutely integrable. [Summary](ISOLATED_MASS_COMPATIBILITY_SUMMARY.md), [Python control](tcgs_isolated_mass_compatibility.py), [results](tcgs_isolated_mass_compatibility_results.json), and [registration](isolated_mass_compatibility_registration_v10_7.json). |
| Separate constant-metric candidate | Matching the constant readout and constitutive tensors removes the directional mismatch. The exact matrix condition is necessary; the sufficient-decay lemma proves admissibility for its prescribed-source class, without establishing a coupled isolated fixed point. Physical mass remains measured per $dX$, with the required density factor under coordinate conjugacy. [Summary](CONSTITUTIVE_METRIC_READOUT_SUMMARY.md), [Python control](tcgs_constitutive_metric_readout.py), [results](tcgs_constitutive_metric_readout_results.json), and [registration](constitutive_metric_readout_registration_v10_8.json). |

The necessary compatibility identity for the constant-metric candidate is

$$
(M-M_0)A_e=\frac{4\pi G\bar\rho\Lambda}{U_*}\,M B.
$$

For zero reference excess and nonzero integrable mass, it requires $\Lambda B=[U_*/(4\pi G\bar\rho)]A_e$. With the declared choice $B=A_e$, the scalar label $\Lambda_0=U_*/(4\pi G\bar\rho)$ is necessary only: the admissible set may still be empty. The candidate was motivated retrospectively by the Euclidean obstruction and requires prospective physical registration before target use. None of the previous Euclidean or periodic results is transferred to it without a new argument.

**Remark 7.8 states the remaining mathematical limitation.** For a uniform reference, at the necessary matched selector and fixed positive $\nu$, the linear density multiplier is $e^{-\nu\Lambda_0|k_Y|^2}$. Its unit gain occurs at the edge of the continuous spectrum; the fixed-point residual derivative $I-H_t$ is injective with nonclosed range and has no bounded inverse in the stated density space. The usual finite-mode Crandall–Rabinowitz and bounded-inverse implicit-function arguments therefore do not apply there. Diffuse nonlinear small-amplitude structures are not excluded. The sharp linear limit is strong but not operator-norm convergence, and the nonlinear heat–log remainder must remain in the pointwise balance; the full sharp readout has the stated Hopf–Lax form. Cancellation from a scalar selector label does not prove that the complete map is independent of the constitutive floor or heat regularization.

**Physical Gate 0 remains incomplete.** The next inputs are an independent channel for $\xi$, the registered source reduction with its amplitudes and phases or complete statistical specification, the reference measure and background/excess formulation, the physical scales and normalization, and the external-field background fixing $A_e$. The [Gate-0 handoff](GATE0_HANDOFF_V10_9.md) records these dependencies. No isolated coupled existence theorem, physical-time stability, observational likelihood, physical parameter assignment, or empirical validation is claimed by this release.

The historical release descriptions below are retained. Their page counts, statements of “new” work, and numerical execution claims refer to their named revisions. The present freeze and manifest determine the current repository status.

## Historical V10.4 local nonlinear branches and joint source registration

The methods paper is now **120 pages with 47 numbered references** and the companion **44 pages with 54 numbered references**. This revision establishes analytic local stripe and square branches of the registered positive-floor, external-field periodic feedback equation and independently continues their nonlinear solutions. The proof restricts the critical eigenspace to the relevant symmetry spaces, verifies the simple-eigenvalue and transversality conditions, and includes quadratic complement slaving in the cubic reduction. Prior manuscript lines, numbered equations, labels, external links, and reference order are preserved; three supporting references are appended. The arithmetic material, earlier numerical engines, and earlier numerical results remain unchanged.

Run the new numerical control suite from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_nonlinear_feedback_bifurcation.py --engine tcgs_v10_complete_geometry_verification.py --output-dir .
```

All **12 verification checks pass**. The new program solves amplitude-constrained stripe and square branches, including the complementary harmonics and selector, and checks independent grids, truncations, derivative differences, and the unchanged three-dimensional engine. Its `complete=true` flag means completion of this numerical control suite only. **Physical Gate-0 registration remains incomplete.**

| Registered calculation | Result and scope |
|---|---|
| Frozen parameters | $\nu=0.05$, $\beta=0.45$, $\delta=10^{-4}$, $p_e=-1.8a_*e_z$; the field value is a code-unit convention. |
| Lower transverse crossing | $\lambda_c=4.0808719404423455$. |
| Normalized amplitudes $h=u/U_*$ | $C_s=18.59464807269032$, $C_x=9.608829135591634$. |
| Literal potential amplitudes | $g_s=15.09109142857138$, $g_c=7.79835780918621$ for the source-density residual in registered code units; no physical calibration is implied. |
| Actual stripe at $A_u=0.006$ | $\lambda=4.11643924214218$. |
| Actual square at $A_u=0.006$ | $\lambda=4.138892765537059$. |
| Refined full nonlinear residual | At most $2.33\times10^{-11}$ relative on the evaluated branch points. |
| Independent nonlinear Picard return | Relative error at most $1.45\times10^{-11}$. |
| Readout screens | Minimum Hessian eigenvalue $0.88536$ and heat-to-peak ratio $0.31737$; raw mass is conserved without renormalization. |
| Actual Picard-map transverse spectrum | At $A_u=0.006$, stripes have two growing multipliers $1.0032245365$; the square's largest nonphase modulus is $0.9938794118$. Translation phases are neutral. |

Both branches are supercritical. The local stability statement concerns the explicitly defined nonlinear field-inverse Picard iteration: stripes are transversely unstable and squares are linearly orbitally stable modulo translations in the local theorem's scope. The finite numerical stability checks restore both transverse phases and evaluate longitudinal sectors $k_z=0,1,2$; they do not independently certify every continuum perturbation at the largest computed amplitude. A rejected coarse translation-vector test remains recorded separately, and accepted refinements retain the original threshold. The viscosity and model constants were not tuned to the resulting cubic signs.

The precise status is **local periodic feedback branches proved and solved**. The periodic wavelength remains a box scale, and no physical time is assigned to the iteration. **Physical isolated feedback, the source-derived physical acceleration calibration, the global Solar-System quadrupole, and the observational joint test remain open.** Historical statements below retain the scope of their respective releases.

The new joint Gate-0 record connects source geometry, curvature conventions and averaging, the reference measure and physical mass, $a_*$ and $U_*$, the external field, boundaries, units, and shared-input dependencies. The required order is to freeze the complete rule and inputs, resolve coefficients independently, evaluate target curvature and output, assess compatibility, solve the physical model, and then compare with target data. Encoding a target acceleration-to-curvature ratio in advance does not establish an independent coefficient. A uniform probability reference, a finite physical mass, and an infinite cosmic mass-density background require distinct registrations. Shared cosmological inputs may enter multiple outputs with their correlations propagated and their likelihood used once; they do not by themselves derive the source rule.

The source-geometry acceleration route, fixed primary $\beta=0.45$, and independence of $U_*$ from the selector and feedback iterates remain in force. No free acceleration fit or invented prior is added. The physical values and provenance needed to execute the isolated model remain incomplete. The 126 earlier ledger rows are retained as a byte prefix, with 20 new scoped rows.

Read the [nonlinear numerical summary](NONLINEAR_FEEDBACK_BIFURCATION_SUMMARY.md), [results](tcgs_nonlinear_feedback_bifurcation_results.json), [numerical protocol](tcgs_nonlinear_feedback_bifurcation_protocol.json), [standalone figure](tcgs_nonlinear_feedback_bifurcation.pdf), [joint registration policy](JOINT_GATE0_PROVENANCE_POLICY_V10_4.md), [machine-readable joint record](joint_gate0_provenance_registration_v10_4.json), and [revision review](GEOMETRY_NONLINEAR_BRANCH_REVIEW_V10_4.md). The [source inventory](reference_papers/reference_inventory.json) includes the three added scholarly sources. Final build and preservation records are embedded in [manifest.json](manifest.json); manuscript source documents, diffs, archives, and third-party publication PDFs remain excluded.

## Historical V10.3 spectral thresholds and external-field registration

The methods paper is now **113 pages with 44 numbered references** and the companion **41 pages with 51 numbered references**. The revision adds both Lambert-W unit-gain selectors, the tangency and mode-degeneracy qualifications, the anisotropic external-field tangent, and an exact affine Hopf–Cole translation identity. All prior manuscript lines, equation numbers, labels, section order, external links and reference order are preserved. The arithmetic material and established numerical engines remain unchanged.

Run the additional deterministic controls from the repository root:

```sh
python tcgs_feedback_spectrum_external_field.py --output-dir .
```

All **27 verification checks pass**. The program imports the unchanged V10 engine and writes separately named results, protocol and figures. Centered amplitude differences test the directional flux and readout derivatives. Independent Gaussian heat-kernel quadrature tests the affine identity, including its Hessian and density consequences. These manufactured controls do not solve a nonuniform nonlinear feedback branch or a physical external-field boundary problem.

| Control or derivation | Result and scope |
|---|---|
| Spectral unit gain, $z=\nu |k|^2\lambda_*$ | Two positive selectors for $0<z<1/e$, one double tangency at $z=1/e$, none above; neutrality is not a nonlinear-branch proof. |
| Newtonian fundamental threshold | $\nu_{\mathrm{crit}}=0.1092278054$ for the retained unit-mass periodic normalization. |
| Heuristic source bandwidth $|k|\sim2.5$ | $\nu\lesssim0.01747644886$ is a modal condition, not a grid-size rule or a threshold for the degenerate unregularized zero-field law. |
| Manufactured external field | $p_e=-1.8a_*e_3$; $1.8$ means $|p_e|/a_*$, not the earlier Newtonian-reference convention. |
| Tangent eigenvalues | $A_\perp=0.9880198002$, $A_\parallel=1.1039066693$ at $\beta=0.45$, $\delta=10^{-4}$. |
| Unit-wave-number gains | Transverse $0.1109631$ and parallel $0.0993143$ at $\lambda=0.4$, $\nu=0.2$. |
| Total-affine comparison | Parallel phase $0.5599862$ radians. The determinant is translated, not invariant at the same coordinate. |
| Independent density-translation identity | Maximum absolute discrepancy $1.4544\times10^{-14}$; untranslated densities differ by up to $0.0066710$. |

The **prospective physical boundary is an isolated localized perturbation in an independently declared nonzero external field**. Periodic boxes are auxiliary verification domains; their fundamental wavelengths are not identified with source structure. The new periodic control maps the background-subtracted perturbation while retaining the total field in the constitutive flux. The total-affine map is a distinct assignment whose fixed-coordinate feedback includes a phase condition.

The **primary physical acceleration-scale route is source geometry only**: $a_*=\xi c^2\langle|H|\rangle_\Sigma=\kappa c^2/L_{\rm src}$. There is no free $a_*$ fit or invented prior. The actual geometry, curvature convention, averaging measure, coefficient, source length, physical value and provenance remain open and must be registered independently of target kinematics. The isolated reference measure, physical mass normalization and stationary background are also unresolved. The torus uniform reference $1/V$ has no normalized uniform continuation to all of $\mathbb R^3$.

Primary $\beta=0.45$ and independence of $U_*$ from $\lambda$, $\nu$ and feedback iterates remain in force. Physical execution and complete preregistration are explicitly incomplete; no physical quadrupole or joint observational fit is claimed. The 108 historical ledger rows are retained with 18 new scoped rows.

Read the [numerical summary](SPECTRAL_EXTERNAL_FIELD_CONTROL_SUMMARY.md), [results JSON](tcgs_feedback_spectrum_external_field_results.json), [numerical protocol](tcgs_feedback_spectrum_external_field_protocol.json), [boundary/background policy](FEEDBACK_BOUNDARY_BACKGROUND_POLICY_V10_3.md), [machine-readable registration](feedback_boundary_background_registration_v10_3.json), and [revision review](GEOMETRY_SPECTRAL_EXTERNAL_FIELD_REVIEW_V10_3.md). The [new figure](tcgs_feedback_spectrum_external_field.pdf) compares the two selector roots, regularized anisotropy and translated density.

## Historical V10.2 constitutive controls and feedback registration

The full methods and companion papers now include matched Newtonian controls, exterior-sensitive field/readout diagnostics, amplitude and profile decomposition, a finite-selector feedback linearization, and a proof of the exponential family's fixed-scale template ordering. The methods paper is 108 pages with 44 references; the companion is 39 pages with 51 references. All pre-existing manuscript lines, equation numbers, labels, section order, external links and reference order are preserved. The arithmetic supplement is unchanged.

The established V10 engine and its outputs remain byte-identical. Run the added supplement from the repository root:

```sh
python tcgs_constitutive_control_comparison.py --output-dir .
```

It imports the unchanged engine, freezes both original scales, and writes separately named supplemental outputs. Its 15 verification checks pass. The protocol openly describes the numerical screening conventions and does not claim independent preregistration or continuum convergence.

| Control at fixed source and normalization | Result and scope |
|---|---|
| Matched $33^3$ AQUAL / Newtonian feedback discrepancy | 0.9774666393 / 0.9774663587; nearly equal and core-dominated. |
| Matched $65^3$ minimum readout density | 0.9085565369 / 0.9766185867; detects the constitutive response. |
| Exterior relative gradient difference, $65^3$ | 0.16620211 for minimum-image radius $r\ge0.8$. |
| Outer-shell periodic speed-like ratio, $65^3$ | 1.24550692 for $2.8\le r<\pi$; not an isolated-orbit prediction. |
| Actual nonlinear / Newtonian low-field volume, $65^3$ | 68.4457% / 76.3954%; the definitions are recorded separately. |
| Small-selector Newtonian amplitude scale | $\lambda_*=3.3680017644$; finite-selector gain also contains heat attenuation. |
| Low-viscosity controls | $\nu=0.05$ remains unresolved under the stated density-refinement screen; $\nu=0.02$ is rejected for numerical reliability. Neither establishes collapse or a global feedback no-go. |

The prospective primary law is fixed at **beta=0.45**, with no fitted beta or new softening parameter. The six beta cases are descriptive sensitivity comparisons. The source normalization **U_star remains independent of lambda, nu and feedback iterates**. Coupled source constraints select an admissible selector subset; no unique universal lambda is inferred. The exact uniform self-source branch exists for every positive selector.

The template-ordering theorem applies at a common fixed acceleration scale. It does not order physical Solar-System quadrupoles or catalogue likelihoods with separately fitted normalization and nuisance parameters. Nonuniform coupled closure, physical calibration, the global external-field quadrupole and the joint observational fit remain open. The versioned design record lists the pre-fit decisions still needed.

Read the [numerical summary](NUMERICAL_CONTROL_SUMMARY.md), [results JSON](tcgs_constitutive_control_comparison_results.json), [numerical protocol](tcgs_constitutive_control_comparison_protocol.json), [family and feedback policy](CONSTITUTIVE_FEEDBACK_POLICY_V10_2.md), [machine-readable design record](constitutive_feedback_registration_v10_2.json), and [revision review](GEOMETRY_CONTROLS_REVIEW_V10_2.md). The [comparison figure](tcgs_constitutive_control_comparison.pdf) shows the exterior response and template-distance scan.

## V10 results and reproduction

V10 extends the tested model in three specific respects:

- **Exact-form four-dimensional cochains.** On regular and affine-skew four-ball fixtures, the program checks integer incidence nilpotency, discrete closure, gauge invariance, analytic triangle fluxes and commutation with boundary restriction. Exact ranks recover the ball and boundary-sphere Betti numbers. This verifies the exact-form and boundary-subcomplex component of Gate B; the weighted reciprocal equation, nontrivial period sectors and production junction conditions remain open.
- **A conditional common boundary action.** The papers give an explicit surface-functional candidate and its corrected first variation, including normal energy derivatives and the material-current contribution. This links the boundary channels under stated hypotheses. Source selection of the coefficients/current and the singular-excision limit remain open at Gate S.
- **A converged prescribed-source three-dimensional calculation.** The program solves a regularized periodic nonlinear AQUAL problem for a specified Gaussian density contrast, then evaluates `Phi0=-U/U_*` through the three-dimensional Hopf–Cole readout. Independent manufactured PDE controls test the solver. This is a sequential calculation; the resulting readout density is not used as a new gravitational source.

Run from the repository root:

```sh
python -m pip install -r requirements.txt
python tcgs_v10_complete_geometry_verification.py
```

The default execution uses a primary grid of $33^3$ and a refinement grid of $65^3$, with target relative PDE residual $10^{-7}$. Both grids are odd, so the real Fourier first-derivative discretization has only its intended constant null mode. The acceleration scale and positive potential normalization from the primary fixture are held fixed in the refinement comparison. The recorded values below come from the [V10 numerical record](tcgs_v10_geometry_closure_results.json).

| Diagnostic | Primary $33^3$ grid | Refinement $65^3$ grid |
|---|---:|---:|
| Relative nonlinear PDE residual at the returned solution | $8.52\times10^{-8}$ | $8.41\times10^{-8}$ |
| Minimum sampled Hessian eigenvalue | 0.768021 | 0.765590 |
| Raw determinant-density mean error | $3.97\times10^{-7}$ | $4.66\times10^{-11}$ |
| Numerical density renormalization | None | None |

The relative $L^2$ density difference across these two grids is approximately **0.01047**. This is one fixed-parameter spatial comparison, with a finite grid difference still visible; it does not establish an asymptotic convergence rate, zero-permeability-floor limit or viscosity-removal limit. The JSON separately records source compatibility, flux balance, heat positivity, Hessian eigenvalues, density extrema and iteration status. Symmetry-related peak sets agree under the declared tolerance for this fixture; a unique-grid-index alignment is not asserted.

| V10 file | Content |
|---|---|
| [tcgs_v10_complete_geometry_verification.py](tcgs_v10_complete_geometry_verification.py) | Executable cochain checks, interpolation-template comparison, manufactured PDE controls, three-dimensional nonlinear solve and convex readout. |
| [tcgs_v10_geometry_closure_results.json](tcgs_v10_geometry_closure_results.json) | Numerical definitions, runtime, final-state residuals, stopping status, refinement and feedback diagnostics. |
| [tcgs_v10_geometry_closure_fields.npz](tcgs_v10_geometry_closure_fields.npz) | Exported source, potential, density and supporting numerical fields. |
| [tcgs_v10_geometry_closure.png](tcgs_v10_geometry_closure.png) | Three-panel figure for the scoped constitutive and three-dimensional numerical comparisons. |
| [Submitted V10 numerical record](data/v10_submitted/tcgs_v10_geometry_closure_results.json) | Historical submitted results, retained separately. Its original convergence labels and heuristic Cassini ratios are superseded by the qualified V10 analysis. |

Running the program replaces its four root-level output files. `--grid`, `--refinement-grid`, `--max-iterations` and `--tolerance` select the numerical controls; `--refinement-grid 0` skips the optional refinement comparison. The numerical record identifies the grids, tolerances and returned diagnostics. No external observational dataset is used.

![V10 constitutive-template and three-dimensional scalar comparisons](tcgs_v10_geometry_closure.png)

### What remains open

The source and constitutive choices in this fixture are prescribed. The common nonlinear loop $U\to\Phi_0\to\rho_{\rm shadow}\to U$ has not been solved. Under the explicitly declared conversion to matching unit total mass, the relative density-contrast mismatch is approximately **0.9775**; this diagnostic confirms that the displayed sequential calculation is not a self-consistent feedback solution. The general source assignment, singular-orbit topology, full reciprocal and boundary/junction tests, total mechanical traction, coupled source equilibrium and physically registered transfer retain their open statuses.

The interpolation-family comparison measures distance to a fixed analytic RAR template; it is not a SPARC-catalogue likelihood. A rescaled algebraic quadrupole proxy supplies no Cassini significance or observational pass. The papers specify a prospective joint test and treat AeST as an external relativistic comparison class, with its source registration and relevant carrier tests still required. The arithmetic supplement retains its finite Z0/Z1 results; Z2–Z3 source derivation and exact continuum identification remain open.

## Scientific scope

The convex sector establishes a scalar readout **conditional on a prescribed smooth periodic input** $\Phi_0$. At positive selector and regularization parameters, its Hopf–Cole representation gives strict convexity, a degree-one torus gradient map, and exact continuum conservation of a declared reference measure. Finite weighted-site constructions give power cells dual to a regular subdivision. These are mathematical results, with their hypotheses stated in the [methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf).

The papers derive exact scalar comparison and composition laws, reference-mass transport, and examples of noncommuting sharp-first and large-selector limits. Within the framework, $\lambda$ is an ordering label for the readout, and $\nu$ is map regularization. Finite-regularization density transport includes a correction to the Burgers velocity. The derivations and their qualifications are developed in the papers; V10 claims no new semigroup or sharp-limit numerical experiment.

### Source assignment and the fixed gravitational sign

Gate 0 requires a registered assignment $[\Phi_0]=\mathcal R_{\mathfrak m_0}[\Xi]$, with the scalar input considered modulo additive constants. The gravitational candidate has **required sign $s_U=-1$**, fixed by the convention $-\nabla\!\cdot(\mu\nabla U)=\text{positive source}$ and $\Phi_N=-U$. Its initial comparison velocity follows the attractive direction. The additional initial-density sign check requires the registered Euclidean, **constant-positive-$\mu$** contrast problem. See the source-assignment discussion in the [methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf).

V10 evaluates the negative-$U$ assignment for a prescribed three-dimensional fixture. Its production source selection from $\Xi$ remains open, and the coupled $U\to\Phi_0\to\rho\to U$ problem remains unsolved; that problem must satisfy periodic compatibility. Source equilibrium, reciprocal-field and boundary coupling, dimensional mechanical traction, viscosity removal, and physical transfer remain subject to the declared gates. The arithmetic supplement does not claim a proof of the Riemann hypothesis. These limits are recorded in the papers and claim ledgers.

## Reproduce the retained V9-B calculation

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

These requirements specify NumPy 2.3.5, SymPy 1.14.0, and mpmath 1.3.0. The programs write `data/primitive_spectral_audit.json` and `data/consistency_recipe_audit.json`, respectively. Their retained reports predate V10 and preserve their original execution scope.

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

Cite the software as **10.0.16-predeposit, 11 December 2026**. The companion and methods citation files identify the V10.16 manuscripts for the new calculation. When citing the companion or methods PDFs in this repository, use **V10.15, 3 December 2026**. The vortex paper is version 2 and the finite-slab note is version 1, both dated 3 December 2026. Each supplement carries its own revision and date. Machine-readable records are available for the [companion](CITATION.cff), [methods paper](metadata/methods/CITATION.cff) and [finite-slab note](metadata/finite_slab/CITATION.cff).

Copyright © 2026 Henry Arellano-Peña. The authored manuscript material and supporting material are distributed under the [Creative Commons Attribution 4.0 International License](LICENSE.txt). Cited third-party works retain their own authorship and rights.

## V10.1 review — 29 November 2026

The [geometry review](GEOMETRY_REVIEW_2026-11-29.md) reconciles the complete methods and companion papers with the verified V10 implementation. It preserves the established derivations, labels and earlier numerical records. The short submitted V10-FINAL documents do not replace the full manuscripts.

An [independent rerun](data/independent_verification_20261129.json) reproduced all 304 numerical fields and every saved field array exactly in the recorded runtime. The numerical program, existing output files, figures and arithmetic supplement are unchanged. This verification adds no source-equilibrium solution or physical experiment. The source/readout feedback condition and the global model quadrupole remain open.

The prospective Cassini comparison now records both the historical Hees et al. estimate, $Q_2=(3\pm3)\times10^{-27}\,\mathrm{s}^{-2}$, and the Park et al. 2026 estimate, $Q_2=(1.6\pm1.8)\times10^{-27}\,\mathrm{s}^{-2}$, with one-standard-deviation uncertainties. The [measurement record](data/gate_f2_cassini_measurements.json) requires a signed residual about the selected observational mean and a model quadrupole computed in the matching convention. These overlapping tracking-data analyses must not be multiplied as independent likelihood factors. No model likelihood or timestamped preregistration is claimed.

Sources: [Hees et al. (2014)](https://doi.org/10.1103/PhysRevD.89.102002) and [Park et al. (2026)](https://doi.org/10.1103/r7n8-kw38). The existing bibliographies are retained and the new comparator is appended. No DOI is assigned to this manuscript revision.
