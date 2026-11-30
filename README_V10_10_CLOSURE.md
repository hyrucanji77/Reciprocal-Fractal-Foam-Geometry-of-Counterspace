# V10.10: reciprocal identities and prescribed morphology controls

Henry Arellano-Peña · 30 November 2026 · CC BY 4.0

This is the corrected integration guide for the V10.10 results. The original seven-file submission is preserved without alteration in `data/v10_10_submitted/`, including the original document with this filename. The present guide identifies the accepted mathematics, the executed numerical scope, and the claims that remain open. It accompanies surgical amendments of the existing methods and companion articles; it does not replace either article or the frozen V10.9 record.

## Governing source and supplied evidence

The governing framework remains **TCGS-SEQUENTION_core19.pdf**, supplied as `TCGS-SEQUENTION_core19(3).pdf` and materialized at `project_sources/02-TCGS-SEQUENTION_core19-3-.pdf`. The established bibliography key is `Arellano2026Counterduction`; the first governing article carries DOI `10.20944/preprints202511.1472.v2`. Core20 is not substituted as governing. The Core19 compilation hash is `a40bdcc83c28cb8e3728c5389a9fb5b30f0a45ea910216f2337a4e36431f0b4b`.

The supplied archive is `results3-20261130T134608Z-1-001.zip`, SHA-256 `8d8f734b012f23dff3e19e8374aca793a07f07c416aaab81d50b816e3fe1aa8f`. Its original protocol was supplied with results; independent preregistration is not established. The amended protocol records thresholds before its amended execution, explicitly after inspection of the supplied evidence. See [the scientific review](V10_10_RESULTS_REVIEW.md) and [the registration record](duality_morphology_registration_v10_10.json).

## What this revision establishes

- The exact reciprocal mass transformation `D(m)=hbar*c/(2*G*m)` exchanges the stipulated reduced-Compton and Schwarzschild formulas. The logarithmic wedge is conditional on the stated radius inequalities; neither a universal physical admissibility law nor symmetry of the full field action is inferred.
- The same scalar Hopf–Cole operator is evaluated on five prescribed inputs: localized, ring, transverse Gaussian, band-limited Fourier, and mixed. The input profiles and numerical readouts are distinguished from singular strata, physical halos, four-dimensional realizations and measured output topology.
- The original `33³` fixtures are reproduced, and their normalized trigonometric interpolants are frozen for refinements at `65³` and `97³`. Phases, amplitudes and normalization are held fixed; random fields are not regenerated and density is not renormalized.
- An exact-sector cubical cochain comparison checks closure, gauge invariance and vanishing coordinate-two-torus periods on full `T³`. A separate constant harmonic `T³` control demonstrates a nonzero period. Neither calculation constructs the punctured `S⁴ \ S¹` problem or a coupled scalar/electromagnetic solution.

All **47 declared finite numerical controls pass**. The `complete` flag concerns those controls only. Physical Gate 0, isolated nonlinear self-source existence, the relevant interface and constitutive field solves, physical calibration and observational testing remain open. The existing V10.9 necessary conditions and Supplement II retain their original hypotheses and meanings.

## Files and reproduction

The canonical program is `tcgs_v10_10_duality_morphology_and_torus_em.py`. Its exact executed output is `tcgs_v10_10_duality_morphology_results.json`, with protocol `tcgs_v10_10_duality_morphology_protocol.json` and frozen samples `tcgs_v10_10_duality_morphology_frozen_inputs.npz`. The vector PDF and PNG retain the basename `tcgs_v10_10_duality_morphology_and_torus_em`; they now show the reciprocal diagram and all five scalar fixtures without an unsupported electromagnetic overlay. The actual odd-grid slice is `z=pi-pi/33`.

Install the existing pinned numerical environment plus the independent checker dependencies:

```sh
python -m pip install -r requirements-v10_10.txt
```

From the package root, rerun the amended controls into a separate output directory:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_v10_10_duality_morphology_and_torus_em.py --output-dir verification/v10_10_rerun
python v10_10_independent_verification.py
```

Both Python drivers remain together at the package root. The independent checker writes `v10_10_independent_verification.json` beside itself; its recorded release output is preserved at `verification/v10_10_controls/v10_10_independent_verification.json`. The comparison with the unmodified submitted driver is recorded at `verification/v10_10_controls/v10_10_submitted_reproduction_comparison.json`. Rerunning can change timestamps and last floating digits; compare the declared diagnostics and provenance, not only a newly generated file hash.

The package-specific LaTeX addition is `v10_10_conservative_methods_duality_morphology.tex` or `v10_10_core_companion_duality_morphology.tex`. The existing manuscript entrypoints, filenames, earlier equations, links and references are retained. Use the already integrated manuscript rather than inserting the raw submitted snippets a second time. The original insertion instructions and unsupported formulations remain available only as preserved submitted evidence.

## Interpretation

At `N=33`, the smallest sampled Hessian eigenvalue is `0.45577151520878484` and the largest raw mean-mass error is `1.1880776251693703e-7`. At `N=97`, the smallest sampled eigenvalue is `0.45159669511146194`; the mean-mass errors round to zero in the recorded floating arithmetic. These are finite-grid results. The output does not claim a certified continuum error or measured Betti numbers of density level sets.

The original `stable_mathematical_record_v10_9.json` and `GATE0_HANDOFF_V10_9.md` remain historical records. The present registration adds a separate, scoped V10.10 computational comparison and does not silently change the physical source rule, reference measure, external field, constitutive metric, or open existence problem.
