# V10.11 repository update

**Manuscript revision:** V10.11, 30 November 2026.  
**Repository/package version:** `10.0.11-predeposit`.

This update brings the repository from its V10.9 snapshot to the accepted V10.11 papers and cumulative supporting materials. It is a repository update; no formal GitHub release or tag is created. DOI deposition is deferred, and repository visibility is unchanged.

## Updated papers

- [Methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf): 116 pages and 53 numbered references.
- [Companion paper](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf): 53 pages and 62 numbered references.
- Supplement II retains its 34 pages, 12 references and previously accepted scientific content; the arithmetic supplement is also unchanged.

Canonical document filenames are preserved. The complete bibliographies remain in [references/](references/README.md).

## Materials added since the previous repository snapshot

The V10.10 [control driver](tcgs_v10_10_duality_morphology_and_torus_em.py), [frozen input arrays](tcgs_v10_10_duality_morphology_frozen_inputs.npz), [results](tcgs_v10_10_duality_morphology_results.json), [protocol](tcgs_v10_10_duality_morphology_protocol.json), figures and independent checks accompany the papers. The calculations concern five prescribed scalar inputs, refinement of the same Fourier data, reciprocal-scale algebra and separately scoped cochain controls on the full three-torus. Their execution records and interpretation are described in [V10_10_RESULTS_REVIEW.md](V10_10_RESULTS_REVIEW.md).

V10.11 adds the Carr/BHUP attribution, qualifies the exact reciprocal normalization and dimensional assumptions, and distinguishes strict continuum heat positivity from sampled minima near $e^{-4}$. The auxiliary material moves to companion Appendix A and methods Appendix F; methods §14.10 retains a short registration summary. Four scholarly references are added while previous reference numbers are preserved. The [V10.11 review](V10_11_SCOPE_REVIEW.md) records the precise amendments.

## Preserved scope

The previous numerical outputs, figures, source inputs, supplements and historical records remain preserved. No numerical suite or physical calculation was rerun for this repository update. Physical Gate 0, the complete source reduction and isolated nonlinear self-source existence remain open. The new repository contents make no additional empirical or physical-calibration claim.

The current [manifest](manifest.json) and [SHA256SUMS](SHA256SUMS) bind the distributed files. Compiled papers, Python programs, numerical data, figures, bibliographies and documentation are included. LaTeX documents, Overleaf/source archives, build logs and third-party publication PDFs are excluded.
