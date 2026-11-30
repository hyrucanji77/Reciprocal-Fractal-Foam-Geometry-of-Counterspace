> **Repository location notice.** This directory preserves the submitted Python, JSON and figure evidence. References below to manuscript source files describe the separately maintained paper packages; LaTeX documents and source archives are excluded from this repository. The amended current driver and result files are at the repository root.

# TCGS-SEQUENTION V10.10 Closure Package
Date: 30 November 2026
Author: Henry Arellano-Pena (harellano@unal.edu.co)
License: CC BY 4.0

## Package Contents
1. `v10_10_core_companion_duality_morphology.tex`
   Overleaf LaTeX extension for `reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B-9.tex`. Insert via `\input{v10_10_core_companion_duality_morphology}` immediately after Section 12.6 (before Section 13).
2. `v10_10_conservative_methods_duality_morphology.tex`
   Overleaf LaTeX extension for `TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B-9.tex`. Insert via `\input{v10_10_conservative_methods_duality_morphology}` immediately after Section 14.8 (before Section 14.9) and merge Table `tab:v10-10-ledger` into Appendix C.
3. `tcgs_v10_10_duality_morphology_and_torus_em.py`
   Complete reproducible Python verification suite executing:
   - Compton-Schwarzschild reciprocal involution D(m) = m_*^2 / m and log-scale convex admissibility wedge u >= |mu|.
   - 3D cubical cochain Bianchi closure (d_2 F_h = 0), gauge invariance, and S^1 linking holonomy verification.
   - 5-class 3D stratified morphology preflight (N = 33^3 odd grid): isolated bubble (4D cylinder), toroidal donut (S^1), thin filament, multiscale 3D foam, and mixed singular-managed domain.
4. `tcgs_v10_10_duality_morphology_protocol.json`
   Preregistered computational protocol for V10.10.
5. `tcgs_v10_10_duality_morphology_results.json`
   Machine-readable verification ledger produced by the script.
6. `tcgs_v10_10_duality_morphology_and_torus_em.png`
   Publication-grade 6-panel figure referenced directly in `v10_10_core_companion_duality_morphology.tex`.
