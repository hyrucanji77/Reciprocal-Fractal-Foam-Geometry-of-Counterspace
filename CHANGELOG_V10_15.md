# Geometry V10.15 and the finite-slab verification note

3 December 2026 · Henry Arellano-Peña

The [combined reading copy](papers/TCGS_Geometry_and_Vortex_V10_15.pdf) contains six works. The geometry and methods papers appear at V10.15, the arithmetic supplement at V10 revised, Supplement II at V10.9, the vortex paper at version 2, and the finite-slab note at version 1.

## Quantized vortex filaments

Companion Appendix B and methods Appendix G give the geometric and numerical setting for quantized circulation and interscale transfer. The standalone paper treats filament vorticity as the transverse pullback of a two-current. It derives separate criteria for a real velocity primitive and an integral circle-valued phase. Choosing the source sheet, its coupling and a physical line law requires independent registration. The examples test circulation periods, line production, orientation statistics, softened wire energy, and shell exchange. [Vortex paper](papers/Quantized_Vortex_Filaments.pdf) · [Filament calculations](Numerical_controls/README.md)

## Operational response in a coupled space–time solve

Methods §5.4 defines the response of earlier states to a later control using the full discrete system and both time endpoints. Appendix B.5 fixes the benchmark conventions. The companion distinguishes the selector label, heat scale and operational carrier clock. Applying the clocked test to a physical carrier requires an independent clock, late intervention and earlier observable. [Methods paper](papers/TCGS_conservative_discrete_source_to_readout_FINAL_AMENDED_V9B.pdf) · [Companion paper](papers/reciprocal_fractal_foam_core_companion_FINAL_AMENDED_V9B.pdf)

For the registered separated windows with $N=4m+2$ time intervals, the spatially uniform upwind block has rank one and its weighted gain is asymptotic to $[(5+\sqrt{5})/40]N^{-1}(\sqrt{5}-2)^{N/2}$. The central gain is $1/8+7/(16\sqrt{2}\,N)+O(N^{-2})$. These theorems apply to the spatially uniform mode. The uniform-mode gain bounds the full operator norm from below. A uniform upper estimate over nonzero spatial frequencies remains open. [Finite-slab note](papers/Finite_Slab_Response.pdf) · [Reference calculations](Causal_readout_benchmark/README.md) · [Uniform-mode checks](Causal_readout_benchmark/uniform_mode/README.md)
