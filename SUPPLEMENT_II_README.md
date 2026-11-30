> **Repository edition.** The [compiled Supplement II](papers/TCGS_periodic_feedback_bifurcation_supplement.pdf), Python controls and recorded results are published here. The preserved build instructions below describe the separately maintained manuscript package; LaTeX sources and source archives are excluded from this repository.

# Supplement II: V10.9 stable mathematical freeze

**Periodic Scalar Feedback, Local Bifurcations, and Lattice-Conditioned Patterns**  
Supplement II to *Conservative Discrete Source-to-Readout Maps in Four Dimensions*  
Henry Arellano-Peña · V10.9 · 29 November 2026 · CC BY 4.0

The entrypoint remains `TCGS_periodic_feedback_bifurcation_supplement.tex`. Retain every earlier required input and add `constitutive_metric_existence_remark.tex` beside it. The existing pdfLaTeX and Biber build instructions below remain applicable. Established theorem statements, equation labels, numerical records and bibliography architecture retain their scope.

The short addition qualifies the remaining existence problem and the sharp limit. Its whole-space density gain assumes a uniform reference `sigma == 0`, not merely zero integrated reference excess. At the necessary matched selector, the `L2` heat multiplier approaches one at zero wave number without an isolated finite-dimensional critical eigenspace. The fixed-point derivative has nonclosed range, so the usual finite-mode bifurcation and bounded-inverse implicit-function arguments do not apply there. This observation does not exclude all nonlinear small-amplitude branches, and it is not a theorem about an undeclared coupled potential–density space.

The linear heat limit as `nu` decreases to zero is strong rather than operator-norm convergence. The full nonlinear heat–log remainder is retained in a sharp-limit balance. Neither this linear observation nor cancellation in the necessary selector label proves that the complete model is independent of `delta` or `nu`. The earlier matched prescribed-source lemma remains an integrability result, not an isolated self-source existence theorem.

`stable_mathematical_record_v10_9.json` freezes the established mathematical record. `GATE0_HANDOFF_V10_9.md` records the remaining physical inputs and prospective registration work. This release introduces no numerical runs or physical assignments. The freeze does not complete physical Gate 0 and does not convert the retrospectively motivated metric candidate into an earlier independent preregistration. Physical mass and the established coordinate-density factor retain their previous conventions.

The complete V10.8 guide and all earlier instructions follow unchanged. Historical version descriptions apply to the model and results specified in those entries.

---

## Preserved V10.8 guide and earlier instructions

# Supplement II: V10.8 constant constitutive-metric readout candidate

**Periodic Scalar Feedback, Local Bifurcations, and Lattice-Conditioned Patterns**  
Supplement II to *Conservative Discrete Source-to-Readout Maps in Four Dimensions*  
Henry Arellano-Peña · V10.8 · 29 November 2026 · CC BY 4.0

The independent entrypoint remains `TCGS_periodic_feedback_bifurcation_supplement.tex`; use pdfLaTeX and Biber as in the preserved instructions below. The main methods entrypoint remains unchanged. Existing equation numbers, labels, bibliography architecture, and the complete Euclidean and periodic analyses retain their meanings.

## Additional inputs and scope

Keep the following new inputs beside the supplement entrypoint, together with all earlier required files:

- `constitutive_metric_compatibility.tex`
- `constitutive_metric_decay.tex`
- `constitutive_metric_registration.tex`

The exact new matrix condition is `(M-M0)*A_e = (4*pi*G*bar_rho*Lambda/U_star)*M*B`. Under zero reference excess and nonzero integrable total mass, its invariant form is `Lambda*B = [U_star/(4*pi*G*bar_rho)]*A_e`. The matched constant choice `B=A_e` gives a necessary scalar selector only; neither the tensor identity nor the prescribed-source `L1` lemma establishes an isolated coupled solution. The earlier `B=I` obstruction and periodic controls remain unchanged.

The coordinate convention preserves physical mass in `dX`. Under `X=S*Y`, `S=A_e^(1/2)`, `D=det(S)`, the per-`dY` density is `D*rho_X(SY)` and the transformed field coefficient is `4*pi*G/D`. The Jacobian determinants of the conjugate maps agree. Physical reference measure and readout metric are separate registrations, and the isotropic Euclidean selector is `Lambda_E=mu_e*Lambda` for the matched convention.

The new focused control and record are `tcgs_constitutive_metric_readout.py`, `tcgs_constitutive_metric_readout_results.json`, `CONSTITUTIVE_METRIC_READOUT_SUMMARY.md`, and `constitutive_metric_readout_registration_v10_8.json`. These retain the distinction between prescribed-input checks and nonlinear self-source existence. No periodic continuation is added. Physical calibration and source/reference values remain unassigned. This is a retrospectively motivated mathematical candidate that requires a prospective freeze before target use, not a claim of an earlier independent preregistration.

The final release manifest gives actual page counts and compilation status. The previous build instructions and release descriptions follow in their original form; their dated scientific statements apply to the models specified there.

---

## Preserved V10.7 guide and earlier instructions

# Supplement II: build and cross-document references

**Periodic Scalar Feedback, Local Bifurcations, and Lattice-Conditioned Patterns**  
Supplement II to *Conservative Discrete Source-to-Readout Maps in Four Dimensions*  
Henry Arellano-Peña · V10.7 · 29 November 2026 · CC BY 4.0

This supplement is an independent article. It contains the complete established periodic feedback analysis, followed by the new analytical results on the uniform-background scale limit, source registration and finite-excess mass balance. The main methods article retains its physical registration and directs readers here for the detailed periodic arguments. The separate arithmetic supplement keeps its existing filename and scope.

## V10.7 additions and scope

The supplement now includes the exact directional finite-excess compatibility theorem, a sufficient-decay and global-diffeomorphism lemma, and the distinction between spherical monopole flux and an absolutely integrable self-source. In the uniform-background residual-readout formulation, nonzero finite excess requires an isotropic tangent. The isotropic necessary selector is a candidate whose admissible set is contained in the corresponding singleton; it is not an existence theorem. The anisotropic r^-3 tail has divergent positive and negative masses, and spherical versus ellipsoidal exhaustions may give different finite parts.

The new source inputs are `isolated_mass_compatibility.tex` and `isolated_mass_decay.tex`; both must remain beside the supplement entrypoint. One focused control, `tcgs_isolated_mass_compatibility.py`, with its result JSON and `ISOLATED_MASS_COMPATIBILITY_SUMMARY.md`, checks the flux and integrability distinctions. No periodic continuation is added or rerun. The final manifest supplies actual page counts and compilation status.

Physical coefficient identification, the source realization, the reference measure, the external field and the boundary class still require joint Gate-0 registration. No new physical calibration or coupled isolated solution is supplied. The following V10.6 construction and build instructions remain applicable; their historical scientific statements retain their explicitly dated scope.

## Select the Overleaf entrypoint

The supplement's entrypoint is:

`TCGS_periodic_feedback_bifurcation_supplement.tex`

In either distribution, select that file as the Overleaf main document, use **pdfLaTeX**, and allow **Biber** to build the numeric bibliography from `references.bib`. In the methods package, `main.tex` compiles the main methods article. In the standalone supplement distribution, `main.tex` is a convenience entrypoint for Supplement II itself. Do not select one of the four content fragments as the main document.

The supplement requires these inputs alongside its entrypoint:

- `supplement2_feedback_diagnostic.tex`
- `supplement2_spectral_external_field.tex`
- `supplement2_cubic_branches.tex`
- `supplement2_hexagonal_branches.tex`
- `scale_regularization_proposition.tex`
- `isolated_mass_compatibility.tex`
- `isolated_mass_decay.tex`
- `references.bib`
- The retained `tcgs_v10_geometry_closure.png` figure, under its existing package location.

The four numbered content fragments concatenate byte for byte to the complete relocated feedback block: **57,154 bytes and 1,180 lines**. The independent scope and definitions in the supplement do not replace that material. The previous complete methods source is preserved in `baseline/v10_5_before_feedback_supplement/`; the migration record is `verification/v10_6_relocation/migration_manifest.json` in the methods package.

## Local build

Run from the supplement's directory:

```sh
pdflatex -interaction=nonstopmode -halt-on-error TCGS_periodic_feedback_bifurcation_supplement.tex
biber TCGS_periodic_feedback_bifurcation_supplement
pdflatex -interaction=nonstopmode -halt-on-error TCGS_periodic_feedback_bifurcation_supplement.tex
pdflatex -interaction=nonstopmode -halt-on-error TCGS_periodic_feedback_bifurcation_supplement.tex
```

The output is `TCGS_periodic_feedback_bifurcation_supplement.pdf`. Repeat the last command if LaTeX requests another cross-reference pass. The final release manifest records the verified page and reference counts; no count is inferred from the source length.

## Shared equation and figure numbering

Equation (180) is restated locally as the prescribed-source sequence. The relocated feedback diagnostic remains **Equation (181)** with label `eq:vten-feedback-diagnostic`; the relocated scalar figure remains **Figure 8** with label `fig:vten-scalar-verification`. These identifiers keep their established meanings in both documents. New numbered equations in the later supplementary analysis use the `S2.n` format.

The main methods article reserves the two relocated counter positions, so its later equation and figure numbers remain unchanged. It imports only the two moved labels and their `@cref` aliases from `feedback_supplement_labels.aux`, using `xr-hyper` and the adjacent supplement PDF. The shipped four-line snapshot permits a fresh Overleaf compilation of the main article without first compiling the supplement. There is no reverse import from the supplement and no circular reference dependency.

Keep `TCGS_periodic_feedback_bifurcation_supplement.pdf` beside the main PDF when distributing them together so the external equation/figure links can reach their destinations. The main article's complete established bibliography order is retained. The supplement has its own numeric list containing its functional citations.

## Refresh the label snapshot after editing the supplement

The supplied snapshot corresponds to the released supplement. If its pagination or reference destinations are later changed, first compile the supplement to resolve its references. Then copy the four relevant lines from the resulting `.aux` file into `feedback_supplement_labels.aux` before rebuilding the main article. For a local build, the following command performs the selective copy:

```sh
python3 - <<'PY'
from pathlib import Path

source = Path('TCGS_periodic_feedback_bifurcation_supplement.aux')
keys = {
    'eq:vten-feedback-diagnostic',
    'eq:vten-feedback-diagnostic@cref',
    'fig:vten-scalar-verification',
    'fig:vten-scalar-verification@cref',
}
lines = [
    line for line in source.read_text().splitlines()
    if any(line.startswith('\\newlabel{' + key + '}') for key in keys)
]
if len(lines) != 4:
    raise RuntimeError('Expected exactly four resolved supplementary label records.')
Path('feedback_supplement_labels.aux').write_text('\n'.join(lines) + '\n')
PY
```

For Overleaf, the same four lines can be copied from the supplement's generated `.aux` file, available among its output files, into the supplied snapshot. Importing the entire supplementary `.aux` would also import its locally restated Equation (180); the selective snapshot avoids that duplicate.

## Scientific and numerical scope

V10.6 introduces **no new periodic continuation or spectrum runs**. Existing code, protocols and results preserve their original scope. The whole-space scale result applies to its separately normalized uniform-background linearization; it does not transfer a periodic Fourier kernel to a nonuniform isolated reference. The excess-mass result is a necessary compatibility condition, not an isolated coupled-field existence theorem.

Physical progress requires independent identification of `xi`, the registered source reduction with its amplitude/phase or statistical data, and the physical reference/background with compatible excess and boundary-volume conditions. Neither the supplementary computations nor this release assigns missing physical inputs, an observational pass, a new publication or a DOI.
