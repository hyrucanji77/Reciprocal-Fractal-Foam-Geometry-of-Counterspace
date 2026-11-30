# V10.9 final build and preservation QA

The methods paper, Supplement II, and companion compiled successfully with the existing genuine pdfLaTeX/Biber environment. Supplement II was built first. Its selective four-label external AUX already matched the new build exactly and remained byte-identical. The methods paper and companion were then built in parallel.

| Document | Pages | Numbered references | Final log status |
|---|---:|---:|---|
| Methods | 114 | 49 | Clean |
| Supplement II | 34 | 12 | Clean |
| Companion | 48 | 58 | Clean |

All final logs contain zero undefined references, overfull boxes, LaTeX warnings/errors, BibLaTeX warnings, or outstanding Biber/cross-reference rerun requests. Every V10.8 AUX label number is preserved: 634 methods labels, 98 supplement labels, and 172 companion labels, including cleveref aliases. The complete 49-, 12-, and 58-entry bibliography sequences are unchanged. No reference was added.

Supplement II retains equations (180)/(181), Figure 8, equations (S2.1)–(S2.22), all preceding propositions/theorems/lemmas, and Conclusion section 8. The only new numbered result is Remark 7.8. Its displays are unnumbered, so no equation number changes. The remark distinguishes the continuous-spectrum threshold from a simple eigenvalue, retains the exact nonlinear heat–log term in the self-source residual, and distinguishes strong linear convergence from a nonlinear sharp-limit assertion.

Independent scientific review found no substantive mathematical error in the new remark or the compact methods/companion additions. Two small rigor clarifications were added to the new remark before compilation: the unitary Fourier convention for the unit-norm low-frequency sequence, and an explicit definition of C_nu before its heat–log remainder. No other source or layout repair was required during this build task.

Supplement II pages 31–33 were inspected at full size, together with title, contents, endmatter, and reference boundaries 1, 2, 33, and 34. A separate agent independently reviewed all these pages, and the root reviewer independently inspected the new mathematics and Conclusion boundary on pages 31–32. Methods pages 64–65 and companion pages 35–36 were inspected at full size; methods boundaries 1, 111, and 114 and companion boundaries 1, 44, and 48 were inspected as contact sheets. No clipping, overlapping text, missing glyphs, broken radicals, or equation-number collisions was found. Rendered pages remain under `tmp/v10_9_build/visual` and are not duplicated in the release packages.

Independent preservation records verify all 23 archived scientific source/bibliography files: 8,624 prior nonblank methods lines and 4,622 companion lines remain in order, either exactly or with the exact comment prefix used to retain superseded release metadata. Historical README bodies remain exact suffixes. Expanded SHA-256 checks verify 81 methods numerical files, 84 companion numerical files, and seven prior registration records per package against the V10.8 release ZIPs and archived checksums. The earlier baseline archives and all V10.8 predecessor archives also match their release records. The arithmetic supplement PDF is unchanged and was not rebuilt.

No numerical driver, new control, or periodic continuation was executed. The revision supplies no physical calibration and no isolated existence result. Canonical PDFs were copied only after clean compilation, number/reference preservation, archive checks, and visual review.

`FINAL_DOCUMENT_VALIDATION.json` records the final counts, PDF hashes, exact numbering/reference checks, preservation-record links, the two rigor clarifications, and visual-review scope. Final logs/AUX/BBL/BLG files, source hashes, source/bibliography differences, environment records, and the independently prepared numerical/archive/source-line preservation records accompany this report.
