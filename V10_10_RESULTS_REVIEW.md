# Scientific assessment and implementation of the V10.10 results

**Revision:** V10.10 · **Date:** 30 November 2026 · **Framework:** TCGS–SEQUENTION Core19 · **License:** CC BY 4.0

## 1. Decision and source basis

The submission supports an exact algebraic reciprocal identity and a useful collection of prescribed-input numerical controls. Its numerical diagnostics reproduce, subject to floating rounding and missing fields in the submitted JSON. Its stronger claims about a general morphological classification, four-dimensional source reconstruction, linked electromagnetic topology and coupled field closure do not follow from the submitted program. The implementation retains the supported results, corrects those interpretations, and preserves the original evidence separately. [S2–S7]

Core19 remains the governing framework. The first article in the supplied compilation explicitly distinguishes the motivation supplied by mass–radius cartography from unique reconstruction of Counterspace; its A4 requires source-grounded constitutive economy. These qualifications are retained here. The relevant passages occur on PDF pages 5–7 of the supplied 1,306-page compilation; these are file-page indices, not the separate articles’ printed pagination. No equation below is treated as a proof of the source ontology or as a derivation of the complete Extrinsic Constitutive Law. [S1]

| ID | Source or record | Role and exact identification |
|---|---|---|
| S1 | `TCGS-SEQUENTION_core19.pdf` | Governing compilation supplied as `TCGS-SEQUENTION_core19(3).pdf`; source path `project_sources/02-TCGS-SEQUENTION_core19-3-.pdf`; SHA-256 `a40bdcc83c28cb8e3728c5389a9fb5b30f0a45ea910216f2337a4e36431f0b4b`. Established citation key: `Arellano2026Counterduction`; first governing article DOI: `10.20944/preprints202511.1472.v2`. |
| S2 | `results3-20261130T134608Z-1-001.zip` | Original seven-file submission; SHA-256 `8d8f734b012f23dff3e19e8374aca793a07f07c416aaab81d50b816e3fe1aa8f`; its extracted files are retained under `data/v10_10_submitted/`. |
| S3 | Submitted Python driver | `data/v10_10_submitted/tcgs_v10_10_duality_morphology_and_torus_em.py`; defines the original algebra, cubical and scalar fixtures. |
| S4 | Submitted numerical JSON and protocol | Original files with stems `tcgs_v10_10_duality_morphology_results` and `tcgs_v10_10_duality_morphology_protocol`; retained with S3. The original JSON omits the electromagnetic block and Planck-length entry emitted by S3. |
| S5 | Submitted LaTeX additions | `data/v10_10_submitted/v10_10_core_companion_duality_morphology.tex` and `data/v10_10_submitted/v10_10_conservative_methods_duality_morphology.tex`; evidence for the proposed claims and original insertion instructions. |
| S6 | Amended control suite | Root-level `tcgs_v10_10_duality_morphology_and_torus_em.py`, its results/protocol JSONs, frozen-input NPZ, and PDF/PNG figure. Source, protocol and runtime hashes are recorded in the results. |
| S7 | Independent verification and reproduction comparison | `v10_10_independent_verification.py`; recorded JSONs under `verification/v10_10_controls/`; explicit incidence matrices, exact rational identities, Fourier interpolation controls, and comparison with the unmodified submitted driver. |
| S8 | V10.9 mathematical record and Supplement II | `stable_mathematical_record_v10_9.json`, `GATE0_HANDOFF_V10_9.md`, and the existing scalar-feedback supplement. They retain their stated assumptions and do not supply an isolated existence theorem. |
| S9 | Final implementation validation | `verification/v10_10_build/FINAL_DOCUMENT_VALIDATION.json`, preservation audit, visual review and final compiler records; document structure, source retention and build evidence. |

## 2. Exact reciprocal identities and their conditional interpretation

For the stipulated positive-mass formulas,

$$
\bar\lambda_C(m)=\frac{\hbar}{mc},\qquad
r_S(m)=\frac{2Gm}{c^2},\qquad
\ell_P^2=\frac{\hbar G}{c^3},
$$

direct multiplication gives $r_S(m)\bar\lambda_C(m)=2\ell_P^2$. Equality of the two lengths requires $m^2=\hbar c/(2G)$, so the unique positive coincidence point is

$$
m_* = \sqrt{\frac{\hbar c}{2G}},\qquad r_* = \sqrt2\,\ell_P.
$$

The reciprocal transformation $\mathcal D(m)=m_*^2/m$ obeys

$$
\mathcal D^2(m)=m,\qquad
r_S(\mathcal D(m))=\bar\lambda_C(m),\qquad
\bar\lambda_C(\mathcal D(m))=r_S(m).
$$

These are algebraic identities for the declared functions. In logarithmic variables $\mu=\log(m/m_*)$ and $u=\log(r/r_*)$, the two full curves become the lines $u=\mu$ and $u=-\mu$. Only the active portions of their upper envelope form the boundary rays of the wedge. If the additional radius condition $r\geq\max(r_S,\bar\lambda_C)$ is imposed, it is equivalent to $u\geq|\mu|$. The assumed inequalities, and any physical scope assigned to them, are logically distinct from the reciprocal algebra. [S1, S3, S5]

For $f(\mu)=|\mu|$,

$$
f^*(p)=\sup_\mu\{p\mu-|\mu|\}
=\begin{cases}0,&|p|\leq1,\\+\infty,&|p|>1.\end{cases}
$$

Thus the conjugate is the extended-real convex indicator of $[-1,1]$, not its zero–one characteristic function. Reflection of a positive scalar parameter in logarithmic coordinates does not, by itself, identify the full weighted unitary transformation used in another Hilbert-space construction. Similarly, reciprocity of two boundary formulas does not establish invariance of the nonlinear bulk action or boundary functional. Those extensions remain separate mathematical obligations. [S5, S8]

The executed floating checks use six entered masses through $10^{41}\,\mathrm{kg}$. Their largest fresh relative error is $3.3306690738754696\times10^{-16}$; the submitted upper bound $2.22\times10^{-16}$ is therefore replaced with the actual output. Exact rational arithmetic independently verifies the product and exchange identities for the entered decimal constants and five rational test masses. These checks do not constitute a new measurement of physical constants or an uncertainty assessment. [S6, S7]

## 3. Prescribed scalar controls and fixed-source refinement

The five constructions are scalar inputs on a periodic box: a localized Gaussian, a ring-shaped Gaussian, a Gaussian independent of the longitudinal coordinate, a band-limited Fourier field, and a mixed input. The canonical numerical source is the normalized trigonometric interpolant of each supplied $33^3$ sample array. This definition makes the numerical periodic extension explicit; it does not assert that the original minimum-image Gaussian formula is differentiably periodic across every cell seam. The Fourier phases and amplitudes form part of the fixed input. A power spectrum alone would not supply the same specification. [S3, S6, S8]

For each fixed input $\Phi_0$, the implementation evaluates

$$
\psi=e^{\nu\lambda\Delta}\exp\!\left(\frac{\Phi_0-p}{2\nu}\right),\qquad
C=p+2\nu\log\psi,\qquad
J=\det(I+\lambda D^2 C),
$$

with $\lambda=0.12$, $\nu=0.25$, $L=2\pi$ and an input oscillation of two on the original grid. The shift $p$ stabilizes the exponential and cancels from the unshifted potential. The recorded density is the dimensionless Jacobian, or relative density, whose reference cell average is one. For a probability reference $r_0=1/V$, the corresponding physical-coordinate probability density is $J/V$; the program does not introduce a physical mass or calibrate that reference. No output mass renormalization is applied. [S6, S8]

| Prescribed input at $N=33$ | $\min\psi$ | Minimum sampled Hessian eigenvalue | Raw mean-mass error | Minimum relative density | Maximum relative density |
|---|---:|---:|---:|---:|---:|
| Localized Gaussian input | 0.0183156389 | 0.6241071753 | 3.12128101e-12 | 0.246701141 | 1.11545513 |
| Ring-shaped input | 0.0183156045 | 0.4672334374 | 4.07348533e-09 | 0.218024484 | 2.1683287 |
| Transverse Gaussian input (z-invariant) | 0.0183155998 | 0.4557715152 | 0 | 0.211801911 | 1.35047422 |
| Band-limited multiscale input | 0.044127135 | 0.5438168539 | 1.18807763e-07 | 0.316013952 | 2.41252939 |
| Mixed prescribed input | 0.0379587295 | 0.5349005886 | 7.12182315e-08 | 0.316416351 | 2.29262185 |

In particular, $0.4557715152$ is below the rounded bounds $0.456$ and $0.4558$ used in the submitted prose. The revised text reports the diagnostic or uses an appropriately lower bound. Positive localized, ring and transverse input maxima produce depleted cores in this sign convention: to first order, $J=1+\lambda\Delta\Phi_0+O(\lambda^2)$, and a local potential maximum has nonpositive Laplacian. A positive scalar input should therefore not be described as a demonstrated gravitational halo. [S5, S6]

The $65^3$ and $97^3$ calculations retain the normalized $33^3$ Fourier coefficients. The random input is not regenerated, the amplitude is not normalized again, and a common physical-coordinate comparison is used. The maximum successive relative $L^2$ density discrepancies at the original grid points decrease from $2.7976074893\times10^{-4}$ for $33\to65$ to $7.4127218622\times10^{-6}$ for $65\to97$. [S6]

| Maximum diagnostic over five fixtures | $N=33$ | $N=65$ | $N=97$ |
|---|---:|---:|---:|
| Raw mean-mass error | $1.18808\times10^{-7}$ | $8.10463\times10^{-13}$ | Rounds to zero |
| Relative spectral/chain-rule Hessian discrepancy | $5.24517\times10^{-4}$ | $9.05894\times10^{-7}$ | $2.34742\times10^{-9}$ |

The second comparison differentiates $2\nu\log\psi$ spectrally and separately evaluates $2\nu(\psi_{ij}/\psi-\psi_i\psi_j/\psi^2)$. Agreement improves with refinement. At $N=97$, the smallest sampled Hessian eigenvalue among the fixtures is $0.45159669511146194$. Values reported as zero are floating arithmetic; positive samples and small quadrature errors are not certified continuum bounds. The existing analytic positivity and mass results require their own hypotheses and are not replaced by this computation. [S6, S8]

## 4. Why a general morphology classification is not established

The scalar construction permits these inputs to be evaluated by one operator, but this does not determine the topology of a selected density excursion set or prove a decomposition into five exhaustive morphological classes. A topology statement requires a registered observable, threshold or extraction rule, and appropriate nondegeneracy or stability conditions. The new computation supplies none of those missing physical assignments and does not label an arbitrary smooth mixture a singular source. [S3–S6, S8]

The dimensional distinctions also matter. A one-dimensional stratum in a four-manifold has codimension three. Its generic transverse intersection with a three-dimensional section has dimension $1+3-4=0$, not one. A persistent one-dimensional slice can be specified by additional source geometry, for example a suitably situated two-dimensional product stratum, but it does not follow from transversality alone. Similarly, a standard four-dimensional tubular neighborhood of a circle has boundary $S^1\times S^2$; a toroidal section requires a specified section geometry. A boundary torus $T^2$ has first Betti number two, whereas a solid torus has first Betti number one. The supplied text interchanged these objects. [S5; mathematical dimensional calculation]

These corrections preserve the conditional TCGS reading: one registered map may accommodate diverse inputs without multiplying ontic sectors. They do not turn those manufactured inputs into a source-derived reduction $[\Phi_0]=R_{\mathfrak m_0}[\Xi]$. A2 and A4 constrain that reduction; they do not make its missing registration automatic. [S1, S8]

## 5. Exact cochains, periods and the electromagnetic scope

The submitted electromagnetic calculation uses the full periodic cubical $T^3$ and a globally defined edge cochain $A$. Consequently $F=d_1A$ lies in the exact sector. The identities $d_2F=0$ and $d_1(A+d_0\chi)=d_1A$ follow from incidence nilpotence. For any closed two-cycle $z$,

$$
\langle F,z\rangle=\langle d_1A,z\rangle
=\langle A,\partial z\rangle=0.
$$

The amended program measures these coordinate-two-torus periods explicitly. Their maximum absolute value is $4.007085868630231\times10^{-15}$; the Bianchi and gauge errors are $1.1102230246251565\times10^{-16}$ and $1.8388068845354155\times10^{-15}$. These are successful exact-sector controls, not a nontrivial period-sector solution. [S3, S6]

The core-circle integral is $7.5398223686092205$, differing from $2\pi R_0$ by $8.333053265434414\times10^{-13}$ relatively. This loop lies inside a contractible disk in the unexcised periodic domain. A nonzero ordinary line integral of a non-flat potential around that circle is compatible with the flux through its spanning disk; it does not establish a linking-meridian invariant, flux quantization or a nonzero $H^2$ class. [S3, S6]

A separate comparison sets $F_{xy}=1/N^2$ and the other face components to zero. It has unit $xy$-period and zero discrete closure and codifferential, so it contrasts a nonzero period with the exact sector on the same $T^3$. The independent explicit incidence matrices have ranks $(26,52,26)$ and Betti numbers $(1,3,3,1)$. This verification concerns full $T^3$; it does not construct the cohomology or a harmonic representative on the different domain $S^4\setminus S^1$. Availability of a topological class is also distinct from selection of a field satisfying registered metric, boundary and constitutive equations. [S6, S7]

For the nonconstant exact fixture, $\max|d_1^\top F|=0.10259736237814528$. With the uniform Euclidean cubical Hodge and cell width $h$, the two-form codifferential is $\delta_hF=h^{-2}d_1^\top F$ and its maximum is $2.8301166665167496$. This is **not** $\delta(\star F)$ and **not** an interface residual. Compatible dual coclosure associated with $d_2F=0$ is algebraic. No separately registered interface restriction, junction matching, source-free constitutive solve or coupled scalar/electromagnetic solve is executed. [S6, S7]

## 6. Adopted, corrected and open claims

| Submitted proposal | Implemented status | Reason |
|---|---|---|
| Reciprocal Compton–Schwarzschild algebra | Adopted as mathematical derivation | Exact substitution, involution and conditional log-wedge proof. |
| Universal physical wedge or common action symmetry | Kept conditional/open | Boundary-formula algebra does not establish these stronger statements. |
| Same scalar operator on five inputs | Adopted as controlled numerical report | Original fixtures reproduce; independent checks and frozen-source refinement added. |
| Exhaustive singular-managed morphology theorem | Not adopted as a proved classification | No source strata, transverse product geometry, extraction rule or output topology calculation establishes it. |
| Exact normalized continuum mass from grid averages | Corrected | Raw finite-grid error is reported; the analytic mass statement retains its separate hypotheses. |
| Linked electromagnetic or nontrivial $S^4\setminus S^1$ control | Not adopted | The executed domain is full $T^3$ and the main field is globally exact. |
| Source-free/interface closure | Remains open | Incidence identities do not supply the missing constitutive or junction solve. |
| Independent preregistration | Not asserted | The supplied evidence preceded the amended threshold record. |
| Physical Gate 0 or isolated nonlinear existence | Unchanged and open | No required source, reference, scale, external-field or existence datum is supplied by the new fixtures. |

The corrected figure displays the conditional reciprocal diagram and all five scalar outputs. It uses $z=\pi-\pi/33$, rather than labelling the odd-grid middle index $z=\pi$, and omits the unsupported electromagnetic overlay. Staggered face components used in the separate magnetic-magnitude diagnostic are collocated before combination. [S3, S6]

## 7. Reproduction, preservation and remaining work

The amended protocol states its actual chronology: the thresholds are written before the amended execution but after the supplied evidence was inspected. All 47 finite-control checks pass, and the result record binds the driver, protocol, runtime and frozen input arrays. The independent exact-matrix, rational-algebra and analytic-Fourier controls pass as well. Their analytic Fourier-mode interpolation errors are below $1.71\times10^{-14}$. The supplied numerical evidence is retained rather than overwritten. [S4, S6, S7]

Use `requirements-v10_10.txt` and the commands in `README_V10_10_CLOSURE.md` to reproduce the controls. The canonical driver accepts a separate output directory; the independent checker expects the canonical driver beside it and additionally requires SymPy. No new execution is needed to reproduce the integration itself, because the executed release records accompany the amended manuscripts. [S6, S7]

The V10.9 freeze is preserved as a historical mathematical record. The new comparison does not change Supplement II’s necessary mass/metric conditions, prescribed-source admissibility, continuous-spectrum obstruction to ordinary local bifurcation, or nonlinear heat–log sharp-limit qualification. It does not supply a coupled isolated fixed point. The remaining physical work is still the independent coefficient channel, complete source reduction, reference measure and background/excess formulation, physical scales and external-field registration. [S8]

The present contribution is therefore precise: reciprocal algebra is proved, the prescribed scalar inputs pass stated finite controls, and exact-sector cochain identities are distinguished from period topology and field closure. The manuscript amendments retain that scope while preserving the previous mathematical record and the open physical obligations. [S1–S8]

## 8. Completed manuscript implementation and validation

The implementation uses **MODE B — SURGICAL UPDATE OF EXISTING .TEX**. The methods paper grows from 114 to 116 pages and retains 49 numbered references; the core companion grows from 48 to 53 pages and retains 58. The existing canonical filenames and `main.tex` entrypoints are preserved. The additions appear in methods Section 14.10 and companion Sections 12.7–12.8; the companion adds Table 6 and Figure 7. [S9]

The source audit preserves all previous nonblank scientific source lines in order, either active or as verbatim comments beside necessary amendments. It checks 82 prior methods and 55 prior companion `.tex`/`.bib` files; all 317 and 86 existing document labels retain their exact numbers, respectively, and both bibliography orders are identical. The seven submitted files are byte-identical to the uploaded archive in both packages. Supplement II, the arithmetic supplement, prior numerical assets and previous registrations remain unchanged. Exact previous main sources, PDFs and changed metadata are archived under `baseline/v10_9_before_duality_morphology/`. [S9]

Both final pdfLaTeX/Biber builds have zero unresolved references, overfull boxes, LaTeX/BibLaTeX warnings, pending reruns or compilation errors. The changed title, contents, scientific addition, table, figure and claim-ledger pages were visually inspected. A narrow methods contents-page number-box correction separates two-digit subsection numbers from their titles without changing content or numbering. Complete source packages include the bibliography, figures, included files, original submission, corrected controls and validation records. [S9]
