# V10.1 geometry verification and scope reconciliation

29 November 2026. This revision preserves the complete established manuscripts and the verified V10 numerical implementation. The supplied short V10-FINAL manuscripts are source material, not replacements for the full papers.

## Verified implementation

An independent execution reproduced all 304 numerical fields in the authoritative JSON exactly, and every saved field array matched exactly in the available runtime. The Python implementation remains byte-identical. This is a reproduction of the established results, not a new physical experiment or a new source-equilibrium solution.

| Diagnostic | Primary 33^3 grid | Fixed-parameter 65^3 comparison |
|---|---:|---:|
| Accepted solver updates | 33 | 42 |
| Final relative PDE residual | 8.5213988856e-8 | 8.4084101557e-8 |
| Minimum sampled Hessian eigenvalue | 0.7680207031 | 0.7655899872 |
| Unrenormalized mean-density defect | 3.9681236785e-7 | 4.6582182556e-11 |

The relative spatial differences are 1.2048793e-4 for the potential and 1.0470578e-2 for the determinant density. A small integral mass defect is not a bound on local density error. This is one fixed-parameter comparison, not an asymptotic error rate or a zero-regularization study.

## Mathematical scope

The accepted results comprise finite exact-form cochain identities and commuting boundary restriction; the conditional Hopf–Cole covariance/convexity and degree-one reference-mass theorem; regularized prescribed-source scalar existence and uniqueness; and the common-boundary normal variation with a specified closed material current. The sign s_U=-1 is fixed by the established convention and is unchanged.

The sequential three-dimensional calculation maps a prescribed compensated density to U and then to the convex readout. It does not solve the feedback equation that would identify the computed readout with the gravitational source. Its equal-total-mass contrast mismatch is 0.9774666393 under the declared diagnostic identification. This is a fixture-specific diagnostic, not a model-independent physical discrepancy.

Source selection, nontrivial reciprocal topology and periods, weighted reciprocal equilibrium, junction conditions, the singular-excision limit, full dimensional traction, the common nonlinear equilibrium, and held-out physical transfer remain open. The arithmetic supplement is retained unchanged; geometric verification does not close its source-derived arithmetic or continuum-identification conditions.

## Manuscript amendments

The full methods and companion papers now consistently distinguish the retained two-dimensional calculation from the verified three-dimensional prescribed-source fixture. Their gate descriptions acknowledge periodic compatibility for the stated contrast while preserving the open feedback condition. All original nonblank source lines survive in their original order, with superseded wording retained in LaTeX comments. Existing labels, numbered equations, section order, external URLs and reference numbers are preserved.

The historical Cassini estimate Q2=(3±3)e-27 s^-2 is retained with its 2014 attribution. The current comparison adds Park et al. (2026), Q2=(1.6±1.8)e-27 s^-2 at one standard deviation, using a signed residual about the selected measurement mean. Overlapping Cassini analyses are not independent likelihood factors. The newly added external-measurement record does not supply the missing global model quadrupole.

Primary sources: [Hees et al. 2014](https://doi.org/10.1103/PhysRevD.89.102002); [Park et al. 2026](https://doi.org/10.1103/r7n8-kw38); [Desmond et al. 2024](https://arxiv.org/abs/2401.04796). All existing source references are retained.

## Reproduction

Run the existing program from the package or repository root:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 tcgs_v10_complete_geometry_verification.py
```

The numerical review was performed with Python 3.12.14, NumPy 2.3.5 and Matplotlib 3.10.8. Execution scope, tolerance, final-state diagnostics and field hashes are recorded with the model output. No observational acceptance follows from the retained local quadrupole proxy or the analytic RAR-template distances.
