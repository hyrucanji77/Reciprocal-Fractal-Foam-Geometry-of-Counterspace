# Finite-volume causal-response benchmark

This directory contains the executable scalar benchmark accompanying *Conservative Discrete Source-to-Readout Maps in Four Dimensions*, V10.14. The external reference is Hiroaki Nishikawa, *On the Effects of Acausality in Finite-Volume Space-Time Discretization* (20 November 2026), [DOI](https://doi.org/10.13140/RG.2.2.36620.68483). The compiled papers distinguish the reference stencil from the finite-slab identities, boundary analysis, physical normalizations and response-block experiments developed in this edition.

## Reproduce the published calculations

From an extracted copy of this directory, using Python 3.12 and the dependencies in the accompanying file, run

```bash
python -m pip install -r requirements.txt
python causal_readout_response_control.py
```

The driver runs all experiments, independent comparisons, precision checks and plotting programs with a single BLAS thread. It writes CSV tables to `data/`, algebra and assembly checks to `results/`, and both figures to `figures/`. Running it again replaces the generated files in this directory. The benchmark runs offline. The tested interpreter was Python 3.12.16. The two JSON configuration files give the physical coefficients, mesh series, observation windows and representative control families. The scripts define the label maps, degenerate-mode suite and mathematical checks.

| Calculation | Reproducible input | Outputs |
| --- | --- | --- |
| Fourier symbol, root-count diagnostics, long-wave coefficients | `fourier_verification.py`, `fv_system.py` | `results/fourier_checks.json`, `results/fourier_root_sample.csv` |
| Literal eight- and five-neighbor fits, independent matrices and physical balances | `literal_lsq_check.py` | `results/literal_lsq.json` |
| Accuracy and endpoint errors, terminal and interior loads, source Figure 3, exact uniform responses | `experiments.py`, `examples_config.json` | `data/fv_*.csv`, `figures/refinement_response.pdf` |
| Complete weighted response and operational clock changes | `fv_response.py`, `fv_response_config.json` | `data/response_operator.csv`, `data/response_clocks.csv` |
| Targeted precision and plotting | `fv_response_precision.py`, `plot_response.py` | `data/response_precision.csv`, `figures/weighted_operator_response.pdf` |
| Explicit bounded inputs for the central-flux lower bound | `central_witness.py` | `data/central_witness.csv` |

The single spatial dimension is periodic. All time levels participate in the coupled solve. Incoming initial flux is prescribed and the final face carries the computed outflow. The physical earlier and later windows of the induced-norm experiment are [0, 1/4] and [3/4, 1]. Its weighted singular values apply to arbitrary discrete forcing densities in the later window. Concentrated unit-mass inputs and fixed unweighted source densities appear separately in the source-response tables. The time interval and box length are one in the registered units.

The complete-block and source-response studies use different grid sizes and time-step factors, specified separately for each experiment. Retain the associated norms, measurement times and physical units when comparing values. Small double-precision responses are flagged against a diagnostic scale. Targeted high-precision reconstruction checks the two complete upwind blocks below that scale. Read [CORE.md](CORE.md) for the discrete equations and independent stencils and [RESPONSE.md](RESPONSE.md) for weights, conditioning and clock coordinates.

[EXAMPLES.md](EXAMPLES.md) gives the accuracy and signed-load conventions and relates the calculated curves to the supplied paper. [CENTRAL_WITNESS.md](CENTRAL_WITNESS.md) gives the independent central-flux construction and its support and normalization checks.

## Uniform-mode limit verification in V10.15

From this directory run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python uniform_mode/uniform_verification.py` for the independent extension. [Uniform-mode reproduction details](uniform_mode/README.md) give the grids, norms, arbitrary-precision and direct-solve procedures and the output table schema. The scripts and archived outputs documented above remain the original V10.14 study.
