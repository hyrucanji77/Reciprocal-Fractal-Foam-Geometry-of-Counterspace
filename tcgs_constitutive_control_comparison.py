"""Frozen-parameter controls for the V10.1 periodic scalar/readout fixture.

Run with the unchanged V10.1 engine beside this file, or pass --engine PATH.
Outputs are supplemental and never replace the engine or its original outputs.

This is a numerical-method control, not a galaxy or Solar-System fit.  The
analytic RAR-template comparison uses the unregularized constitutive family;
the periodic PDE retains the engine's delta=1e-4 regularization.  Shell speeds
are sqrt(r * mean_shell |grad U|) diagnostics of a periodic cube, not isolated
orbital velocities.  The selector comparison is four prescribed points, not
a search for, or exclusion of, coupled fixed points.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ENGINE_NAME = "tcgs_v10_complete_geometry_verification.py"
ENGINE_SHA256 = "93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e"
STEM = "tcgs_constitutive_control_comparison"

# These values were recorded by the existing V10.1 primary run, before this
# supplemental control.  Neither is recalibrated on Newtonian or refined runs.
A_STAR = 0.13270503772713213
U_STAR = 0.1706249626380529
LENGTH = 2 * np.pi
VOLUME = LENGTH**3
G = 1.0
BETA = 0.45
DELTA = 1e-4
LAMBDA = 0.08
NU = 0.45
SIGMA = 0.40
LAMBDA_STAR_NEWTON = U_STAR * VOLUME / (4 * np.pi * G)
SHELL_EDGES = np.array([0.8, 1.2, 1.6, 2.0, 2.4, 2.8, np.pi])

# These are explicit conservative diagnostic screens, recorded in the output
# protocol, not independently preregistered. Preliminary runs were inspected.
# This finite-precision margin is a conservative screen, not a rigorous FFT
# error bound.  A positive heat sample near roundoff is not reliable evidence
# for the logarithmic readout.  No field is clipped, floored, or renormalized.
HEAT_MARGIN_EPS_MULTIPLIER = 64.0
MASS_DEFECT_LIMIT = 1e-4
REFINEMENT_RELATIVE_L2_LIMIT = 0.02
SELECTOR_POINTS = (
    ("baseline", LAMBDA, NU),
    ("matched_amplitude_high_viscosity", LAMBDA_STAR_NEWTON, 0.45),
    ("matched_amplitude_intermediate_viscosity", LAMBDA_STAR_NEWTON, 0.05),
    ("matched_amplitude_low_viscosity", LAMBDA_STAR_NEWTON, 0.02),
)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def load_engine(path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != ENGINE_SHA256:
        raise ValueError("This protocol requires the unchanged, recorded V10.1 engine.")
    spec = importlib.util.spec_from_file_location("tcgs_v10_1_engine", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module, digest


def rms(value):
    return float(np.sqrt(np.mean(np.asarray(value)**2)))


def guarded_readout(grid, u, source, lam, nu):
    """Evaluate the same formulas, retaining failure diagnostics before rejection.

    The original engine correctly raises for a nonpositive heat field or
    nonpositive sampled Hessian.  This wrapper additionally records those
    diagnostics, roundoff proximity, and unrenormalized mass before permitting
    source-error or density-extremum interpretation.  Returned private fields
    are used for refinement only; rejected fields never enter accepted tables.
    """
    phi0 = -u / U_STAR
    shift = float(phi0.max())
    exponent = (phi0-shift)/(2*nu)
    weight = np.exp(exponent)
    psi = np.fft.ifftn(np.fft.fftn(weight)*np.exp(-nu*lam*grid.k2)).real
    heat_finite = bool(np.all(np.isfinite(psi)))
    heat_min = float(psi.min()) if heat_finite else None
    heat_scale = float(np.max(np.abs(psi))) if heat_finite else None
    heat_positive = heat_finite and heat_min > 0
    heat_threshold = (float(HEAT_MARGIN_EPS_MULTIPLIER*np.finfo(float).eps*heat_scale)
                      if heat_finite else None)
    heat_margin_passed = bool(heat_positive and heat_min > heat_threshold)
    report = {
        "lambda": float(lam), "nu": float(nu), "U_star_frozen": U_STAR,
        "input_exponent_min": float(exponent.min()),
        "input_exponential_underflow_count": int(np.count_nonzero(weight == 0)),
        "heat_finite": heat_finite, "heat_strictly_positive": heat_positive,
        "heat_min": heat_min, "heat_max_abs": heat_scale,
        "heat_min_to_max_abs": heat_min/heat_scale if heat_positive else None,
        "heat_roundoff_screen_threshold": heat_threshold,
        "heat_roundoff_screen_passed": heat_margin_passed,
        "heat_floor_applied": False, "density_renormalized": False,
        "hessian_eigenvalue_min": None, "sampled_hessian_positive": False,
        "density_mean_unrenormalized": None, "mass_defect_unrenormalized": None,
        "mass_screen_passed": False, "single_grid_screens_passed": False,
        "accepted_metrics": None, "rejection_reasons": [],
    }
    if not heat_positive:
        report["rejection_reasons"].append("nonfinite or nonpositive heat field; logarithm not taken")
        return report, None
    # A positive but marginal heat field is evaluated only to expose further
    # failure diagnostics.  Its feedback norm and density extrema stay withheld.
    phi = shift+2*nu*np.log(psi)
    pk = np.fft.fftn(phi)
    h = np.empty(u.shape+(3, 3))
    for i in range(3):
        for j in range(i, 3):
            h[..., i, j] = h[..., j, i] = ((1.0 if i == j else 0.0)
                - lam*np.fft.ifftn(grid.k[i]*grid.k[j]*pk).real)
    eig_min = float(np.linalg.eigvalsh(h).min())
    rho = np.linalg.det(h)
    rho_finite = bool(np.all(np.isfinite(rho)))
    mean_rho = float(rho.mean()) if rho_finite else None
    mass_defect = abs(mean_rho-1) if rho_finite else None
    hessian_positive = np.isfinite(eig_min) and eig_min > 0
    mass_passed = rho_finite and mass_defect <= MASS_DEFECT_LIMIT
    report.update({
        "hessian_eigenvalue_min": eig_min,
        "sampled_hessian_positive": bool(hessian_positive),
        "density_mean_unrenormalized": mean_rho,
        "mass_defect_unrenormalized": mass_defect,
        "mass_screen_passed": bool(mass_passed),
    })
    if not heat_margin_passed:
        report["rejection_reasons"].append("positive heat minimum is too close to floating-point roundoff")
    if not hessian_positive:
        report["rejection_reasons"].append("sampled Hessian is not positive definite")
    if not mass_passed:
        report["rejection_reasons"].append("unrenormalized mass defect exceeds the declared screen")
    passed = heat_margin_passed and hessian_positive and mass_passed
    report["single_grid_screens_passed"] = bool(passed)
    if passed:
        center_phase = np.exp(1j*np.pi*sum(grid.k))
        center_h = np.eye(3)
        for i in range(3):
            for j in range(3):
                center_h[i, j] -= lam*float(np.sum(grid.k[i]*grid.k[j]*pk*center_phase).real/u.size)
        report["accepted_metrics"] = {
            "density_min": float(rho.min()), "density_max_sampled": float(rho.max()),
            "center_density_from_potential_fourier_interpolant": float(np.linalg.det(center_h)),
            **feedback_decomposition(rho, source),
        }
    return report, {"rho_shadow": rho, "Phi": phi, "psi": psi, "hessian": h}


def feedback_decomposition(rho, source):
    # Removing the mean here defines the compatible-source comparison.  The
    # readout density itself is kept unchanged, and its mass defect is separate.
    contrast = (rho-rho.mean()) / VOLUME
    source_norm = rms(source)
    contrast_norm = rms(contrast)
    amplitude = contrast_norm/source_norm
    correlation = float(np.mean(contrast*source)/(contrast_norm*source_norm))
    correlation = float(np.clip(correlation, -1.0, 1.0))  # roundoff only
    scale = max(0.0, correlation/amplitude)
    feedback_error = rms(contrast-source)/source_norm
    shape_error = rms(scale*contrast-source)/source_norm
    identity_error = abs(feedback_error**2-(1+amplitude**2-2*amplitude*correlation))
    shape_identity_error = abs(shape_error**2-(1-max(correlation, 0.0)**2))
    return {
        "feedback_error_projected": feedback_error,
        "feedback_error_unprojected": rms((rho-1)/VOLUME-source)/source_norm,
        "readout_to_source_l2_amplitude": amplitude,
        "source_readout_correlation": correlation,
        "best_nonnegative_rescaling": scale,
        "best_rescaled_shape_residual": shape_error,
        "feedback_decomposition_identity_error": identity_error,
        "shape_decomposition_identity_error": shape_identity_error,
        "rescaling_applied_to_model": False,
        "mean_projection_applied_to_density": False,
    }


def constitutive_diagnostics(grid, radius, source, u_aqual, u_newton, rho_aqual, rho_newton):
    ga = grid.grad(u_aqual)
    gn = grid.grad(u_newton)
    ma = np.sqrt(sum(v*v for v in ga))
    mn = np.sqrt(sum(v*v for v in gn))
    difference_squared = sum((a-b)**2 for a, b in zip(ga, gn))
    low_y = ma/A_STAR < 1
    core = radius < 2*SIGMA
    exterior = ~core
    spherical_exterior = exterior & (radius < np.pi)
    squared_source = source**2
    feedback_residual_a = (rho_aqual-rho_aqual.mean())/VOLUME-source
    total_source_power = float(squared_source.sum())

    def vector_relative(mask):
        return float(np.sqrt(np.sum(difference_squared[mask])/np.sum(mn[mask]**2)))

    shell_rows = []
    for lo, hi in zip(SHELL_EDGES[:-1], SHELL_EDGES[1:]):
        mask = (radius >= lo) & (radius < hi)
        mean_radius = float(radius[mask].mean())
        a = float(ma[mask].mean())
        n = float(mn[mask].mean())
        shell_rows.append({
            "r_lower": float(lo), "r_upper": float(hi), "sample_count": int(mask.sum()),
            "r_sample_mean": mean_radius,
            "gradient_magnitude_aqual_mean": a,
            "gradient_magnitude_newtonian_mean": n,
            "gradient_magnitude_mean_ratio": a/n,
            "periodic_equivalent_speed_aqual": float(np.sqrt(mean_radius*a)),
            "periodic_equivalent_speed_newtonian": float(np.sqrt(mean_radius*n)),
            "periodic_equivalent_speed_ratio": float(np.sqrt(a/n)),
            "density_aqual_mean": float(rho_aqual[mask].mean()),
            "density_newtonian_mean": float(rho_newton[mask].mean()),
        })
    return {
        "scope": "Periodic cube diagnostics; gradient magnitude and sqrt(r times shell-mean gradient magnitude) are not isolated spherical orbital predictions.",
        "exterior_definition": "minimum-image radius r >= 2 sigma_b = 0.8",
        "core_source_l2_fraction_r_lt_2sigma": float(squared_source[core].sum()/total_source_power),
        "exterior_source_l2_fraction_r_ge_2sigma": float(squared_source[exterior].sum()/total_source_power),
        "low_y_volume_fraction_aqual": float(low_y.mean()),
        "low_y_source_l2_fraction_aqual": float(squared_source[low_y].sum()/total_source_power),
        "low_y_volume_fraction_newtonian": float((mn/A_STAR < 1).mean()),
        "source_l2_fraction_y_ge_1_aqual": float(squared_source[~low_y].sum()/total_source_power),
        "feedback_error_squared_fraction_core_aqual": float(np.sum(feedback_residual_a[core]**2)/np.sum(feedback_residual_a**2)),
        "exterior_volume_fraction": float(exterior.mean()),
        "relative_vector_gradient_difference_all": vector_relative(np.ones_like(core)),
        "relative_vector_gradient_difference_exterior": vector_relative(exterior),
        "relative_vector_gradient_difference_spherical_exterior": vector_relative(spherical_exterior),
        "density_min_aqual": float(rho_aqual.min()),
        "density_min_newtonian": float(rho_newton.min()),
        "density_min_aqual_minus_newtonian": float(rho_aqual.min()-rho_newton.min()),
        "exterior_density_difference_rms": rms((rho_aqual-rho_newton)[exterior]),
        "exterior_density_difference_max_abs": float(np.max(np.abs((rho_aqual-rho_newton)[exterior]))),
        "exterior_density_min_aqual": float(rho_aqual[exterior].min()),
        "exterior_density_min_newtonian": float(rho_newton[exterior].min()),
        "shells": shell_rows,
    }


def beta_template_scan(engine):
    x = np.geomspace(1e-2, 1e2, 200)
    reference = 1/(-np.expm1(-np.sqrt(x)))
    requested = np.array([0., .05, .1, .2, .45, 1.])
    betas = np.unique(np.concatenate((np.linspace(0, 1, 101), requested)))
    distances = []
    ratios = []
    nus = []
    max_engine_difference = 0.0
    for beta in betas:
        low = np.zeros_like(x)
        high = 3*np.maximum(x, np.sqrt(x))+1
        for _ in range(80):
            middle = (low+high)/2
            product = middle*(-np.expm1(-middle-beta*middle**3))
            low = np.where(product < x, middle, low)
            high = np.where(product < x, high, middle)
        nu = (low+high)/(2*x)
        nus.append(nu)
        log_ratio = np.log10(nu/reference)
        ratios.append(log_ratio)
        distances.append(rms(log_ratio))
        if np.any(requested == beta):
            original = engine.invert_mu_to_nu(x, lambda y: engine.mu_foam_wall(y, float(beta)))
            max_engine_difference = max(max_engine_difference, float(np.max(np.abs(original-nu))))
    distances = np.array(distances)
    nus = np.array(nus)
    requested_rows = []
    for beta in requested:
        index = int(np.flatnonzero(betas == beta)[0])
        requested_rows.append({"beta": float(beta), "rar_template_rms_dex": float(distances[index]),
                               "rar_template_max_abs_dex": float(np.max(np.abs(ratios[index])))})
    simple = engine.invert_mu_to_nu(x, lambda y: engine.mu_n(y, 1.))
    return {
        "scope": "Analytic unregularized curves only; equal log-grid weights, fixed acceleration scale, no observed RAR data, fitted nuisance parameters, likelihood, Cassini calculation, or legacy Q2 proxy.",
        "x_range": [1e-2, 1e2], "x_count": 200,
        "weighting": "equal weights on a logarithmic grid",
        "delta_regularization_included": False,
        "reference": "nu_RAR(x)=1/[1-exp(-sqrt(x))]",
        "candidate": "mu_beta(y)=1-exp(-y-beta*y^3); solve y mu_beta(y)=x",
        "requested_rows": requested_rows,
        "simple_mu_rms_dex": rms(np.log10(simple/reference)),
        "check_beta_range": [0., 1.], "check_beta_count": len(betas),
        "minimum_adjacent_rms_increase": float(np.min(np.diff(distances))),
        "all_sampled_rms_increases_positive": bool(np.all(np.diff(distances) > 0)),
        "max_nu_increase_with_beta_roundoff_check": float(np.max(np.diff(nus, axis=0))),
        "max_log_nu_over_reference": float(np.max(ratios)),
        "maximum_absolute_difference_from_engine_six_rows": max_engine_difference,
        "monotonicity_proof": (
            "Let t=sqrt(x)>0. y_R=t^2/(1-exp(-t))>t, so "
            "mu_0(y_R)>1-exp(-t)=x/y_R. Strict increase of y mu_0(y) "
            "implies y_0<y_R. Moreover d y_beta/d beta="
            "-y_beta^4 exp(-y_beta-beta*y_beta^3)/(mu_beta+y_beta mu_beta_prime)<0. "
            "Thus log10(nu_beta/nu_R)<0 strictly decreases with beta>=0, "
            "and every positive-weight fixed-scale RMS distance strictly increases. "
            "Beta=0 is the exact best member for this fixed analytic template. "
            "This theorem does not order physical external-field Q2 predictions."
        ),
        "dense_check": [{"beta": float(b), "rar_template_rms_dex": float(d)}
                        for b, d in zip(betas, distances)],
    }


def make_figure(results, output_dir):
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), constrained_layout=True)
    colors = {33: "#7b8da5", 65: "#174b72"}
    for case in results["constitutive_controls"]:
        n = case["N"]
        rows = case["constitutive_sensitivity"]["shells"]
        radii = [r["r_sample_mean"] for r in rows]
        axes[0].plot(radii, [r["periodic_equivalent_speed_ratio"] for r in rows],
                     "o-", label=f"N={n}", color=colors[n], ms=4)
    axes[0].axhline(1, color="0.6", lw=1)
    axes[0].set(xlabel="Minimum-image shell radius r", ylabel="Periodic equivalent-speed ratio",
                title=r"$\sqrt{\langle |\nabla U_\beta|\rangle/\langle |\nabla U_N|\rangle}$; $r\geq 2\sigma_b$")
    axes[0].legend(frameon=False)
    fine = results["constitutive_controls"][-1]
    rows = fine["constitutive_sensitivity"]["shells"]
    radii = [r["r_sample_mean"] for r in rows]
    axes[1].plot(radii, [r["density_aqual_mean"] for r in rows], "o-", color="#b44d3d", label=r"$\beta=0.45$, $\delta=10^{-4}$")
    axes[1].plot(radii, [r["density_newtonian_mean"] for r in rows], "s--", color="#174b72", label=r"Newtonian $\mu=1$")
    axes[1].axhline(1, color="0.6", lw=1)
    axes[1].set(xlabel="Minimum-image shell radius r", ylabel="Mean unrenormalized readout density",
                title="Exterior readout differs (N=65)")
    axes[1].legend(frameon=False, fontsize=9)
    scan = results["beta_template_scan"]
    axes[2].plot([r["beta"] for r in scan["dense_check"]], [r["rar_template_rms_dex"] for r in scan["dense_check"]], color="#b44d3d")
    axes[2].scatter([r["beta"] for r in scan["requested_rows"]], [r["rar_template_rms_dex"] for r in scan["requested_rows"]], color="#b44d3d", s=20)
    axes[2].axhline(scan["simple_mu_rms_dex"], color="#174b72", ls="--", label=r"Simple $\mu$ reference")
    axes[2].set(xlabel=r"$\beta$", ylabel="Fixed-template RMS distance (dex)",
                title="Analytic curves; no observational fit")
    axes[2].legend(frameon=False, fontsize=9)
    fig.suptitle("Frozen-parameter constitutive controls in a periodic cube", fontsize=14)
    fig.savefig(output_dir/f"{STEM}.png", dpi=190)
    fig.savefig(output_dir/f"{STEM}.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", type=Path, default=Path(__file__).with_name(ENGINE_NAME))
    parser.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    engine, engine_digest = load_engine(args.engine.resolve())
    start = time.perf_counter()
    protocol = {
        "protocol": "V10.2 supplemental frozen-parameter constitutive controls",
        "engine_filename": ENGINE_NAME, "engine_sha256": engine_digest,
        "source": "The same mean-zero sigma_b=0.4 Gaussian in the 2*pi periodic cube on odd grids.",
        "N_values": [33, 65], "G": G, "length": float(LENGTH), "volume": float(VOLUME),
        "source_sigma_b": SIGMA, "a_star_frozen": A_STAR, "U_star_frozen": U_STAR,
        "freeze_provenance": "Recorded V10.1 N=33 AQUAL run before these controls; neither value is refitted to control or refinement runs.",
        "beta": BETA, "delta": DELTA, "lambda": LAMBDA, "nu": NU,
        "lambda_star_constant_mu1_small_lambda_linearization": float(LAMBDA_STAR_NEWTON),
        "shell_edges": SHELL_EDGES.tolist(), "exterior_r_lower": 2*SIGMA,
        "heat_margin_eps_multiplier": HEAT_MARGIN_EPS_MULTIPLIER,
        "mass_defect_screen": MASS_DEFECT_LIMIT,
        "two_grid_relative_density_l2_screen": REFINEMENT_RELATIVE_L2_LIMIT,
        "screen_scope": "Finite numerical screens only; no proof of continuum convergence or convexity between samples.",
        "screen_registration_status": "Explicit conservative numerical screening conventions; preliminary runs were inspected, and these screens were not independently preregistered.",
        "selector_points": [{"id": name, "lambda": float(lam), "nu": nu}
                            for name, lam, nu in SELECTOR_POINTS],
        "no_parameter_search": True, "no_observational_fit": True,
        "no_viscosity_removal_claim": True, "no_fixed_point_impossibility_claim": True,
    }
    write_json(output_dir/f"{STEM}_protocol.json", protocol)
    results = {
        "protocol": protocol,
        "scope": "Supplemental tests of the scalar-to-readout pipeline. The prescribed source is not solved self-consistently. No physical boundary realization or observational gate is closed.",
        "constitutive_controls": [], "newtonian_selector_controls": [],
    }
    private_fields = {}
    verification = []
    for n in (33, 65):
        print(f"Computing frozen-parameter N={n} controls", flush=True)
        grid = engine.PeriodicGrid(n)
        radius, raw, source = engine.source_fixture(grid)
        rhs = 4*np.pi*G*source
        u_newton, solver_n = engine.solve_periodic(grid, rhs, A_STAR, constant_mu=1., tolerance=1e-10)
        u_aqual, solver_a = engine.solve_periodic(grid, rhs, A_STAR, beta=BETA, delta=DELTA, tolerance=1e-7)
        if not (solver_n["converged"] and solver_a["converged"]):
            raise ArithmeticError("A scalar control did not meet its recorded residual tolerance.")
        if n == 33:
            g_newton_max = float(np.sqrt(sum(v*v for v in grid.grad(u_newton))).max())
            verification.append({"name": "frozen_a_star_reproduces_original_rule", "absolute_error": abs(g_newton_max/10-A_STAR)})
            verification.append({"name": "frozen_U_star_reproduces_original_rule", "absolute_error": abs(float(np.std(u_aqual))-U_STAR)})
        control = {"N": n, "dx": float(grid.dx), "source_mean": float(source.mean()),
                   "raw_source_integral": float(raw.mean()*VOLUME),
                   "newtonian_solver": solver_n, "aqual_solver": solver_a}
        ra, fa = guarded_readout(grid, u_aqual, source, LAMBDA, NU)
        rn, fn = guarded_readout(grid, u_newton, source, LAMBDA, NU)
        if not (ra["single_grid_screens_passed"] and rn["single_grid_screens_passed"]):
            raise ArithmeticError("A baseline constitutive control failed a declared numerical screen.")
        original_report, original_fields = engine.convex_readout(grid, u_aqual, lam=LAMBDA, nu=NU, ustar=U_STAR)
        verification.append({"name": f"guarded_wrapper_matches_engine_N{n}",
                             "maximum_absolute_density_difference": float(np.max(np.abs(fa["rho_shadow"]-original_fields["rho_shadow"])))})
        control["aqual_readout"] = ra
        control["newtonian_readout"] = rn
        control["constitutive_sensitivity"] = constitutive_diagnostics(
            grid, radius, source, u_aqual, u_newton, fa["rho_shadow"], fn["rho_shadow"])
        results["constitutive_controls"].append(control)
        private_fields[("aqual", n)] = fa
        for name, lam, nu in SELECTOR_POINTS:
            report, fields = (rn, fn) if name == "baseline" else guarded_readout(grid, u_newton, source, lam, nu)
            selector_record = {"id": name, "N": n, **report}
            results["newtonian_selector_controls"].append(selector_record)
            if name == "baseline":
                # Share this record so subsequent refinement status and any
                # demotion of metrics apply consistently in both report views.
                control["newtonian_readout"] = selector_record
            private_fields[(name, n)] = fields
        print(f"N={n}: AQUAL e_fb={ra['accepted_metrics']['feedback_error_projected']:.10f}; Newtonian e_fb={rn['accepted_metrics']['feedback_error_projected']:.10f}", flush=True)
    refinement_rows = []
    for name in ("aqual", *(p[0] for p in SELECTOR_POINTS)):
        coarse = private_fields[(name, 33)]
        fine = private_fields[(name, 65)]
        row = {"id": name, "N_coarse": 33, "N_fine": 65,
               "comparison": "Fourier interpolate the coarse unrenormalized density to the fine grid; divide the L2 difference by the fine density L2 norm.",
               "relative_density_l2_difference": None, "both_grid_screens_passed": False,
               "two_grid_density_screen_passed": False}
        if name == "aqual":
            records = [r["aqual_readout"] for r in results["constitutive_controls"]]
        else:
            records = [r for r in results["newtonian_selector_controls"] if r["id"] == name]
        row["both_grid_screens_passed"] = bool(all(r["single_grid_screens_passed"] for r in records))
        if coarse is not None and fine is not None and row["both_grid_screens_passed"]:
            difference = engine.fourier_interpolate_odd(coarse["rho_shadow"], 65)-fine["rho_shadow"]
            error = rms(difference)/rms(fine["rho_shadow"])
            row["relative_density_l2_difference"] = error
            row["two_grid_density_screen_passed"] = bool(error <= REFINEMENT_RELATIVE_L2_LIMIT)
            row["fine_minus_coarse_feedback_error"] = float(records[1]["accepted_metrics"]["feedback_error_projected"]-records[0]["accepted_metrics"]["feedback_error_projected"])
            row["center_density_relative_change"] = abs(
                records[0]["accepted_metrics"]["center_density_from_potential_fourier_interpolant"]/
                records[1]["accepted_metrics"]["center_density_from_potential_fourier_interpolant"]-1)
        row["status"] = ("passes_declared_two_grid_numerical_screens" if row["two_grid_density_screen_passed"]
                         else "unresolved_or_rejected; no reliable continuum readout claim")
        for record in records:
            record["two_grid_density_screen_passed"] = row["two_grid_density_screen_passed"]
            record["numerical_status"] = row["status"]
            # Values from an admissible individual grid remain explicit sample
            # diagnostics, never promoted to an accepted refinement result.
            if not row["two_grid_density_screen_passed"] and record["accepted_metrics"] is not None:
                record["single_grid_metrics_only"] = record.pop("accepted_metrics")
                record["accepted_metrics"] = None
        refinement_rows.append(row)
    results["refinement_diagnostics"] = refinement_rows
    results["beta_template_scan"] = beta_template_scan(engine)
    for control in results["constitutive_controls"]:
        for law in ("aqual_readout", "newtonian_readout"):
            metrics = control[law]["accepted_metrics"]
            verification.extend([
                {"name": f"feedback_identity_{law}_N{control['N']}", "absolute_error": metrics["feedback_decomposition_identity_error"]},
                {"name": f"shape_identity_{law}_N{control['N']}", "absolute_error": metrics["shape_decomposition_identity_error"]},
            ])
    for check in verification:
        key = "absolute_error" if "absolute_error" in check else "maximum_absolute_density_difference"
        check["passed"] = bool(check[key] < 1e-11)
    verification.append({"name": "template_scan_matches_original_engine", "passed": results["beta_template_scan"]["maximum_absolute_difference_from_engine_six_rows"] < 1e-11})
    verification.append({"name": "analytic_template_monotonicity_numeric_check", "passed": results["beta_template_scan"]["all_sampled_rms_increases_positive"]})
    verification.append({"name": "engine_unchanged_after_execution", "passed": hashlib.sha256(args.engine.read_bytes()).hexdigest() == engine_digest})
    results["verification"] = {"all_checks_passed": all(c["passed"] for c in verification), "checks": verification}
    results["environment"] = {"python": sys.version, "numpy": np.__version__, "matplotlib": matplotlib.__version__,
                              "platform": platform.platform(), "elapsed_seconds": time.perf_counter()-start,
                              "supplement_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    if not results["verification"]["all_checks_passed"]:
        raise ArithmeticError("A meaningful supplement verification failed; see diagnostics.")
    write_json(output_dir/f"{STEM}_results.json", results)
    make_figure(results, output_dir)
    print(json.dumps({"output": str(output_dir), "verification_passed": True,
                      "elapsed_seconds": results["environment"]["elapsed_seconds"]}), flush=True)


if __name__ == "__main__":
    main()
