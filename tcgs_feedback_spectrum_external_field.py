"""V10.3 spectral, external-field tangent, and affine-readout controls.

This supplements the unchanged V10 engine. It does not solve a nonlinear
feedback branch, an isolated-source problem, or a physical Cassini quadrupole.
The primary periodic control maps the source-relative perturbation u, while
the constitutive flux retains the full background gradient p_e + grad(u).
An independent Gaussian-quadrature control on the universal cover checks the
distinct total-affine Hopf--Cole map and its nontrivial spatial translation.

Run beside tcgs_v10_complete_geometry_verification.py, or pass --engine PATH.
All outputs use a new prefix; prior engines and results are never overwritten.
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
from numpy.polynomial.hermite import hermgauss
from scipy.special import lambertw
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STEM = "tcgs_feedback_spectrum_external_field"
ENGINE_NAME = "tcgs_v10_complete_geometry_verification.py"
ENGINE_SHA256 = "93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e"
A_STAR = 0.13270503772713213
U_STAR = 0.1706249626380529
LENGTH = 2*np.pi
VOLUME = LENGTH**3
G = 1.0
BETA = 0.45
DELTA = 1e-4
LAMBDA_STAR_NEWTON = U_STAR*VOLUME/(4*np.pi*G)
N = 33
Y_EXTERNAL = 1.8
# U_e = p_e.x; gravitational attraction follows +grad(U) in this manuscript.
# This vector is a declared potential gradient, not an observed Galactic field.
P_EXTERNAL = np.array([0.0, 0.0, -A_STAR*Y_EXTERNAL])
B_TILT = -P_EXTERNAL/U_STAR
LAMBDA_CONTROL = 0.4
NU_CONTROL = 0.2
EPSILONS = (1e-3, 5e-4, 2.5e-4)
MODES = ((1, 0, 0), (0, 0, 1), (1, 0, 1), (2, 0, 0))


def write_json(path, value):
    def native_scalar(item):
        if isinstance(item, np.generic):
            return item.item()
        raise TypeError(f"Unsupported JSON value: {type(item).__name__}")
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=native_scalar)+"\n")


def rms(values):
    return float(np.sqrt(np.mean(np.asarray(values)**2)))


def relative_error(actual, expected):
    return rms(actual-expected)/rms(expected)


def load_engine(path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != ENGINE_SHA256:
        raise ValueError("This control requires the recorded, unchanged V10 engine.")
    spec = importlib.util.spec_from_file_location("tcgs_v10_unchanged", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module, digest


def mu_and_derivative(y, delta=DELTA):
    y = np.asarray(y)
    exponential = np.exp(-y-BETA*y**3)
    mu = delta+(1-delta)*(-np.expm1(-y-BETA*y**3))
    derivative = (1-delta)*(1+3*BETA*y*y)*exponential
    return mu, derivative


def gain(lam, nu, q, lam_star):
    return lam/lam_star*np.exp(-nu*lam*q)


def roots(lam_star, nu, q):
    z = nu*q*lam_star
    critical = 1/np.e
    if z > critical*(1+8*np.finfo(float).eps):
        return {"z": float(z), "status": "no_real_unit_gain_selector", "roots": []}
    if abs(z-critical) <= 8*np.finfo(float).eps:
        value = 1/(nu*q)
        return {"z": float(z), "status": "double_tangency", "roots": [float(value)]}
    values = [-float(lambertw(-z, branch).real)/(nu*q) for branch in (0, -1)]
    return {"z": float(z), "status": "two_real_selectors", "roots": values}


def spectral_controls(checks):
    lam_star = LAMBDA_STAR_NEWTON
    threshold_q1 = 1/(np.e*lam_star)
    records = []
    for nu, q in ((.02, 1), (.02, 2), (.02, 4), (.02, 5), (.02, 6), (.45, 1),
                  (threshold_q1, 1)):
        row = {"nu": nu, "squared_wave_number": q,
               "nu_critical": threshold_q1/q,
               "maximum_gain": 1/(np.e*nu*q*lam_star),
               **roots(lam_star, nu, q)}
        row["gain_at_roots"] = [float(gain(lam, nu, q, lam_star)) for lam in row["roots"]]
        row["maximum_root_residual"] = max((abs(v-1) for v in row["gain_at_roots"]), default=0.0)
        records.append(row)
    error = max(r["maximum_root_residual"] for r in records)
    checks.append({"name": "Lambert_W_unit_gain_roots", "maximum_absolute_error": error, "passed": error < 2e-13})
    tangency = records[-1]
    checks.append({"name": "critical_double_tangency", "passed": tangency["status"] == "double_tangency" and abs(tangency["roots"][0]/lam_star-np.e) < 1e-13})
    absent = [r for r in records if r["status"] == "no_real_unit_gain_selector"]
    checks.append({"name": "inadmissible_spectral_parameters", "passed": all(r["maximum_gain"] < 1 for r in absent) and len(absent) == 2})
    ordered = [r["roots"][0] for r in records[:4]]
    checks.append({"name": "lower_root_increases_with_q_at_fixed_nu", "passed": bool(np.all(np.diff(ordered) > 0))})

    # The lower-root series is a fixed-mode, small-z expansion.
    expansion = []
    for z in (1e-2, 5e-3, 2.5e-3):
        exact = -float(lambertw(-z, 0).real)/z
        cubic = 1+z+1.5*z*z+(8/3)*z**3
        expansion.append({"z": z, "lower_root_over_lambda_star": exact,
                          "cubic_series": cubic, "absolute_remainder": abs(exact-cubic),
                          "remainder_over_z4": abs(exact-cubic)/z**4})
    checks.append({"name": "lower_root_small_z_expansion", "passed": all(5 < r["remainder_over_z4"] < 5.5 for r in expansion)})

    # Fixed modes approach the identity heat multiplier, but the whole
    # unbounded nonzero Fourier spectrum does not converge in operator norm.
    nonuniform_limit = []
    for nu in (1e-2, 1e-3, 1e-4):
        m_fixed = float(gain(lam_star, nu, 1, lam_star))
        n_high = int(np.ceil(1/np.sqrt(nu*lam_star)))
        m_moving = float(gain(lam_star, nu, n_high*n_high, lam_star))
        nonuniform_limit.append({"nu": nu, "fixed_k1_gain": m_fixed,
                                "moving_integer_mode": [n_high, 0, 0],
                                "moving_mode_gain": m_moving})
    checks.append({"name": "small_nu_limit_is_not_uniform_over_modes", "passed":
                   bool(np.all(np.diff([r["fixed_k1_gain"] for r in nonuniform_limit]) > 0))
                   and all(r["moving_mode_gain"] <= 1/np.e+1e-14 for r in nonuniform_limit)})
    return {
        "scope": "Linear unit-gain selectors of a constant-permeability periodic comparison. Spectral neutrality is not a proved nonlinear branch or physical temporal instability.",
        "lambda_star_newtonian": lam_star,
        "nu_critical_q1_newtonian": threshold_q1,
        "fundamental_q1_real_mode_multiplicity_on_cubic_torus": 6,
        "heuristic_source_width_sigma": .4,
        "heuristic_wave_number_1_over_sigma": 2.5,
        "heuristic_nu_bound_at_q6_25_newtonian": threshold_q1/6.25,
        "heuristic_bound_scope": "A Newtonian spectral-amplification condition only, not an actual AQUAL threshold or a sufficient grid-resolution prescription; 2.5 is a bandwidth heuristic, not an exact lattice wavevector magnitude.",
        "regularized_zero_field_lambda_star": DELTA*lam_star,
        "regularized_zero_field_nu_critical_q1": threshold_q1/DELTA,
        "zero_field_scope": "At fixed delta>0 the homogeneous tangent is uniformly elliptic; its singular degeneration concerns delta->0, not this fixed-delta linearization.",
        "root_records": records, "lower_root_expansion": expansion,
        "nonuniform_small_nu_limit": nonuniform_limit,
        "source_scale_inferred_from_box": False,
        "physical_time_instability_claimed": False,
        "nonlinear_feedback_branch_solved": False,
    }


def nonlinear_operator(grid, u, engine):
    gradient = tuple(v+b for v, b in zip(grid.grad(u), P_EXTERNAL))
    magnitude = np.sqrt(sum(v*v for v in gradient))
    mu = engine.permeability(magnitude/A_STAR, BETA, DELTA)
    return -grid.div(tuple(mu*v for v in gradient))


def shift_periodic(grid, values, displacement):
    phase = np.exp(1j*sum(k*a for k, a in zip(grid.k, displacement)))
    return np.fft.ifftn(np.fft.fftn(values)*phase).real


def external_field_controls(engine, grid, checks):
    mu, derivative = map(float, mu_and_derivative(Y_EXTERNAL))
    direction = P_EXTERNAL/np.linalg.norm(P_EXTERNAL)
    tangent = mu*np.eye(3)+Y_EXTERNAL*derivative*np.outer(direction, direction)
    displacement = LAMBDA_CONTROL*B_TILT
    records = []
    for mode_tuple in MODES:
        k = np.array(mode_tuple, dtype=float)
        q = float(k@k)
        phase0 = sum(v*x for v, x in zip(k, grid.xyz))
        u = np.cos(phase0)
        symbol = float(k@tangent@k)
        j_exact = symbol*u
        source_tangent = j_exact/(4*np.pi*G)
        lam_star_direction = LAMBDA_STAR_NEWTON*symbol/q
        expected_gain = float(gain(LAMBDA_CONTROL, NU_CONTROL, q, lam_star_direction))
        expected_phase = float(k@displacement)
        d_exact = expected_gain*source_tangent
        trials = []
        for eps in EPSILONS:
            plus = nonlinear_operator(grid, eps*u, engine)
            minus = nonlinear_operator(grid, -eps*u, engine)
            j_fd = (plus-minus)/(2*eps)
            report_plus, field_plus = engine.convex_readout(grid, eps*u, LAMBDA_CONTROL, NU_CONTROL, U_STAR)
            report_minus, field_minus = engine.convex_readout(grid, -eps*u, LAMBDA_CONTROL, NU_CONTROL, U_STAR)
            d_fd = (field_plus["rho_shadow"]-field_minus["rho_shadow"])/(2*eps*VOLUME)
            moved = shift_periodic(grid, d_fd, displacement)
            source_hat = np.fft.fftn(source_tangent)[mode_tuple]
            response = np.fft.fftn(d_fd)[mode_tuple]/source_hat
            response_moved = np.fft.fftn(moved)[mode_tuple]/source_hat
            complex_expected = expected_gain*np.exp(1j*expected_phase)
            trials.append({
                "epsilon": eps,
                "relative_flux_tangent_error": relative_error(j_fd, j_exact),
                "relative_readout_tangent_error": relative_error(d_fd, d_exact),
                "residual_map_measured_gain_real": float(response.real),
                "residual_map_measured_gain_imag": float(response.imag),
                "relative_residual_mode_gain_error": float(abs(response-expected_gain)/expected_gain),
                "total_affine_map_measured_gain_real": float(response_moved.real),
                "total_affine_map_measured_gain_imag": float(response_moved.imag),
                "relative_total_affine_mode_gain_error": float(abs(response_moved-complex_expected)/expected_gain),
                "minimum_heat_both_signs": min(report_plus["heat_min"], report_minus["heat_min"]),
                "minimum_hessian_both_signs": min(report_plus["hessian_eigenvalue_min"], report_minus["hessian_eigenvalue_min"]),
            })
        for kind in ["flux", "readout"]:
            errors = [r[f"relative_{kind}_tangent_error"] for r in trials]
            orders = [float(np.log2(a/b)) for a, b in zip(errors[:-1], errors[1:])]
            checks.append({"name": f"{kind}_tangent_mode_{mode_tuple}",
                           "finest_relative_error": errors[-1], "central_difference_orders": orders,
                           "passed": errors[-1] < 2e-5 and all(1.75 < order < 2.25 for order in orders)})
        checks.append({"name": f"affine_phase_mode_{mode_tuple}",
                       "relative_complex_gain_error": trials[-1]["relative_total_affine_mode_gain_error"],
                       "passed": trials[-1]["relative_total_affine_mode_gain_error"] < 2e-5})
        records.append({"mode": list(mode_tuple), "squared_wave_number": q,
                        "cosine_squared_to_external_gradient": float((k@direction)**2/q),
                        "anisotropic_operator_symbol": symbol,
                        "lambda_star_direction": lam_star_direction,
                        "nu_critical_for_this_mode": 1/(np.e*q*lam_star_direction),
                        "expected_residual_gain": expected_gain,
                        "expected_affine_phase_radians": expected_phase,
                        "expected_total_affine_gain_real": float(expected_gain*np.cos(expected_phase)),
                        "expected_total_affine_gain_imag": float(expected_gain*np.sin(expected_phase)),
                        "trials": trials})
    checks.append({"name": "perpendicular_vs_parallel_same_wave_number", "passed":
                   records[0]["lambda_star_direction"] < records[1]["lambda_star_direction"]
                   and records[0]["expected_residual_gain"] > records[1]["expected_residual_gain"]})
    # Explicitly distinguish the intermediate deep regime from the floor-dominated limit.
    deep_rows = []
    for y in (1e-8, 1e-6, 1e-4, 1e-3, 1e-2, .1, Y_EXTERNAL):
        mu_y, dmu_y = map(float, mu_and_derivative(y))
        mu0, dmu0 = map(float, mu_and_derivative(y, delta=0.0))
        deep_rows.append({"y": y, "delta_over_y": DELTA/y,
                          "mu_regularized": mu_y,
                          "anisotropy_ratio_regularized": 1+y*dmu_y/mu_y,
                          "anisotropy_ratio_unregularized": 1+y*dmu0/mu0})
    checks.append({"name": "regularization_floor_and_intermediate_anisotropy", "passed":
                   abs(deep_rows[0]["anisotropy_ratio_regularized"]-1) < 2e-4
                   and 1.98 < deep_rows[4]["anisotropy_ratio_regularized"] < 2
                   and abs(deep_rows[0]["anisotropy_ratio_unregularized"]-2) < 1e-7})
    return {"scope": "Manufactured operator/readout derivatives about one nonzero constant potential gradient; no physical external field or nonlinear feedback solution inferred.",
            "N": grid.n, "external_y_total_gradient": Y_EXTERNAL,
            "external_y_convention": "|p_e|/a_star, not the old algebraic Newtonian-reference convention y_e*mu(y_e)=1.8",
            "potential_gradient_p_e": P_EXTERNAL.tolist(), "affine_Phi0_slope_b": B_TILT.tolist(),
            "translation_lambda_b": displacement.tolist(),
            "source_relative_assignment": "U=p_e.x+u; Phi0=-u/U_star; full p_e+grad(u) retained in constitutive flux",
            "total_affine_assignment": "Phi0=b.x-u/U_star on the universal cover, with b=-p_e/U_star; Hessian/density evaluated at x+lambda*b",
            "mu_e": mu, "y_mu_prime_e": Y_EXTERNAL*derivative,
            "A_e": tangent.tolist(), "anisotropy_parallel_over_perpendicular": 1+Y_EXTERNAL*derivative/mu,
            "lambda": LAMBDA_CONTROL, "nu": NU_CONTROL, "epsilon_values": list(EPSILONS),
            "fixed_coordinate_unit_gain_condition": "For the total-affine comparison both m_k=1 and lambda*b.k in 2*pi*Z are necessary; residual-map comparison has no affine drift phase.",
            "mode_controls": records, "anisotropy_regime_examples": deep_rows}


def periodic_v(points):
    x, y, z = np.moveaxis(np.asarray(points), -1, 0)
    cx, sx, sy, cy = np.cos(x), np.sin(x), np.sin(y), np.cos(y)
    cxz, sxz = np.cos(x+z), np.sin(x+z)
    value = .04*cx+.03*sy+.02*cxz
    gradient = np.stack((-.04*sx-.02*sxz, .03*cy, -.02*sxz), axis=-1)
    hessian = np.zeros(value.shape+(3, 3))
    hessian[..., 0, 0] = -.04*cx-.02*cxz
    hessian[..., 1, 1] = -.03*sy
    hessian[..., 2, 2] = -.02*cxz
    hessian[..., 0, 2] = hessian[..., 2, 0] = -.02*cxz
    return value, gradient, hessian


def gaussian_cover_control(point, order):
    nodes, weights = hermgauss(order)
    # Hermite nodes have variance 1/2; sqrt(4*t) gives heat variance 2*t.
    coords = np.meshgrid(nodes, nodes, nodes, indexing='ij')
    delta_q = np.stack(coords, axis=-1)*np.sqrt(4*NU_CONTROL*LAMBDA_CONTROL)
    quadrature_weights = (weights[:, None, None]*weights[None, :, None]
                          *weights[None, None, :])/(np.pi**1.5)
    q = point+delta_q
    v, gradient_v, hessian_v = periodic_v(q)
    exponential = np.exp((np.einsum('...i,i->...', delta_q, B_TILT)+v)/(2*NU_CONTROL))
    weighted = quadrature_weights*exponential
    normalizer = float(weighted.sum())
    probabilities = weighted/normalizer
    mean_gradient_v = np.einsum('abc,abci->i', probabilities, gradient_v)
    mean_hessian_v = np.einsum('abc,abcij->ij', probabilities, hessian_v)
    gradient_second = np.einsum('abc,abci,abcj->ij', probabilities, gradient_v, gradient_v)
    hessian = mean_hessian_v+(gradient_second-np.outer(mean_gradient_v, mean_gradient_v))/(2*NU_CONTROL)
    phi = float(B_TILT@point+2*NU_CONTROL*np.log(normalizer))
    gradient = B_TILT+mean_gradient_v
    convex_hessian = np.eye(3)+LAMBDA_CONTROL*hessian
    return {"Phi": phi, "gradient": gradient, "hessian": hessian,
            "map_T": point+LAMBDA_CONTROL*gradient,
            "density": float(np.linalg.det(convex_hessian))}


def evaluate_periodic_fourier(grid, phi_hat, point):
    phase = np.exp(1j*sum(k*x for k, x in zip(grid.k, point)))
    weights = phi_hat*phase/(grid.n**3)
    value = float(np.sum(weights).real)
    gradient = np.array([np.sum(1j*k*weights).real for k in grid.k])
    hessian = np.array([[-np.sum(ki*kj*weights).real for kj in grid.k] for ki in grid.k])
    return value, gradient, hessian


def affine_control(grid, checks):
    points_grid = np.stack(grid.xyz, axis=-1)
    v = periodic_v(points_grid)[0]
    heat = np.fft.ifftn(np.fft.fftn(np.exp(v/(2*NU_CONTROL)))
                       *np.exp(-NU_CONTROL*LAMBDA_CONTROL*grid.k2)).real
    if heat.min() <= 0:
        raise ArithmeticError("Positive heat representation required; no floor allowed.")
    phi = 2*NU_CONTROL*np.log(heat)
    phi_hat = np.fft.fftn(phi)
    displacement = LAMBDA_CONTROL*B_TILT
    points = np.array([[.2, .4, .7], [1.1, .3, 1.8], [2.0, 1.7, 3.1],
                       [3.2, 2.8, .5], [4.3, 3.9, 4.8], [5.7, 5.1, 5.9]])
    rows = []
    for point in points:
        lower_quad = gaussian_cover_control(point, 24)
        upper_quad = gaussian_cover_control(point, 32)
        value, gradient, hessian = evaluate_periodic_fourier(grid, phi_hat, point+displacement)
        unshifted = evaluate_periodic_fourier(grid, phi_hat, point)[2]
        predicted_phi = B_TILT@point+LAMBDA_CONTROL*(B_TILT@B_TILT)/2+value
        predicted_T = point+displacement+LAMBDA_CONTROL*gradient
        predicted_density = float(np.linalg.det(np.eye(3)+LAMBDA_CONTROL*hessian))
        unshifted_density = float(np.linalg.det(np.eye(3)+LAMBDA_CONTROL*unshifted))
        rows.append({"point": point.tolist(),
                     "Phi_cover_quadrature": upper_quad["Phi"], "Phi_tilt_identity": float(predicted_phi),
                     "absolute_Phi_identity_error": abs(upper_quad["Phi"]-predicted_phi),
                     "maximum_map_identity_error": float(np.max(np.abs(upper_quad["map_T"]-predicted_T))),
                     "maximum_hessian_translation_error": float(np.max(np.abs(upper_quad["hessian"]-hessian))),
                     "density_cover_quadrature": upper_quad["density"], "density_translated_periodic": predicted_density,
                     "absolute_density_translation_error": abs(upper_quad["density"]-predicted_density),
                     "density_unshifted_periodic": unshifted_density,
                     "density_change_at_same_coordinate": upper_quad["density"]-unshifted_density,
                     "quadrature_Phi_refinement_difference": abs(lower_quad["Phi"]-upper_quad["Phi"]),
                     "quadrature_hessian_refinement_difference": float(np.max(np.abs(lower_quad["hessian"]-upper_quad["hessian"])))})
    for label, metric in [("affine_Hopf_Cole_identity", "absolute_Phi_identity_error"),
                           ("affine_map_translation", "maximum_map_identity_error"),
                           ("affine_hessian_translation", "maximum_hessian_translation_error"),
                           ("affine_density_translation", "absolute_density_translation_error"),
                           ("independent_Gaussian_quadrature_refinement", "quadrature_hessian_refinement_difference")]:
        maximum = max(r[metric] for r in rows)
        checks.append({"name": label, "maximum_absolute_error": maximum, "passed": maximum < 1e-10})
    change = max(abs(r["density_change_at_same_coordinate"]) for r in rows)
    checks.append({"name": "affine_tilt_is_not_pointwise_density_invariance", "maximum_density_change_at_same_coordinate": change,
                   "passed": change > 1e-3})
    # A plotting section uses only a periodic residual. No wrapped affine input
    # is sent through a torus FFT, since exp(b.x/(2nu)) is not periodic.
    h = np.empty(phi.shape+(3, 3))
    for i in range(3):
        for j in range(3):
            h[..., i, j] = (1. if i == j else 0.)-LAMBDA_CONTROL*np.fft.ifftn(grid.k[i]*grid.k[j]*phi_hat).real
    rho = np.linalg.det(h)
    axis = np.arange(grid.n)*grid.dx
    return {"scope": "Independent heat-kernel Gaussian quadrature on the universal cover versus periodic Fourier evaluation at translated coordinates. No globally periodic affine potential is assumed.",
            "periodic_residual": "v(x,y,z)=0.04*cos(x)+0.03*sin(y)+0.02*cos(x+z)",
            "lambda": LAMBDA_CONTROL, "nu": NU_CONTROL,
            "affine_slope_b": B_TILT.tolist(), "translation_lambda_b": displacement.tolist(),
            "quadrature_orders": [24, 32], "Fourier_grid_N": grid.n,
            "identity": "C_lambda^nu[b.x+v](x)=b.x+lambda*|b|^2/2+C_lambda^nu[v](x+lambda*b)",
            "map_identity": "T_b(x)=T_0(x+lambda*b)",
            "density_identity": "rho_b(x)=rho_0(x+lambda*b), generally not rho_0(x)",
            "coordinates_compared": rows,
            "maximum_density_change_at_fixed_coordinate": change,
            "periodic_heat_min": float(heat.min()),
            "periodic_sampled_convex_hessian_min": float(np.linalg.eigvalsh(h).min()),
            "plot_line_z": axis.tolist(),
            "plot_density_unshifted_x0_y0": rho[0, 0, :].tolist(),
            "plot_density_translated_x0_y0": shift_periodic(grid, rho, displacement)[0, 0, :].tolist()}


def make_figure(results, output_dir):
    plt.rcParams.update({"font.size": 10, "axes.titlesize": 11})
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4), constrained_layout=True)
    z = np.linspace(.004, 1/np.e, 350)
    lower = -lambertw(-z[:-1], 0).real/z[:-1]
    upper = -lambertw(-z[:-1], -1).real/z[:-1]
    axes[0].plot(np.r_[z[:-1], 1/np.e], np.r_[lower, np.e], label="Lower selector", color="#174b72")
    axes[0].plot(np.r_[z[:-1], 1/np.e], np.r_[upper, np.e], label="Upper selector", color="#b44d3d")
    axes[0].scatter([1/np.e], [np.e], color="black", s=20)
    axes[0].set(xlabel=r"$z=\nu |k|^2\lambda_*$", ylabel=r"Unit-gain selector $\lambda/\lambda_*$",
                title="Two roots merge at a tangency", yscale="log")
    axes[0].legend(frameon=False)
    y = np.geomspace(1e-7, 10, 400)
    for delta, color, label in [(DELTA, "#174b72", r"$\delta=10^{-4}$"), (0., "#b44d3d", r"$\delta=0$ law")]:
        mu, derivative = mu_and_derivative(y, delta)
        axes[1].semilogx(y, 1+y*derivative/mu, color=color, label=label)
    axes[1].axhline(2, color="0.6", ls=":")
    axes[1].set(xlabel=r"External-field ratio $y_e=|p_e|/a_*$", ylabel=r"$A_\parallel/A_\perp=1+y_e\mu'_e/\mu_e$",
                title="Factor two is an intermediate regime")
    axes[1].legend(frameon=False, fontsize=8.5)
    affine = results["affine_Hopf_Cole_control"]
    axis = np.array(affine["plot_line_z"])
    for values, label, color, style in [
        (affine["plot_density_unshifted_x0_y0"], "Residual map", "#174b72", "-"),
        (affine["plot_density_translated_x0_y0"], "Total-affine map: translated", "#b44d3d", "--")]:
        axes[2].plot(np.r_[axis, 2*np.pi], np.r_[values, values[0]], style, color=color, label=label)
    axes[2].set(xlabel="Coordinate z at x=y=0", ylabel="Determinant readout density",
                title="Affine tilt translates the density")
    axes[2].legend(frameon=False, fontsize=9)
    fig.suptitle("Linear and affine comparison controls; no nonlinear branch or physical fit", fontsize=13)
    fig.savefig(output_dir/f"{STEM}.png", dpi=190)
    fig.savefig(output_dir/f"{STEM}.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", type=Path, default=Path(__file__).with_name(ENGINE_NAME))
    parser.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args()
    out = args.output_dir.resolve(); out.mkdir(parents=True, exist_ok=True)
    engine, digest = load_engine(args.engine.resolve())
    start = time.perf_counter()
    protocol = {"revision": "V10.3", "date": "2026-11-29", "record_kind": "deterministic_mathematical_controls",
                "independently_preregistered": False,
                "engine": ENGINE_NAME, "engine_sha256": digest,
                "A_star_code": A_STAR, "U_star_code": U_STAR, "G": G, "cube_length": float(LENGTH),
                "volume": float(VOLUME), "beta": BETA, "delta": DELTA,
                "grid_N": N, "source_relative_map": True,
                "external_background_is_code_unit_control": True,
                "external_y_total_gradient": Y_EXTERNAL,
                "external_gradient_p_e": P_EXTERNAL.tolist(),
                "lambda_control": LAMBDA_CONTROL, "nu_control": NU_CONTROL,
                "epsilon_values": list(EPSILONS), "modes": [list(k) for k in MODES],
                "Gaussian_quadrature_orders": [24, 32],
                "fixed_input_and_scales": True, "heat_floor_used": False,
                "density_renormalization_used": False,
                "numerical_scope": "Fixed-grid operator derivatives and independent analytic/kernel controls, not a nonlinear coupled solve or continuum regularization-limit study.",
                "physical_scope": "No source wavelength, isolated reference measure, physical external field, acceleration-scale prior, or Cassini quadrupole is inferred."}
    write_json(out/f"{STEM}_protocol.json", protocol)
    checks = []
    grid = engine.PeriodicGrid(N)
    results = {"protocol": protocol,
               "spectrum": spectral_controls(checks),
               "external_field_tangent": external_field_controls(engine, grid, checks),
               "affine_Hopf_Cole_control": affine_control(grid, checks)}
    checks.append({"name": "unchanged_engine_after_execution", "passed": hashlib.sha256(args.engine.read_bytes()).hexdigest() == digest})
    results["verification"] = {"all_checks_passed": all(r["passed"] for r in checks), "checks": checks}
    results["environment"] = {"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__,
                              "matplotlib": matplotlib.__version__, "platform": platform.platform(),
                              "elapsed_seconds": time.perf_counter()-start,
                              "supplement_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    write_json(out/f"{STEM}_results.json", results)
    if not results["verification"]["all_checks_passed"]:
        failed = [r for r in checks if not r["passed"]]
        raise ArithmeticError(f"Controls failed: {failed}")
    make_figure(results, out)
    print(json.dumps({"output_directory": str(out), "checks_passed": len(checks),
                      "elapsed_seconds": results["environment"]["elapsed_seconds"]}), flush=True)


if __name__ == "__main__":
    main()
