#!/usr/bin/env python3
"""Focused constant-metric heat-log controls for a prescribed smooth source.

This compares B=A with B=I; it solves neither the nonlinear constitutive
field equation nor the coupled self-source problem and reruns no periodic
calculation.  The auxiliary map X-Lambda*B*grad(u)/U_star bypasses heat-log
processing.  It is NOT its nu->0 limit at fixed Lambda.

Dependencies: Python 3, NumPy, SciPy.  All manufactured parameters are
dimensionless code-unit choices, not a physical calibration.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.integrate import quad
from scipy.stats import ncx2


def spd_sqrt(A):
    values, vectors = np.linalg.eigh(A)
    if np.min(values) <= 0:
        raise ValueError("The constant tensor must be positive definite.")
    return (vectors * np.sqrt(values)) @ vectors.T


def plummer(points, A, a=1.25, G=1., M=1., U_star=1.):
    """Return f=-u/U*, grad f, Hess f, and physical source density."""
    points = np.asarray(points)
    inv = np.linalg.inv(A)
    D = math.sqrt(np.linalg.det(A))
    w = points @ inv
    h = a*a + np.sum(points*w, axis=-1)
    c = G*M/(D*U_star)
    f = -c/np.sqrt(h)
    gradient = c*w/h[..., None]**1.5
    hessian = c*(inv/h[..., None, None]**1.5
                 - 3*w[..., :, None]*w[..., None, :]/h[..., None, None]**2.5)
    rho = 3*M*a*a/(4*np.pi*D*h**2.5)
    return f, gradient, hessian, rho


@lru_cache(maxsize=None)
def normal_cloud(order):
    """Physicists' Hermite nodes: weights integrate exp(-|z|^2)/pi^(3/2)."""
    nodes, weights = hermgauss(order)
    grids = np.meshgrid(nodes, nodes, nodes, indexing="ij")
    cloud = np.stack(grids, axis=-1).reshape(-1, 3)
    w = np.einsum("i,j,k->ijk", weights, weights, weights).ravel()/np.pi**1.5
    return cloud, w


def heat_log(point, B, profile, nu, selector, order):
    """Differentiate the fixed-positive-nu Gaussian expectation analytically."""
    cloud, weights = normal_cloud(order)
    Q = np.asarray(point) + 2*np.sqrt(nu*selector)*cloud @ spd_sqrt(B).T
    f, g, H, _ = profile(Q)
    exponent = f/(2*nu)
    offset = np.max(exponent)
    raw = weights*np.exp(exponent-offset)
    normalization = np.sum(raw)
    prob = raw/normalization
    mean_g = prob @ g
    centered_g = g-mean_g
    C = 2*nu*(offset+np.log(normalization))
    hessian = np.einsum("n,nij->ij", prob, H)
    hessian += np.einsum("n,ni,nj->ij", prob, centered_g, centered_g)/(2*nu)
    mean_Q = prob @ Q
    centered_Q = Q-mean_Q
    covariance_Q = np.einsum("n,ni,nj->ij", prob, centered_Q, centered_Q)
    return C, mean_g, hessian, mean_Q, covariance_Q


def determinant_contrast(K):
    """Exact 3x3 determinant expansion avoids subtracting nearly equal ones."""
    trace = np.trace(K)
    return float(trace + (trace*trace-np.trace(K@K))/2 + np.linalg.det(K))


def radial_auxiliary_contrast(radius, b, a):
    h = a*a + radius*radius
    return (3*b*a*a/h**2.5 + 3*b*b*(a*a-radius*radius)/h**4
            + b**3*(a*a-2*radius*radius)/h**5.5)


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path,
                        default=here/"tcgs_hexagonal_feedback_bifurcation_results.json")
    parser.add_argument("--output-dir", type=Path, default=here)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    a, G, M, U_star, nu, selector, bar_rho = 1.25, 1., 1., 1., .2, .3, 1.
    orders = [12, 20, 32]
    points_y = [np.zeros(3), np.array([.4, -.3, .7]), np.array([1.5, .2, -.6])]
    tensors = {"diag_1_1_2": np.diag([1., 1., 2.]),
               "dense_SPD": np.array([[1.4, .2, -.1], [.2, .9, .15], [-.1, .15, 1.8]])}
    coordinate_records = []
    errors = {"coordinate_gradient": [], "coordinate_hessian": [],
              "heat_log_conjugacy": [], "barycenter_identity": [],
              "covariance_jacobian_identity": [], "quadrature_last_increment": []}
    for name, A in tensors.items():
        S = spd_sqrt(A)
        Sinv = np.linalg.inv(S)
        D = math.sqrt(np.linalg.det(A))
        physical = lambda X: plummer(X, A, a, G, M, U_star)
        # u(SY)=GM/[D sqrt(a^2+|Y|^2)]; the Y mass-density uses M, not M/D.
        transformed = lambda Y: plummer(Y, np.eye(3), a, G, M/D, U_star)
        for Y in points_y:
            X = S @ Y
            fx, gx, Hx, rho_x = physical(X)
            fy, gy, Hy, rho_x_composed = transformed(Y)
            errors["coordinate_gradient"].append(float(np.max(np.abs(gx-Sinv@gy))))
            errors["coordinate_hessian"].append(float(np.max(np.abs(Hx-Sinv@Hy@Sinv))))
            assert abs(fx-fy) < 1e-13 and abs(rho_x-rho_x_composed) < 1e-13
            rows = []
            previous = None
            for order in orders:
                cx, dx, hx, qx, covx = heat_log(X, A, physical, nu, selector, order)
                cy, dy, hy, qy, covy = heat_log(Y, np.eye(3), transformed, nu, selector, order)
                Tx, Ty = X+selector*A@dx, Y+selector*dy
                Jx, Jy = np.eye(3)+selector*A@hx, np.eye(3)+selector*hy
                conjugacy_error = max(abs(cx-cy), np.max(np.abs(dx-Sinv@dy)),
                                       np.max(np.abs(hx-Sinv@hy@Sinv)),
                                       np.max(np.abs(Tx-S@Ty)),
                                       np.max(np.abs(Jx-S@Jy@Sinv)))
                values = np.r_[cy, dy, hy.ravel()]
                increment = None if previous is None else float(np.max(np.abs(values-previous)))
                rows.append({"order": order, "nodes": order**3,
                             "conjugacy_error": float(conjugacy_error),
                             "last_increment": increment})
                previous = values
            errors["heat_log_conjugacy"].append(float(conjugacy_error))
            errors["barycenter_identity"].append(float(np.max(np.abs(Ty-qy))))
            errors["covariance_jacobian_identity"].append(float(np.max(np.abs(Jy-covy/(2*nu*selector)))))
            errors["quadrature_last_increment"].append(increment)
            bound = math.exp(-G*M/(2*nu*D*U_star*a))
            coordinate_records.append({"tensor": name, "Y": Y.tolist(), "X": X.tolist(),
                                       "quadrature": rows, "jacobian_determinant": float(np.linalg.det(Jx)),
                                       "physical_jacobian_asymmetry": float(np.max(np.abs(Jx-Jx.T))),
                                       "minimum_Y_jacobian_eigenvalue": float(np.min(np.linalg.eigvalsh(Jy))),
                                       "analytic_uniform_lower_bound": bound,
                                       "physical_density": float(rho_x),
                                       "Y_mass_density": float(D*rho_x),
                                       "Y_field_coupling_G_over_D": G/D})
    # The normalized physical source has total mass M after dX=D dY.
    mass_quad, mass_quad_error = quad(lambda r: 3*M*a*a*r*r/(a*a+r*r)**2.5,
                                     0, np.inf, epsabs=1e-12, epsrel=1e-12)
    A = tensors["diag_1_1_2"]
    S = spd_sqrt(A)
    D = math.sqrt(np.linalg.det(A))
    physical = lambda X: plummer(X, A, a, G, M, U_star)
    b = selector*G*M/(D*U_star)
    tails = []
    tail_quad_errors = []
    for ray, n in [("transverse", np.array([1., 0., 0.])),
                   ("longitudinal", np.array([0., 0., 1.]))]:
        for metric, B in [("matched_A", A), ("euclidean_I", np.eye(3))]:
            exponent = 5 if metric == "matched_A" else 3
            coefficient = (3*b*a*a if metric == "matched_A" else
                           -b*(3*n@np.linalg.inv(A)@n-np.trace(np.linalg.inv(A))))
            rows = []
            for radius in [16., 32., 64., 128.]:
                X = S @ (radius*n)
                _, _, H, _ = physical(X)
                auxiliary = determinant_contrast(selector*B@H)
                contrasts = []
                for order in [12, 20]:
                    _, _, heat_H, _, _ = heat_log(X, B, physical, nu, selector, order)
                    contrasts.append(determinant_contrast(selector*B@heat_H))
                tail_quad_errors.append(abs(contrasts[1]-contrasts[0]))
                rows.append({"metric_radius": radius, "auxiliary_contrast": auxiliary,
                             "positive_nu_contrast": contrasts[1],
                             "auxiliary_scaled_coefficient": auxiliary*radius**exponent,
                             "positive_nu_scaled_coefficient": contrasts[1]*radius**exponent})
            rate = lambda key: math.log(abs(rows[-2][key]/rows[-1][key]), 2)
            tails.append({"ray": ray, "metric": metric, "expected_power": exponent,
                          "expected_leading_coefficient": float(coefficient),
                          "observed_auxiliary_power": rate("auxiliary_contrast"),
                          "observed_positive_nu_power": rate("positive_nu_contrast"), "rows": rows})
    # Necessary mass normalization; this does not solve pointwise feedback.
    necessary_selector = U_star/(4*np.pi*G*bar_rho)
    auxiliary_mass = []
    for lam in [selector, necessary_selector]:
        radial_b = lam*G*M/(D*U_star)
        value, error = quad(lambda r: 4*np.pi*D*bar_rho*r*r*radial_auxiliary_contrast(r, radial_b, a),
                            0, np.inf, epsabs=1e-11, epsrel=1e-11)
        auxiliary_mass.append({"selector": lam, "integrated_auxiliary_readout_excess": value,
                               "mass_identity_value": 4*np.pi*G*bar_rho*lam*M/U_star,
                               "quadrature_error_estimate": error})
    _, _, H0, _, _ = heat_log(np.zeros(3), A, physical, nu, necessary_selector, orders[-1])
    rho0 = float(physical(np.zeros(3))[3])
    readout0 = bar_rho*determinant_contrast(necessary_selector*A@H0)
    # A Gaussian tests exact heat normalization; a compact ball tests leakage.
    tau, sigma = nu*selector, .7
    variance_after = sigma*sigma+2*tau
    gaussian_mass = quad(lambda r: 4*np.pi*r*r*M/(2*np.pi*variance_after)**1.5
                         *np.exp(-r*r/(2*variance_after)), 0, np.inf)[0]
    ball_radius, outside_radius = 1., 1.5
    probability_cdf = ncx2.cdf(ball_radius**2/(2*tau), 3, outside_radius**2/(2*tau))
    probability_quad = quad(lambda r: r*(np.exp(-(r-outside_radius)**2/(4*tau))
                                         -np.exp(-(r+outside_radius)**2/(4*tau)))
                            /(math.sqrt(4*np.pi*tau)*outside_radius), 0, ball_radius,
                            epsabs=1e-13, epsrel=1e-13)[0]
    # An isotropic metric delta*I is exactly Euclidean at selector delta*Lambda.
    floor = .2
    point = np.array([.3, -.4, .8])
    c1, g1, h1, _, _ = heat_log(point, floor*np.eye(3), physical, nu, selector, orders[-1])
    c2, g2, h2, _, _ = heat_log(point, np.eye(3), physical, nu, floor*selector, orders[-1])
    floor_error = max(abs(c1-c2), np.max(np.abs(g1-g2)), np.max(np.abs(h1-h2)),
                      np.max(np.abs(selector*floor*g1-(selector*floor)*g2)))
    fixture_path = args.fixture.resolve()
    fixture = json.loads(fixture_path.read_text())["constants"]
    y, beta, delta = fixture["y_external"], fixture["beta"], fixture["delta"]
    def registered_tensor(d):
        mu = d+(1-d)*(-np.expm1(-y-beta*y**3))
        derivative = (1-d)*(1+3*beta*y*y)*np.exp(-y-beta*y**3)
        return np.diag([mu, mu, mu+y*derivative])
    fixture_A, zero_floor_A = registered_tensor(delta), registered_tensor(0.)
    checks = {key+"_max_error": float(max(values)) for key, values in errors.items()}
    checks.update({"source_mass_error": abs(mass_quad-M),
                   "auxiliary_mass_identity_max_error": max(abs(r["integrated_auxiliary_readout_excess"]-r["mass_identity_value"]) for r in auxiliary_mass),
                   "tail_quadrature_order12_order20_max_difference": max(tail_quad_errors),
                   "gaussian_heat_mass_error": abs(gaussian_mass-M),
                   "compact_ball_heat_probability_error": abs(probability_cdf-probability_quad),
                   "isotropic_floor_rescaling_error": float(floor_error)})
    assert all(value < 2e-8 for value in checks.values()), checks
    assert probability_cdf > 0 and abs(readout0-rho0) > 1e-7
    assert all(abs(r["observed_positive_nu_power"]-r["expected_power"]) < .03 for r in tails)
    assert all(r["minimum_Y_jacobian_eigenvalue"] >= r["analytic_uniform_lower_bound"]-1e-10 for r in coordinate_records)
    checks["all_passed"] = True
    results = {
        "revision": "V10.8", "scope": "Constant constitutive-metric controls for a prescribed smooth source; no coupled solve.",
        "script_file": Path(__file__).name,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "fixture_file": fixture_path.name, "fixture_sha256": hashlib.sha256(fixture_path.read_bytes()).hexdigest(),
        "new_periodic_computation": False, "coupled_self_source_solved": False,
        "physical_calibration_supplied": False, "physical_background_selected": False,
        "auxiliary_input_gradient_is_sharp_heatlog_limit": False,
        "parameters": {"a": a, "G": G, "M": M, "U_star": U_star, "nu": nu,
                       "selector": selector, "illustrative_bar_rho": bar_rho},
        "tensors": {k: v.tolist() for k, v in tensors.items()},
        "coordinate_and_heat_log_controls": coordinate_records,
        "source_mass": {"radial_quadrature": mass_quad, "quadrature_error_estimate": mass_quad_error,
                        "coordinate_density_rule": "rho_Y(Y)=sqrt(det A)*rho_X(SY)",
                        "transformed_field_rule": "-Delta_Y u(SY)=4*pi*(G/sqrt(det A))*rho_Y(Y)"},
        "far_field_controls": tails,
        "necessary_mass_normalization": {"necessary_matched_selector": necessary_selector,
                                          "auxiliary_integrals": auxiliary_mass,
                                          "positive_nu_center_source_density": rho0,
                                          "positive_nu_center_readout_density_at_necessary_selector": readout0,
                                          "pointwise_self_source_residual_at_center": readout0-rho0,
                                          "condition_is_sufficient": False},
        "heat_source_controls": {"tau": tau, "initial_gaussian_variance_in_Y": sigma*sigma,
                                 "heated_gaussian_variance_in_Y": variance_after,
                                 "heated_gaussian_total_mass": gaussian_mass,
                                 "gaussian_initial_support": "all of R^3",
                                 "compact_ball_radius_in_Y": ball_radius, "outside_radius_in_Y": outside_radius,
                                 "outside_initial_compact_support": True,
                                 "heat_probability_ncx2": float(probability_cdf),
                                 "heat_probability_radial_quadrature": probability_quad,
                                 "heated_compact_source_physical_density": float(M*probability_cdf/(D*4*np.pi*ball_radius**3/3)),
                                 "general_integrable_source_has_gaussian_tail": False},
        "regularization_normalization": {"isotropic_metric_floor": floor,
                                          "equivalent_euclidean_selector": floor*selector,
                                          "registered_fixture_floor": delta,
                                          "registered_fixture_A": fixture_A.tolist(),
                                          "zero_floor_fixture_A": zero_floor_A.tolist(),
                                          "fixture_tensor_relative_change": float(np.linalg.norm(fixture_A-zero_floor_A)/np.linalg.norm(zero_floor_A)),
                                          "matched_selector_if_background_density_one_over_V": fixture["U_star"]*fixture["V"]/(4*np.pi*fixture["G"]),
                                          "formal_selector_assumes_background_density_one_over_V": True,
                                          "selector_label_cancellation_implies_complete_floor_independence": False},
        "verification": checks}
    target = args.output_dir/"tcgs_constitutive_metric_readout_results.json"
    target.write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps({"output": str(target), "verification": checks,
                      "tail_rates": [{k: r[k] for k in ["ray", "metric", "observed_auxiliary_power", "observed_positive_nu_power"]} for r in tails],
                      "center_pointwise_residual_at_necessary_selector": readout0-rho0}, indent=2))


if __name__ == "__main__":
    main()
