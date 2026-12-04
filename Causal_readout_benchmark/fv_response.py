"""Complete weighted future-to-past response and operational-clock checks.

Run python fv_response.py from any directory. The supplied configuration fixes
the physical time and spatial intervals, windows, coefficients and grid paths.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve, svdvals
from scipy.sparse.linalg import splu

from fv_system import mode_matrix, time_weights


HERE = Path(__file__).resolve().parent


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def cell_geometry(N):
    nodes = np.arange(N + 1, dtype=float) / N
    faces = np.r_[0., .5 * (nodes[1:] + nodes[:-1]), 1.]
    return nodes, faces


def windows(faces, times):
    """Select entire cells; the experiment places both window edges on faces."""
    early_end, late_start = times
    tol = 1e-13
    early = np.flatnonzero(faces[1:] <= early_end + tol)
    late = np.flatnonzero(faces[:-1] >= late_start - tol)
    if (abs(faces[early[-1] + 1] - early_end) > tol
            or abs(faces[late[0]] - late_start) > tol):
        raise ValueError("The window endpoints must be physical dual faces.")
    return early, late


def modal_block(nx, N, a, D, scheme, times):
    """All spatial modes and temporal directions with physical L2 weights.

    A spatially unitary DFT block-diagonalizes the periodic map. For real
    inputs the conjugate pairs have the same norm as their complex blocks.
    """
    h, dt = 1. / nx, 1. / N
    _, faces = cell_geometry(N)
    w = time_weights(N, dt)
    early, late = windows(faces, times)
    embedding = np.eye(N + 1, dtype=complex)[:, late] * np.sqrt(w[late])
    norms, big, small, errors = [], [], [], []
    for m in range(nx // 2 + 1):
        theta = 2 * np.pi * m / nx
        J = mode_matrix(theta, N, h, dt, a, D, scheme).astype(complex).tocsc()
        X = splu(J).solve(embedding)
        block = np.sqrt(w[early])[:, None] * X[early]
        norms.append(svdvals(block)[0])
        svals = svdvals(J.toarray())
        big.append(svals[0])
        small.append(svals[-1])
        residual = np.linalg.norm(J @ X - embedding)
        errors.append(residual / (svals[0] * np.linalg.norm(X) + np.linalg.norm(embedding)))
    cond = max(big) / min(small)
    return {
        "past_last": faces[early[-1] + 1], "future_first": faces[late[0]],
        "gap": faces[late[0]] - faces[early[-1] + 1],
        "input_dimension": len(late) * nx, "output_dimension": len(early) * nx,
        "whole_block_norm": max(norms), "dominant_fourier_index": int(np.argmax(norms)),
        "uniform_mode_norm": norms[0], "cond2_integrated_system": cond,
        "max_column_group_backward_error": max(errors),
        # Global unstructured absolute error scale, not a bound on the diagonal blocks.
        "absolute_response_roundoff_scale": np.finfo(float).eps * cond * (max(w) / min(small)),
    }


def identity_clock():
    return (lambda t: t, lambda s: s, lambda s: np.ones_like(s))


def affine_clock(factor):
    return (lambda t: t / factor, lambda s: factor * s,
            lambda s: np.full_like(s, factor))


def quadratic_clock(curvature):
    """tau=g(s)=s+b*s*(1-s), |b|<1, on [0,1]."""
    b = curvature
    return (lambda t: 2 * t / (1 + b + np.sqrt((1 + b)**2 - 4*b*t)),
            lambda s: s + b*s*(1-s), lambda s: 1+b-2*b*s)


def centered_spatial(values):
    return (np.roll(values, -1, axis=1) - np.roll(values, 1, axis=1)) / 2


def average_neighbors(values):
    return (np.roll(values, -1, axis=1) + values + np.roll(values, 1, axis=1)) / 3


def physical_matrix(nx, N, a, D, scheme, clock, pullback_coefficients=True):
    """Independent physical-space assembly from primitive space/time face fluxes.

    Last axis batches basis vectors. Reconstruction is the pullback of the
    physical-tau scheme, not a new autonomous scheme on an unrelated grid.
    The physical time steps are uniform; the mapped label steps generally are not.
    """
    h = 1. / nx
    tau, boundaries = cell_geometry(N)
    inverse, forward, derivative = clock
    nodes, faces = inverse(tau), inverse(boundaries)
    jt = derivative(nodes)
    widths = np.diff(faces)
    physical_widths = np.diff(forward(faces))
    cell_jacobian = physical_widths / widths
    node_tau = forward(nodes)
    face_tau = forward(faces)
    if not np.all(jt > 0) or not np.all(widths > 0):
        raise ValueError("A clock must be strictly increasing.")
    basis = np.eye((N+1)*nx).reshape(N+1, nx, -1)
    dx = centered_spatial(basis) / h
    ux = np.empty_like(basis)
    ux[1:-1] = (dx[2:] + dx[1:-1] + dx[:-2]) / 3
    ux[0] = .5 * (dx[0] + dx[1])
    ux[-1] = .5 * (dx[-1] + dx[-2])
    av = average_neighbors(basis)
    us = np.empty_like(basis)
    us[1:-1] = ((av[2:] - av[:-2])
                * (jt[1:-1] / (node_tau[2:] - node_tau[:-2]))[:, None, None])
    us[0] = (av[1] - basis[0]) * jt[0] / (node_tau[1] - node_tau[0])
    us[-1] = (basis[-1] - av[-2]) * jt[-1] / (node_tau[-1] - node_tau[-2])
    left_time = (basis[:-1] + us[:-1]
                 * ((face_tau[1:-1] - node_tau[:-1]) / jt[:-1])[:, None, None])
    if scheme == "upwind":
        face_flux = left_time
    elif scheme == "central":
        right_time = (basis[1:] + us[1:]
                      * ((face_tau[1:-1] - node_tau[1:]) / jt[1:])[:, None, None])
        face_flux = .5 * (left_time + right_time)
    else:
        raise ValueError(f"unknown scheme {scheme}")
    time_balance = np.empty_like(basis)
    time_balance[1:-1] = np.diff(face_flux, axis=0)
    time_balance[0] = face_flux[0]  # the prescribed initial flux is on the RHS
    time_balance[-1] = basis[-1] - face_flux[-1]
    left_x = basis + .5*h*ux
    right_x = np.roll(basis - .5*h*ux, -1, axis=1)
    face_gradient = .5*(ux + np.roll(ux, -1, axis=1)) + (4 / (3*h))*(right_x - left_x)
    coef_jac = cell_jacobian if pullback_coefficients else np.ones_like(cell_jacobian)
    advection_label = (a * coef_jac)[:, None, None]
    diffusion_label = (D * coef_jac)[:, None, None]
    spatial_flux = advection_label * left_x - diffusion_label * face_gradient
    matrix = time_balance + (widths / h)[:, None, None] * (spatial_flux - np.roll(spatial_flux, 1, axis=1))
    return matrix.reshape((N+1)*nx, -1), widths, cell_jacobian, face_tau


def physical_block(matrix, nx, widths, jac, physical_faces, times):
    """Mass-weighted response from label source density to physical early state."""
    early, late = windows(physical_faces, times)
    expand = lambda indices: (indices[:, None]*nx + np.arange(nx)).ravel()
    inp, obs = expand(late), expand(early)
    # f_label = jac*f_tau. Its physical L2 mass matrix is h*ds/jac.
    win = np.repeat(widths / jac / nx, nx)[inp]
    wout = np.repeat(widths * jac / nx, nx)[obs]
    load = np.eye(len(matrix))[:, inp] * (np.repeat(widths, nx)[inp] / np.sqrt(win))
    sol = solve(matrix, load)
    return np.sqrt(wout)[:, None] * sol[obs]


def clock_checks(config):
    nx = config["clock_nx"]
    N = config["clock_N"]
    a, D = config["speed"], config["diffusivity"]
    times = config["window_edges"]
    tau, _ = cell_geometry(N)
    x = np.arange(nx) / nx
    profile = np.exp(-64*(tau[:, None]-.875)**2) * (1+.2*np.cos(2*np.pi*x))
    clocks = {"identity": identity_clock(), "affine": affine_clock(config["affine_factor"]),
              "nonaffine": quadratic_clock(config["clock_curvature"])}
    rows = []
    for scheme in ("upwind", "central"):
        modal = modal_block(nx,N,a,D,scheme,times)
        J0, width0, jac0, face0 = physical_matrix(nx,N,a,D,scheme,clocks["identity"])
        _, late = windows(face0,times)
        f_tau = np.zeros_like(profile)
        f_tau[late,:] = profile[late,:]
        u_init = np.sin(2*np.pi*x)
        rhs0 = width0[:,None] * f_tau
        rhs0[0] += u_init
        baseline = solve(J0, rhs0.ravel())
        block0 = physical_block(J0,nx,width0,jac0,face0,times)
        for key, clk in clocks.items():
            J, ds, jac, face = physical_matrix(nx,N,a,D,scheme,clk)
            label_source = jac[:,None]*f_tau
            rhs = ds[:,None]*label_source
            rhs[0] += u_init
            sol = solve(J,rhs.ravel())
            block = physical_block(J,nx,ds,jac,face,times)
            response = svdvals(block)[0]
            failure_matrix, *_ = physical_matrix(nx,N,a,D,scheme,clk,False)
            wrong = solve(failure_matrix,rhs.ravel())
            rows.append({
                "clock": key, "scheme":scheme, "nx":nx,"N":N,
                "integrated_Q":float(np.sum(ds[:,None]*label_source)/nx),
                "Q_abs_difference":float(abs(np.sum(ds[:,None]*label_source-width0[:,None]*f_tau))/nx),
                "input_physical_L2_norm": float(np.sqrt(np.sum(ds[:,None]/jac[:,None]*label_source**2)/nx)),
                "full_matrix_max_entry_difference": np.max(np.abs(J-J0)),
                "solution_max_difference":np.max(abs(sol-baseline)),
                "complete_weighted_block_max_entry_difference":np.max(abs(block-block0)),
                "complete_weighted_block_norm":response,
                "dense_vs_modal_norm_rel":abs(response-modal["whole_block_norm"])/response,
                "untransformed_coefficients_solution_max_difference":np.max(abs(wrong-baseline)),
            })
    return rows


def run(config_path):
    cfg = json.loads(config_path.read_text())
    rows = []
    for nx in cfg["space_sizes"]:
        for path,N in (("dt=h",nx),("dt=2h^2",nx*nx//2)):
            for scheme in ("upwind","central"):
                result=modal_block(nx,N,cfg["speed"],cfg["diffusivity"],scheme,cfg["window_edges"])
                rows.append({"path":path,"scheme":scheme,"nx":nx,"N":N,
                             "Co":cfg["speed"]*nx/N,"Fo":cfg["diffusivity"]*nx*nx/N,**result})
    base=HERE/"data"
    write_rows(base/"response_operator.csv",rows)
    clocks = clock_checks(cfg)
    write_rows(base/"response_clocks.csv",clocks)
    if max(r["full_matrix_max_entry_difference"] for r in clocks)>1e-11:
        raise RuntimeError("Clock transformation does not preserve the integrated matrix.")
    if max(r["dense_vs_modal_norm_rel"] for r in clocks)>2e-9:
        raise RuntimeError("Independent physical and mode response norms differ.")
    print(f"Wrote {len(rows)} full response blocks and {len(clocks)} clock comparisons.")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config",type=Path,default=HERE/"fv_response_config.json")
    run(parser.parse_args().config)
