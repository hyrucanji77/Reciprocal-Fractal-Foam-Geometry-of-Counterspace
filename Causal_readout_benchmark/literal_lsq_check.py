"""Independent finite-interval audit of the literal unweighted neighbor fit.

Run python literal_lsq_check.py --output results. Only the final comparison
imports the FFT solver. The audit matrix is obtained by applying reconstructed
physical face balances to nodal unit vectors on the full space-time grid.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve

from fv_system import solve_grid


def literal_gradients(values, h, dt):
    """Fit coordinate displacements to neighbor-minus-center values."""
    levels, nx = values.shape
    gradients = np.empty((levels, nx, 2))
    for level in range(levels):
        offsets = [(j, n) for n in (-1, 0, 1) if 0 <= level+n < levels
                   for j in (-1, 0, 1) if (j, n) != (0, 0)]
        design = np.array([(j*h, n*dt) for j, n in offsets])
        observations = np.stack([np.roll(values[level+n], -j)-values[level]
                                 for j, n in offsets])
        # Each column is an independently fitted spatial node. The intercept is
        # the local nodal value, also for the five-neighbor endpoint fits.
        slopes, _, rank, _ = np.linalg.lstsq(design, observations, rcond=None)
        if rank != 2:
            raise ArithmeticError("rank-deficient two-dimensional stencil")
        gradients[level] = slopes.T
    return gradients


def closed_gradients(values, h, dt):
    """Analytical solution of the fits, Eqs. (2.5)--(2.8), for a direct audit."""
    left = np.roll(values, 1, axis=1)
    right = np.roll(values, -1, axis=1)
    dx = (right-left)/(2*h)
    spatial_mean = (left+values+right)/3
    gx = np.vstack(((dx[0]+dx[1])/2, (dx[:-2]+dx[1:-1]+dx[2:])/3,
                    (dx[-2]+dx[-1])/2))
    gt = np.vstack(((spatial_mean[1]-values[0])/dt,
                    (spatial_mean[2:]-spatial_mean[:-2])/(2*dt),
                    (values[-1]-spatial_mean[-2])/dt))
    return np.stack((gx, gt), axis=-1)


def face_operator(values, h, dt, a, diffusivity, scheme):
    """Compute nodal balance per unit spatial measure, with zero incoming flux."""
    intervals, nx = values.shape[0]-1, values.shape[1]
    gradients = literal_gradients(values, h, dt)
    balance = np.zeros_like(values)
    for n in range(intervals+1):
        width = dt/2 if n in (0, intervals) else dt
        for j in range(nx):
            r = (j+1) % nx
            u_left = values[n,j] + h*gradients[n,j,0]/2
            u_right = values[n,r] - h*gradients[n,r,0]/2
            slope = (gradients[n,j,0]+gradients[n,r,0])/2
            slope += 4*(u_right-u_left)/(3*h)
            face = (a*u_left-diffusivity*slope)*width/h
            balance[n,j] += face
            balance[n,r] -= face
            if n == intervals:
                balance[n,j] += values[n,j]
            else:
                temporal = values[n,j] + dt*gradients[n,j,1]/2
                if scheme == "central":
                    temporal += values[n+1,j] - dt*gradients[n+1,j,1]/2
                    temporal /= 2
                balance[n,j] += temporal
                balance[n+1,j] -= temporal
    return balance


def assemble(shape, h, dt, a, diffusivity, scheme):
    """Dense audit assembly only, one physical nodal basis column at a time."""
    size = int(np.prod(shape))
    matrix = np.empty((size, size))
    basis = np.zeros(shape)
    for col in range(size):
        basis.flat[col] = 1
        matrix[:,col] = face_operator(basis,h,dt,a,diffusivity,scheme).ravel()
        basis.flat[col] = 0
    return matrix


def audit():
    nx, nt = 7, 6
    h, dt, a, diffusivity = 0.17, 0.043, 0.65, 0.017
    rng = np.random.default_rng(26012026)
    g = rng.normal(size=nx) + 0.75
    forcing = rng.normal(size=(nt+1,nx))
    sample = rng.normal(size=forcing.shape)
    widths = np.full(nt+1,dt)
    widths[[0,-1]] = dt/2
    load = widths[:,None]*forcing
    load[0] += g
    error = abs(literal_gradients(sample,h,dt)-closed_gradients(sample,h,dt))
    gradient_checks = {name:float(np.max(error[location]))
                       for name, location in [("initial",0),("interior",slice(1,-1)),
                                              ("terminal",-1)]}
    cases = {}
    for scheme in ("upwind","central"):
        J = assemble(sample.shape,h,dt,a,diffusivity,scheme)
        direct = solve(J,load.ravel()).reshape(sample.shape)
        spectral = solve_grid(g,forcing,h,dt,a,diffusivity,scheme)
        disagreement = abs(direct-spectral)
        face_residual = face_operator(spectral,h,dt,a,diffusivity,scheme)-load
        mass_defect = h*(np.sum(direct[-1]-g)-np.sum(widths[:,None]*forcing))
        cases[scheme] = {
            "direct_vs_fft_initial_max":float(disagreement[0].max()),
            "direct_vs_fft_interior_max":float(disagreement[1:-1].max()),
            "direct_vs_fft_terminal_max":float(disagreement[-1].max()),
            "literal_face_balance_of_fft_max":float(abs(face_residual).max()),
            "global_integrated_mass_defect_abs":float(abs(mass_defect)),
        }
    assert max(gradient_checks.values()) < 1e-12
    assert max(max(metrics.values()) for metrics in cases.values()) < 1e-12
    return {"parameters":{"spatial_nodes":nx,"time_intervals":nt,"h":h,"dt":dt,
                          "a":a,"D":diffusivity,"seed":26012026},
            "gradient_max_absolute_differences":gradient_checks,"cases":cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    result = json.dumps(audit(), indent=2, allow_nan=False)
    args.output.mkdir(exist_ok=True,parents=True)
    (args.output/"literal_lsq.json").write_text(result+"\n")
    print(result)
