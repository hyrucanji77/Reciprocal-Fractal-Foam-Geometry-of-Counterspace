#!/usr/bin/env python3
"""Reproduce the fixed-epsilon grid probe reported in the two manuscripts.

This script uses the same model equations, coefficients, iteration count, interface
mask, and regression diagnostic as ``reciprocal_foam_2d_prototype.py`` while varying
only the grid size N. The relaxation index is numerical pseudo-time, not physical time.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from reciprocal_foam_2d_prototype import (  # noqa: E402
    fft_wavenumbers,
    spectral_grad,
    spectral_laplacian,
    helmholtz_solve,
    initial_two_bubbles,
    gaussian_periodic,
    curvature_from_phase,
)


def run_case(n: int, *, steps: int = 2600, eps: float = 0.042) -> dict[str, float | int]:
    length = 2.0
    dx = length / n
    sigma = 1.0
    dt = 0.006

    m_u2 = 7.0
    m_psi2 = 10.0
    beta_interface = 9.0
    c_b = 0.70
    c_n = 0.45
    force_scale = 0.42

    grid = (np.arange(n) + 0.5) * dx
    x, y = np.meshgrid(grid, grid, indexing="xy")
    kx, ky, k2 = fft_wavenumbers(n, length)

    phi = initial_two_bubbles(x, y, length, eps)
    target_mean = float(phi.mean())

    rho_s = (
        0.70 * gaussian_periodic(x, y, 0.36 * length, 0.50 * length, 0.055 * length, length)
        + 0.70 * gaussian_periodic(x, y, 0.64 * length, 0.50 * length, 0.055 * length, length)
        + 0.30 * gaussian_periodic(x, y, 0.50 * length, 0.50 * length, 0.080 * length, length)
    ) / (dx * dx)

    for _ in range(steps):
        phix, phiy = spectral_grad(phi, kx, ky)
        gradmag = np.sqrt(phix * phix + phiy * phiy + 1e-12)
        interface_source = gradmag / (gradmag.mean() + 1e-12)

        u_source = rho_s + 0.65 * (phi + 1.0) / 2.0
        U = helmholtz_solve(u_source, k2, m_u2)
        Ux, Uy = spectral_grad(U, kx, ky)
        Nx, Ny = -Ux, -Uy

        psi = helmholtz_solve(beta_interface * interface_source, k2, m_psi2)
        psix, psiy = spectral_grad(psi, kx, ky)
        Bx, By = psiy, -psix

        b2 = Bx * Bx + By * By
        n2 = Nx * Nx + Ny * Ny
        pressure = c_b * b2 - c_n * n2
        pressure = (pressure - pressure.mean()) / (pressure.std() + 1e-12)

        wprime = phi * (phi * phi - 1.0)
        interface_weight = (1.0 - phi * phi) / np.sqrt(2.0)
        nonlinear = -wprime / eps + force_scale * pressure * interface_weight
        nonlinear -= nonlinear.mean()
        phi_hat_new = (np.fft.fft2(phi) + dt * np.fft.fft2(nonlinear)) / (1.0 + dt * eps * k2)
        phi = np.fft.ifft2(phi_hat_new).real
        phi += target_mean - phi.mean()
        phi = np.clip(phi, -1.25, 1.25)

    phix, phiy = spectral_grad(phi, kx, ky)
    gradmag = np.sqrt(phix * phix + phiy * phiy + 1e-12)
    interface_source = gradmag / (gradmag.mean() + 1e-12)
    U = helmholtz_solve(rho_s + 0.65 * (phi + 1.0) / 2.0, k2, m_u2)
    Ux, Uy = spectral_grad(U, kx, ky)
    Nx, Ny = -Ux, -Uy
    psi = helmholtz_solve(beta_interface * interface_source, k2, m_psi2)
    psix, psiy = spectral_grad(psi, kx, ky)
    Bx, By = psiy, -psix

    b2 = Bx * Bx + By * By
    n2 = Nx * Nx + Ny * Ny
    p_raw = c_b * b2 - c_n * n2
    proxy = (p_raw - p_raw.mean()) / (p_raw.std() + 1e-12)
    kappa = curvature_from_phase(phi, kx, ky)
    mask = np.abs(phi) < 0.18
    xfit = proxy[mask]
    yfit = sigma * kappa[mask]
    Xmat = np.column_stack([xfit, np.ones_like(xfit)])
    coef, *_ = np.linalg.lstsq(Xmat, yfit, rcond=None)
    pred = Xmat @ coef
    ss_res = float(np.sum((yfit - pred) ** 2))
    ss_tot = float(np.sum((yfit - yfit.mean()) ** 2))
    r2 = 1.0 - ss_res / (ss_tot + 1e-30)
    rmse = float(np.sqrt(np.mean((yfit - pred) ** 2)))

    wprime = phi * (phi * phi - 1.0)
    interface_weight = (1.0 - phi * phi) / np.sqrt(2.0)
    nonlinear_final = -wprime / eps + force_scale * proxy * interface_weight
    nonlinear_final -= nonlinear_final.mean()
    el_residual = eps * spectral_laplacian(phi, k2) + nonlinear_final
    el_residual_l2 = float(np.sqrt(np.mean(el_residual * el_residual)))
    el_scale = float(
        np.sqrt(np.mean((eps * spectral_laplacian(phi, k2)) ** 2))
        + np.sqrt(np.mean(nonlinear_final**2))
    )

    return {
        "grid": n,
        "dx": dx,
        "eps": eps,
        "eps_over_h": eps / dx,
        "stress_curvature_R2": r2,
        "stress_curvature_fit_slope": float(coef[0]),
        "stress_curvature_fit_intercept": float(coef[1]),
        "stress_curvature_RMSE": rmse,
        "EL_relative_residual": el_residual_l2 / (el_scale + 1e-30),
        "interface_pixels": int(mask.sum()),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--grids", nargs="+", type=int, default=[96, 128, 192, 240])
    parser.add_argument("--steps", type=int, default=2600)
    parser.add_argument("--eps", type=float, default=0.042)
    parser.add_argument("--output", type=Path, default=HERE.parent / "data" / "phase_field_resolution_probe_reproduced.csv")
    args = parser.parse_args()

    rows = [run_case(n, steps=args.steps, eps=args.eps) for n in args.grids]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        print(row)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
