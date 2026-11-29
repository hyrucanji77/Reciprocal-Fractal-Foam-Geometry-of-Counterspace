#!/usr/bin/env python3
"""Static 2-D cross-section prototype for reciprocal foam geometry.

The solver alternates between:
  1) a phase-field interface update,
  2) a Helmholtz solve for a source-normal potential U,
  3) a Helmholtz solve for a stream function psi whose curl gives tangential circulation.

The optimization iteration is NOT physical time. It is a numerical relaxation index.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt


def fft_wavenumbers(n: int, length: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    dx = length / n
    k = 2.0 * np.pi * np.fft.fftfreq(n, d=dx)
    kx, ky = np.meshgrid(k, k, indexing="xy")
    k2 = kx * kx + ky * ky
    return kx, ky, k2


def spectral_grad(f: np.ndarray, kx: np.ndarray, ky: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    fh = np.fft.fft2(f)
    fx = np.fft.ifft2(1j * kx * fh).real
    fy = np.fft.ifft2(1j * ky * fh).real
    return fx, fy


def spectral_laplacian(f: np.ndarray, k2: np.ndarray) -> np.ndarray:
    return np.fft.ifft2(-k2 * np.fft.fft2(f)).real


def helmholtz_solve(source: np.ndarray, k2: np.ndarray, mass2: float) -> np.ndarray:
    sh = np.fft.fft2(source)
    denom = k2 + mass2
    return np.fft.ifft2(sh / denom).real


def periodic_distance(x: np.ndarray, c: float, length: float) -> np.ndarray:
    d = np.abs(x - c)
    return np.minimum(d, length - d)


def initial_two_bubbles(x: np.ndarray, y: np.ndarray, length: float, eps: float) -> np.ndarray:
    centers = [(0.36 * length, 0.50 * length), (0.64 * length, 0.50 * length)]
    radii = [0.205 * length, 0.205 * length]
    signed = []
    for (cx, cy), r in zip(centers, radii):
        dx = periodic_distance(x, cx, length)
        dy = periodic_distance(y, cy, length)
        signed.append(r - np.sqrt(dx * dx + dy * dy))
    d = np.maximum.reduce(signed)
    return np.tanh(d / (np.sqrt(2.0) * eps))


def gaussian_periodic(x: np.ndarray, y: np.ndarray, cx: float, cy: float, width: float, length: float) -> np.ndarray:
    dx = periodic_distance(x, cx, length)
    dy = periodic_distance(y, cy, length)
    g = np.exp(-(dx * dx + dy * dy) / (2.0 * width * width))
    return g / (g.sum() + 1e-30)


def legacy_curvature_from_phase(phi: np.ndarray, kx: np.ndarray, ky: np.ndarray) -> np.ndarray:
    """Historical normalized-normal estimator retained only for regression tests."""
    px, py = spectral_grad(phi, kx, ky)
    mag = np.sqrt(px * px + py * py + 1e-10)
    nx, ny = px / mag, py / mag
    nxx, _ = spectral_grad(nx, kx, ky)
    _, nyy = spectral_grad(ny, kx, ky)
    return nxx + nyy


def curvature_from_phase(phi: np.ndarray, kx: np.ndarray, ky: np.ndarray) -> np.ndarray:
    """Level-set curvature from the Hessian identity.

    The earlier implementation differentiated a globally normalized normal field.
    With spectral derivatives that operation is nonlocal and a manufactured-circle
    test revealed severe grid-dependent contamination.  The Hessian identity below
    is evaluated directly from derivatives of ``phi`` and is verified separately by
    ``manufactured_circle_curvature_test.py``.
    """
    fh = np.fft.fft2(phi)
    px = np.fft.ifft2(1j * kx * fh).real
    py = np.fft.ifft2(1j * ky * fh).real
    pxx = np.fft.ifft2(-(kx * kx) * fh).real
    pyy = np.fft.ifft2(-(ky * ky) * fh).real
    pxy = np.fft.ifft2(-(kx * ky) * fh).real
    denom = (px * px + py * py + 1e-24) ** 1.5
    return (pxx * py * py - 2.0 * px * py * pxy + pyy * px * px) / denom


def energy(phi: np.ndarray, bx: np.ndarray, by: np.ndarray, nx: np.ndarray, ny: np.ndarray,
           eps: float, sigma: float, dx: float, c_b: float, c_n: float) -> float:
    # Finite differences are enough for a monotonic diagnostic.
    phix = (np.roll(phi, -1, 1) - np.roll(phi, 1, 1)) / (2.0 * dx)
    phiy = (np.roll(phi, -1, 0) - np.roll(phi, 1, 0)) / (2.0 * dx)
    w = 0.25 * (phi * phi - 1.0) ** 2
    e_phase = sigma * (0.5 * eps * (phix * phix + phiy * phiy) + w / eps)
    interface_weight = 0.5 * (1.0 - phi * phi) ** 2
    e_field = interface_weight * (0.5 * c_b * (bx * bx + by * by) + 0.5 * c_n * (nx * nx + ny * ny))
    return float((e_phase + e_field).sum() * dx * dx)


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    figdir = root / 'figures'
    datadir = root / 'data'
    figdir.mkdir(parents=True, exist_ok=True)
    datadir.mkdir(parents=True, exist_ok=True)
    n = 192
    length = 2.0
    dx = length / n
    eps = 0.042
    sigma = 1.0
    dt = 0.006
    steps = 2600
    output_every = 20

    # Coupling and source parameters, fixed for the complete benchmark.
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
    phi_initial = phi.copy()
    target_mean = float(phi.mean())

    rho_s = (
        0.70 * gaussian_periodic(x, y, 0.36 * length, 0.50 * length, 0.055 * length, length)
        + 0.70 * gaussian_periodic(x, y, 0.64 * length, 0.50 * length, 0.055 * length, length)
        + 0.30 * gaussian_periodic(x, y, 0.50 * length, 0.50 * length, 0.080 * length, length)
    ) / (dx * dx)

    energies: list[float] = []
    residuals: list[float] = []

    for step in range(steps + 1):
        phix, phiy = spectral_grad(phi, kx, ky)
        gradmag = np.sqrt(phix * phix + phiy * phiy + 1e-12)
        interface_source = gradmag / (gradmag.mean() + 1e-12)

        # Normal source field: inward gradient toward singular-source density and cell content.
        u_source = rho_s + 0.65 * (phi + 1.0) / 2.0
        U = helmholtz_solve(u_source, k2, m_u2)
        Ux, Uy = spectral_grad(U, kx, ky)
        Nx, Ny = -Ux, -Uy

        # Tangential circulation: B = curl(psi e_z) = (d_y psi, -d_x psi).
        psi_source = beta_interface * interface_source
        psi = helmholtz_solve(psi_source, k2, m_psi2)
        psix, psiy = spectral_grad(psi, kx, ky)
        Bx, By = psiy, -psix

        b2 = Bx * Bx + By * By
        n2 = Nx * Nx + Ny * Ny
        pressure = c_b * b2 - c_n * n2
        pressure = (pressure - pressure.mean()) / (pressure.std() + 1e-12)

        if step % output_every == 0:
            energies.append(energy(phi, Bx, By, Nx, Ny, eps, sigma, dx, c_b, c_n))

        if step == steps:
            break

        # Semi-implicit, mean-preserving Allen-Cahn relaxation with reciprocal stress forcing.
        wprime = phi * (phi * phi - 1.0)
        interface_weight = (1.0 - phi * phi) / np.sqrt(2.0)
        nonlinear = -wprime / eps + force_scale * pressure * interface_weight
        nonlinear -= nonlinear.mean()  # preserve total phase volume
        phi_hat_new = (np.fft.fft2(phi) + dt * np.fft.fft2(nonlinear)) / (1.0 + dt * eps * k2)
        phi_new = np.fft.ifft2(phi_hat_new).real
        phi_new += target_mean - phi_new.mean()
        phi_new = np.clip(phi_new, -1.25, 1.25)
        residuals.append(float(np.sqrt(np.mean((phi_new - phi) ** 2)) / dt))
        phi = phi_new

    # Final diagnostics.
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
    p = (p_raw - p_raw.mean()) / (p_raw.std() + 1e-12)
    kappa = curvature_from_phase(phi, kx, ky)
    mask = np.abs(phi) < 0.18
    xfit = p[mask]
    yfit = sigma * kappa[mask]
    Xmat = np.column_stack([xfit, np.ones_like(xfit)])
    coef, *_ = np.linalg.lstsq(Xmat, yfit, rcond=None)
    pred = Xmat @ coef
    ss_res = float(np.sum((yfit - pred) ** 2))
    ss_tot = float(np.sum((yfit - yfit.mean()) ** 2))
    r2 = 1.0 - ss_res / (ss_tot + 1e-30)
    rmse = float(np.sqrt(np.mean((yfit - pred) ** 2)))

    div_b = spectral_grad(Bx, kx, ky)[0] + spectral_grad(By, kx, ky)[1]
    div_b_l2 = float(np.sqrt(np.mean(div_b * div_b)))
    b_l2 = float(np.sqrt(np.mean(b2)))
    normal_alignment = float(np.mean((Nx * phix + Ny * phiy)[mask] / (np.sqrt(n2[mask]) * gradmag[mask] + 1e-12)))
    tangential_alignment = float(np.mean((Bx * (-phiy) + By * phix)[mask] / (np.sqrt(b2[mask]) * gradmag[mask] + 1e-12)))

    wprime = phi * (phi * phi - 1.0)
    interface_weight = (1.0 - phi * phi) / np.sqrt(2.0)
    nonlinear_final = -wprime / eps + force_scale * p * interface_weight
    nonlinear_final -= nonlinear_final.mean()
    el_residual = eps * spectral_laplacian(phi, k2) + nonlinear_final
    el_residual_l2 = float(np.sqrt(np.mean(el_residual * el_residual)))
    el_scale = float(np.sqrt(np.mean((eps * spectral_laplacian(phi, k2)) ** 2)) + np.sqrt(np.mean(nonlinear_final ** 2)))

    metrics = {
        "grid": n,
        "iterations": steps,
        "dx": dx,
        "phase_mean_target": target_mean,
        "final_phase_mean": float(phi.mean()),
        "energy_initial": energies[0],
        "energy_final": energies[-1],
        "energy_relative_change": (energies[-1] - energies[0]) / energies[0],
        "final_relaxation_residual": residuals[-1],
        "divB_L2": div_b_l2,
        "B_L2": b_l2,
        "relative_divB": div_b_l2 / (b_l2 + 1e-30),
        "normal_alignment_with_interface_normal": normal_alignment,
        "tangential_alignment_with_interface_tangent": tangential_alignment,
        "stress_curvature_fit_slope": float(coef[0]),
        "stress_curvature_fit_intercept": float(coef[1]),
        "stress_curvature_R2": r2,
        "stress_curvature_RMSE": rmse,
        "EL_residual_L2": el_residual_l2,
        "EL_relative_residual": el_residual_l2 / (el_scale + 1e-30),
        "interface_pixels": int(mask.sum()),
    }
    (datadir / "prototype_metrics.json").write_text(json.dumps(metrics, indent=2))
    np.savez_compressed(datadir / "prototype_fields.npz", phi_initial=phi_initial, phi=phi, U=U, psi=psi, Bx=Bx, By=By, Nx=Nx, Ny=Ny, p=p, kappa=kappa)

    # Figure 1: initial and final reciprocal foam state.
    fig, axes = plt.subplots(1, 4, figsize=(17.5, 4.5), constrained_layout=True)
    axes[0].imshow(phi_initial, origin="lower", extent=[0, length, 0, length], cmap="coolwarm", vmin=-1, vmax=1)
    axes[0].contour(x, y, phi_initial, levels=[0], colors="k", linewidths=1.3)
    axes[0].set_title("Initial two-cell foam")
    axes[0].set_xlabel("x")
    axes[0].set_ylabel("y")

    im0 = axes[1].imshow(phi, origin="lower", extent=[0, length, 0, length], cmap="coolwarm", vmin=-1, vmax=1)
    axes[1].contour(x, y, phi, levels=[0], colors="k", linewidths=1.4)
    axes[1].set_title("Relaxed merged cell")
    axes[1].set_xlabel("x")
    axes[1].set_ylabel("y")
    fig.colorbar(im0, ax=axes[1], fraction=0.046, pad=0.04, label=r"$\phi$")

    axes[2].contourf(x, y, U, levels=30, cmap="viridis")
    skip = 9
    axes[2].quiver(x[::skip, ::skip], y[::skip, ::skip], Nx[::skip, ::skip], Ny[::skip, ::skip], color="white", scale=55)
    axes[2].contour(x, y, phi, levels=[0], colors="black", linewidths=1.2)
    axes[2].set_title(r"Source-normal field $-\nabla U$")
    axes[2].set_xlabel("x")
    axes[2].set_ylabel("y")

    speed = np.sqrt(b2)
    axes[3].contourf(x, y, speed, levels=30, cmap="magma")
    axes[3].streamplot(grid, grid, Bx, By, color="white", density=1.3, linewidth=0.7, arrowsize=0.7)
    axes[3].contour(x, y, phi, levels=[0], colors="cyan", linewidths=1.2)
    axes[3].set_title(r"Tangential circulation $\nabla^\perp\psi$")
    axes[3].set_xlabel("x")
    axes[3].set_ylabel("y")

    fig.savefig(figdir / "prototype_final_state.png", dpi=220)
    plt.close(fig)

    # Figure 2: convergence and normal-stress diagnostics.
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), constrained_layout=True)
    it_axis = np.arange(len(energies)) * output_every
    axes[0].plot(it_axis, energies)
    axes[0].set_xlabel("Optimization iteration")
    axes[0].set_ylabel("Reduced energy")
    axes[0].set_title("Static energy descent")
    axes[0].grid(alpha=0.25)

    res_axis = np.arange(len(residuals))
    axes[1].semilogy(res_axis, np.maximum(residuals, 1e-14))
    axes[1].set_xlabel("Optimization iteration")
    axes[1].set_ylabel("Phase relaxation residual")
    axes[1].set_title(f"Final E-L relative residual = {metrics['EL_relative_residual']:.2e}")
    axes[1].grid(alpha=0.25)

    if xfit.size > 5000:
        idx = np.linspace(0, xfit.size - 1, 5000, dtype=int)
        xs, ys = xfit[idx], yfit[idx]
    else:
        xs, ys = xfit, yfit
    axes[2].scatter(xs, ys, s=4, alpha=0.22)
    xx = np.linspace(float(xfit.min()), float(xfit.max()), 200)
    axes[2].plot(xx, coef[0] * xx + coef[1], linewidth=2)
    axes[2].set_xlabel("Reciprocal stress proxy")
    axes[2].set_ylabel(r"$\sigma\kappa$")
    axes[2].set_title(f"Sharp-interface diagnostic: $R^2={r2:.3f}$")
    axes[2].grid(alpha=0.25)
    fig.savefig(figdir / "prototype_diagnostics.png", dpi=220)
    plt.close(fig)

    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
