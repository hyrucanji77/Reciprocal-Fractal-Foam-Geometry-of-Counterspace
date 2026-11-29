#!/usr/bin/env python3
"""Manufactured diffuse-circle verification for the curvature operator.

The exact zero level set of
    phi(x,y)=tanh((R-r)/(sqrt(2)*eps))
is the circle r=R.  The script reconstructs that contour, samples the
Hessian-based spectral curvature used by the prototype, and compares the
result with the exact inward curvature -1/R and inward normal.

This is a numerical verification test, not a physical-model test.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from reciprocal_foam_2d_prototype import fft_wavenumbers, spectral_grad, curvature_from_phase, legacy_curvature_from_phase


def bilinear_periodic(field: np.ndarray, pts: np.ndarray, length: float) -> np.ndarray:
    n = field.shape[0]
    dx = length / n
    fx = (np.mod(pts[:, 0], length) / dx) - 0.5
    fy = (np.mod(pts[:, 1], length) / dx) - 0.5
    i0 = np.floor(fx).astype(int)
    j0 = np.floor(fy).astype(int)
    tx = fx - i0
    ty = fy - j0
    i1 = i0 + 1
    j1 = j0 + 1
    i0 %= n; i1 %= n; j0 %= n; j1 %= n
    f00 = field[j0, i0]
    f10 = field[j0, i1]
    f01 = field[j1, i0]
    f11 = field[j1, i1]
    return ((1-tx)*(1-ty)*f00 + tx*(1-ty)*f10 + (1-tx)*ty*f01 + tx*ty*f11)


def longest_zero_contour(x: np.ndarray, y: np.ndarray, phi: np.ndarray) -> np.ndarray:
    fig, ax = plt.subplots(figsize=(3, 3))
    cs = ax.contour(x, y, phi, levels=[0.0])
    segs = cs.allsegs[0]
    plt.close(fig)
    if not segs:
        raise RuntimeError("No zero contour found")
    return max(segs, key=len)


def run_case(n: int, *, length: float, radius: float, eps: float) -> dict[str, float | int]:
    dx = length / n
    grid = (np.arange(n) + 0.5) * dx
    x, y = np.meshgrid(grid, grid, indexing="xy")
    cx = cy = 0.5 * length
    r = np.sqrt((x-cx)**2 + (y-cy)**2)
    phi = np.tanh((radius-r)/(np.sqrt(2.0)*eps))
    kx, ky, _ = fft_wavenumbers(n, length)
    px, py = spectral_grad(phi, kx, ky)
    kappa = curvature_from_phase(phi, kx, ky)
    kappa_legacy = legacy_curvature_from_phase(phi, kx, ky)

    pts = longest_zero_contour(x, y, phi)
    rv = np.sqrt((pts[:,0]-cx)**2 + (pts[:,1]-cy)**2)
    kap = bilinear_periodic(kappa, pts, length)
    kap_legacy = bilinear_periodic(kappa_legacy, pts, length)
    gx = bilinear_periodic(px, pts, length)
    gy = bilinear_periodic(py, pts, length)
    gnorm = np.sqrt(gx*gx + gy*gy) + 1e-30
    nx = gx/gnorm; ny = gy/gnorm
    exact_nx = -(pts[:,0]-cx)/rv
    exact_ny = -(pts[:,1]-cy)/rv
    normal_dot = nx*exact_nx + ny*exact_ny
    exact_kappa = -1.0/radius
    err = kap-exact_kappa
    err_legacy = kap_legacy-exact_kappa

    dif = np.diff(np.vstack([pts, pts[0]]), axis=0)
    perimeter = float(np.sqrt((dif*dif).sum(axis=1)).sum())

    return {
        "grid": n,
        "dx": dx,
        "eps": eps,
        "eps_over_h": eps/dx,
        "radius_exact": radius,
        "radius_mean_reconstructed": float(rv.mean()),
        "radius_relative_bias": float((rv.mean()-radius)/radius),
        "radius_relative_rmse": float(np.sqrt(np.mean((rv-radius)**2))/radius),
        "perimeter_relative_error": float((perimeter-2*np.pi*radius)/(2*np.pi*radius)),
        "curvature_exact": exact_kappa,
        "curvature_mean": float(kap.mean()),
        "curvature_relative_bias": float((kap.mean()-exact_kappa)/abs(exact_kappa)),
        "curvature_relative_rmse": float(np.sqrt(np.mean(err*err))/abs(exact_kappa)),
        "legacy_curvature_relative_rmse": float(np.sqrt(np.mean(err_legacy*err_legacy))/abs(exact_kappa)),
        "curvature_relative_max_error": float(np.max(np.abs(err))/abs(exact_kappa)),
        "normal_mean_dot": float(normal_dot.mean()),
        "normal_min_dot": float(normal_dot.min()),
        "contour_points": int(len(pts)),
    }


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser()
    p.add_argument("--grids", nargs="+", type=int, default=[96,128,192,240,320,384])
    p.add_argument("--length", type=float, default=2.0)
    p.add_argument("--radius", type=float, default=0.4)
    p.add_argument("--eps", type=float, default=0.042)
    p.add_argument("--output", type=Path, default=root/"data"/"manufactured_circle_curvature.csv")
    p.add_argument("--json", type=Path, default=root/"data"/"manufactured_circle_curvature.json")
    p.add_argument("--figure", type=Path, default=root/"figures"/"manufactured_circle_curvature.png")
    args = p.parse_args()

    rows = [run_case(n, length=args.length, radius=args.radius, eps=args.eps) for n in args.grids]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.figure.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader(); writer.writerows(rows)
    args.json.write_text(json.dumps(rows, indent=2), encoding="utf-8")

    ns = np.array([r["grid"] for r in rows])
    ecurv = np.array([r["curvature_relative_rmse"] for r in rows])
    erad = np.array([r["radius_relative_rmse"] for r in rows])
    fig, ax = plt.subplots(figsize=(6.2,4.2), constrained_layout=True)
    ax.loglog(ns, ecurv, "o-", label="curvature relative RMSE")
    ax.loglog(ns, erad, "s-", label="interface-radius relative RMSE")
    ax.set_xlabel("grid size N")
    ax.set_ylabel("relative error")
    ax.set_title("Manufactured diffuse-circle verification")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.savefig(args.figure, dpi=220)
    plt.close(fig)

    for row in rows:
        print(row)
    print(f"Wrote {args.output}, {args.json}, {args.figure}")

if __name__ == "__main__":
    main()
