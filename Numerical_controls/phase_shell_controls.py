"""Manufactured cochain and Fourier-shell diagnostics. All quantities are dimensionless."""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def forward_edges(values):
    """Exact angular differences of a circle-valued field, measured in turns."""
    edges = []
    for axis in range(3):
        end = np.roll(values, -1, axis=axis)
        edges.append(np.angle(end * values.conj()) / (2 * np.pi))
    return edges


def phase_control(n_angle, winding):
    # r in [1,2] has physical boundary. The angular and axial directions are periodic.
    n_radius, n_axial = 5, 12
    radius = np.linspace(1, 2, n_radius)[:, None, None]
    phi = (np.arange(n_angle) * 2 * np.pi / n_angle)[None, :, None]
    z = (np.arange(n_axial) / n_axial)[None, None, :]
    phase = winding * phi + 0.1 * (radius - 1) * np.sin(phi) * np.cos(2 * np.pi * z)
    circle_values = np.exp(1j * phase)
    edges = forward_edges(circle_values)
    residuals = []
    for axis, other in combinations(range(3), 2):
        oriented_sum = (edges[axis] + np.roll(edges[other], -1, axis=axis)
                        - np.roll(edges[axis], -1, axis=other) - edges[other])
        # Radial edges starting at the outer cylinder do not belong to the mesh.
        valid = oriented_sum[:-1] if axis == 0 else oriented_sum
        residuals.append(np.max(np.abs(valid)))
    rotated_edges = forward_edges(np.exp(0.37j) * circle_values)
    phase_origin_change = max(np.max(np.abs(a - b)) for a, b in
                              zip((edges[0][:-1], *edges[1:]),
                                  (rotated_edges[0][:-1], *rotated_edges[1:])))
    return dict(n_angle=n_angle, n_radial_nodes=n_radius, n_axial=n_axial,
                imposed_winding=winding, max_face_coboundary=max(residuals),
                max_azimuthal_period_error=np.max(np.abs(edges[1].sum(axis=1) - winding)),
                max_axial_period=np.max(np.abs(edges[2].sum(axis=2))),
                max_change_under_phase_origin_shift=phase_origin_change)


def project_on_shell(field, modes, shell):
    return np.fft.ifft(np.where(np.abs(modes) == shell, np.fft.fft(field), 0.0)).real


def interpolate_periodically(field, x):
    index = (x % (2 * np.pi)) * len(field) / (2 * np.pi)
    cell = int(np.floor(index))
    fraction = index - cell
    return (1 - fraction) * field[cell % len(field)] + fraction * field[(cell + 1) % len(field)]


def shell_control(n_grid):
    period = 2 * np.pi
    volume = period ** 3
    x0 = period / 3
    grid = np.arange(n_grid) * period / n_grid
    modes = np.rint(np.fft.fftfreq(n_grid) * n_grid)
    # Cartesian Fourier carriers are separable. One FFT per nonconstant coordinate
    # gives the same shell projection as a three-dimensional FFT of the full field.
    u_x = np.cos(grid)                     # x component depends on y
    u_y = -np.cos(8 * (grid - x0))          # y component depends on x
    shell_fields = {shell: (project_on_shell(u_x, modes, shell),
                            project_on_shell(u_y, modes, shell)) for shell in (1, 8)}
    transfer = np.zeros((2, 2))
    for x, direction in ((x0, 1), (x0 + np.pi / 8, -1)):
        tangent = np.array([0.0, 0.0, direction])
        velocities = [np.array([interpolate_periodically(component_x, 0.0),
                                interpolate_periodically(component_y, x), 0.0])
                      for component_x, component_y in shell_fields.values()]
        # Each line closes over one z period. The integrand is constant on each line.
        for p, vp in enumerate(velocities):
            for q, vq in enumerate(velocities):
                transfer[p, q] += period / volume * np.dot(np.cross(tangent, vq), vp)
    exact = 2 * period / volume
    return dict(grid_per_axis=n_grid, source_shell=1, recipient_shell=8,
                forward=transfer[0, 1], reverse=transfer[1, 0], exact=exact,
                absolute_forward_error=abs(transfer[0, 1] - exact),
                skew_residual=np.max(np.abs(transfer + transfer.T)),
                diagonal_residual=np.max(np.abs(np.diag(transfer))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent / "data")
    directory = parser.parse_args().output_dir
    directory.mkdir(parents=True, exist_ok=True)
    phases = [phase_control(n, winding) for n in (16, 32, 64, 128)
              for winding in (-2, 0, 2)]
    write_rows(directory / "phase_periods.csv", phases)
    if any(max(row["max_face_coboundary"], row["max_azimuthal_period_error"],
               row["max_axial_period"], row["max_change_under_phase_origin_shift"])
           > 1e-13 for row in phases):
        raise AssertionError("The prescribed phase failed its period or closure check")
    shells = [shell_control(n) for n in (32, 64, 128, 256)]
    write_rows(directory / "shell_exchange.csv", shells)
    order = np.log2(shells[-2]["absolute_forward_error"] / shells[-1]["absolute_forward_error"])
    if not (1.98 < order < 2.02 and max(row["skew_residual"] for row in shells) < 1e-14):
        raise AssertionError("Shell exchange failed the interpolation order or skew check")


if __name__ == "__main__":
    main()
