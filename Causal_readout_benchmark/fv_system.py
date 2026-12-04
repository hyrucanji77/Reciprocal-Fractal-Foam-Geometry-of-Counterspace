"""Nishikawa (2026), Eqs. (2.2)--(2.9), on a uniform periodic spatial grid.

Matrices and residuals use the time-integrated balance *per unit spatial
measure*. Multiply by h to obtain an integrated space--time cell balance.
The input value at t=0 is an incoming numerical flux; the nodal value is
unknown. Both schemes use the same exterior temporal fluxes.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


def time_weights(N, dt):
    """Return nodal temporal dual widths for N intervals of size dt."""
    if N < 2 or dt <= 0:
        raise ValueError("at least two time intervals and dt>0 are required")
    weights = np.full(N + 1, float(dt))
    weights[[0, -1]] *= 0.5
    return weights


def _check_grid(h, a, D, scheme):
    if h <= 0 or a < 0 or D < 0:
        raise ValueError("the tested reference operator requires h>0, a>=0, D>=0")
    if scheme not in ("upwind", "central"):
        raise ValueError("scheme must be 'upwind' or 'central'")


def mode_matrix(theta, N, h, dt, a, D, scheme="upwind"):
    """CSC operator J(theta) for U(n) exp(i*j*theta).

    Right side w*f + e0*u_init; solution includes BOTH temporal endpoints.
    Spatial periodicity permits a Fourier transform; no time periodicity
    or time marching is used. 'central' changes only internal time fluxes.
    """
    _check_grid(h, a, D, scheme)
    widths = time_weights(N, dt) / dt
    levels = N + 1
    eye = sparse.eye(levels, format="csr")
    sin_theta = np.sin(theta)
    average_x = (1.0 + 2.0 * np.cos(theta)) / 3.0
    # h*u_x = i*sin(theta) times the average across available time levels.
    mean_weights = np.full(levels, 1.0 / 3.0)
    mean_weights[[0, -1]] = 0.5
    time_sum = sparse.diags([np.ones(N), np.ones(levels), np.ones(N)],
                            [-1, 0, 1], format="csr")
    gx = (1j * sin_theta) * (sparse.diags(mean_weights) @ time_sum)
    # dt*u_t: interior uses the mean of three centered time differences.
    # The intercept of each one-sided LSQ fit is the local *node* value.
    lower = np.full(N, -0.5 * average_x)
    upper = np.full(N, 0.5 * average_x)
    lower[-1] = -average_x
    upper[0] = average_x
    diagonal = np.zeros(levels)
    diagonal[0], diagonal[-1] = -1.0, 1.0
    gt = sparse.diags([lower, diagonal, upper], [-1, 0, 1], format="csr")

    time_faces = (eye + 0.5 * gt)[:-1]
    if scheme == "central":
        time_faces = 0.5 * (time_faces + (eye - 0.5 * gt)[1:])
    # Each interior face appears positively below and negatively above.
    face_difference = sparse.diags([np.ones(N), -np.ones(N)], [0, -1],
                                    shape=(levels, N), format="csr")
    boundary = np.zeros(levels)
    boundary[-1] = 1.0
    temporal = face_difference @ time_faces + sparse.diags(boundary)

    # Difference of periodic reconstructed advective + alpha-damped diffusive
    # fluxes. expm1 avoids cancellation in 1-exp(-i*theta) for long waves.
    adv = -np.expm1(-1j * theta)
    Co, Fo = a * dt / h, D * dt / h**2
    spatial = Co * adv * (eye + 0.5 * gx)
    spatial += Fo * ((16.0 / 3.0) * np.sin(theta / 2)**2 * eye
                     + (1j * sin_theta / 3.0) * gx)
    matrix = (temporal + sparse.diags(widths) @ spatial).tocsc()
    matrix.eliminate_zeros()
    return matrix


def solve_grid(initial, forcing, h, dt, a, D, scheme="upwind"):
    """Solve real periodic data. forcing is a *density*, shape (N+1,M)."""
    initial, forcing = np.asarray(initial), np.asarray(forcing)
    if forcing.ndim != 2 or initial.shape != (forcing.shape[1],):
        raise ValueError("expected initial (M,) and forcing (N+1,M)")
    if np.iscomplexobj(initial) or np.iscomplexobj(forcing):
        raise ValueError("solve_grid uses real physical input arrays")
    N, M = forcing.shape[0] - 1, forcing.shape[1]
    rhs = time_weights(N, dt)[:, None] * np.fft.rfft(forcing, axis=1)
    rhs[0] += np.fft.rfft(initial)
    coeff = np.empty_like(rhs)
    for k, theta in enumerate(2.0 * np.pi * np.arange(rhs.shape[1]) / M):
        matrix = mode_matrix(theta, N, h, dt, a, D, scheme)
        coeff[:, k] = splu(matrix).solve(rhs[:, k])
    return np.fft.irfft(coeff, n=M, axis=1)


def physical_balance(U, initial, forcing, h, dt, a, D, scheme="upwind"):
    """Evaluate w*(R-f) from physical nodal gradients and face fluxes.

    Operates directly on real or complex nodal values without building or
    using a Fourier matrix. The sum over (space,time), multiplied by h,
    is total final mass minus input mass minus supplied integrated forcing.
    """
    _check_grid(h, a, D, scheme)
    U, initial, forcing = np.asarray(U), np.asarray(initial), np.asarray(forcing)
    if U.ndim != 2 or forcing.shape != U.shape or initial.shape != (U.shape[1],):
        raise ValueError("inconsistent grid, inflow, and forcing shapes")
    widths = time_weights(U.shape[0] - 1, dt)[:, None]
    left, right = np.roll(U, 1, axis=1), np.roll(U, -1, axis=1)
    center_dx = (right - left) / (2.0 * h)
    mean_x = (left + U + right) / 3.0
    dtype = np.result_type(U, float)
    gx = np.empty(U.shape, dtype=dtype)
    gt = np.empty_like(gx)
    gx[1:-1] = (center_dx[:-2] + center_dx[1:-1] + center_dx[2:]) / 3.0
    gx[0] = (center_dx[0] + center_dx[1]) / 2.0
    gx[-1] = (center_dx[-2] + center_dx[-1]) / 2.0
    gt[1:-1] = (mean_x[2:] - mean_x[:-2]) / (2.0 * dt)
    gt[0] = (mean_x[1] - U[0]) / dt
    gt[-1] = (U[-1] - mean_x[-2]) / dt
    left_state = U + 0.5 * h * gx
    right_state = right - 0.5 * h * np.roll(gx, -1, axis=1)
    face_gradient = (0.5 * (gx + np.roll(gx, -1, axis=1))
                     + (4.0 / (3.0 * h)) * (right_state - left_state))
    space_flux = a * left_state - D * face_gradient
    internal = U[:-1] + 0.5 * dt * gt[:-1]
    if scheme == "central":
        internal = 0.5 * (internal + U[1:] - 0.5 * dt * gt[1:])
    time_flux = np.vstack((initial, internal, U[-1]))
    return (np.diff(time_flux, axis=0) + widths
            * ((space_flux - np.roll(space_flux, 1, axis=1)) / h - forcing))


def fourier_coefficients(theta, Co, Fo):
    """Coefficients in descending powers of z of z^2 * Eq. (2.10).

    Keep four slots. A vanishing leading slot signals reduced degree rather
    than a finite amplification factor of arbitrarily large magnitude.
    """
    sine = np.sin(theta)
    A = (1.0 + 2.0 * np.cos(theta)) / 12.0
    adv = -np.expm1(-1j * theta)
    C0 = Co * adv + Fo * (16.0 / 3.0) * np.sin(0.5 * theta)**2
    C1 = Co * adv * (1j * sine / 6.0) - Fo * sine**2 / 9.0
    return np.array([A+C1, 1-A+C1+C0, -(1+A)+C1, A])
