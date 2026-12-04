"""Rebuild the late-control maps from discrete face balances on the finite slab.

Only external dependencies: NumPy, SciPy, mpmath.  Run with one BLAS thread.
"""
from fractions import Fraction
from pathlib import Path
import csv
import json

import mpmath as mp
import numpy as np
from scipy import sparse
from scipy.linalg import svdvals
from scipy.sparse.linalg import splu


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "data"
CENTRAL_N = [6, 10, 14, 18, 50, 98, 202, 1026, 2050, 4098]
UPWIND_N = [6, 10, 14, 18, 50, 98, 202]
MESHES = [(6, 6), (10, 10), (14, 14), (6, 18), (10, 50), (14, 98)]


def write_csv(name, rows):
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def windows(N):
    if N % 4 != 2:
        raise ValueError("both inner physical window edges must be dual faces")
    m = (N - 2) // 4
    return np.arange(m+1), np.arange(N-m, N+1)


def mass(N):
    w = np.full(N+1, 1/N)
    w[[0, -1]] *= .5
    return w


def central_uniform_matrix(N):
    # In the uniform mode all spatial flux differences vanish. Assemble
    # tau faces first, including both one-sided endpoint reconstructions.
    row, col, val = [], [], []
    for n in range(N):
        if n == 0:
            nodes, coeff = [0, 1, 2], [3, 6, -1]
        elif n == N-1:
            nodes, coeff = [N-2, N-1, N], [-1, 6, 3]
        else:
            nodes, coeff = [n-1, n, n+1, n+2], [-1, 5, 5, -1]
        for k, c in zip(nodes, coeff):
            row.extend([n, n+1])
            col.extend([k, k])
            val.extend([c/8, -c/8])
    row.append(N); col.append(N); val.append(1.)
    return sparse.csc_matrix((val, (row, col)), shape=(N+1, N+1))


def response_from_rows(J, N):
    # Retain every later time coordinate, solved in chunks. No inverse.
    past, future = windows(N)
    w = mass(N)
    lu = splu(J)
    K = np.empty((len(past), len(future)), dtype=J.dtype)
    worst_residual = 0.
    abs_row_sum = float(np.abs(J).sum(axis=1).max())
    for start in range(0, len(future), 32):
        active = future[start:start+32]
        forcing = np.zeros((N+1, len(active)), dtype=J.dtype)
        forcing[active, np.arange(len(active))] = np.sqrt(w[active])
        state = lu.solve(forcing)
        K[:, start:start+len(active)] = np.sqrt(w[past, None])*state[past]
        residual = np.max(np.abs(J @ state-forcing), axis=0)
        denominator = (abs_row_sum*np.max(np.abs(state), axis=0)
                       + np.sqrt(w[active]))
        worst_residual = max(worst_residual, float(np.max(residual/denominator)))
    scaled = np.max(np.abs(K))
    if scaled == 0:
        raise ArithmeticError("numerical zero in weighted response")
    singular = svdvals(K/scaled, check_finite=False)*scaled
    return float(singular[0]), float(singular[1]), worst_residual


def central_series():
    rows = []
    for N in CENTRAL_N:
        norm, sigma2, residual = response_from_rows(central_uniform_matrix(N), N)
        rows.append(dict(N=N, weighted_block_gain=norm, second_singular_value=sigma2,
                         N_times_excess_over_eighth=N*(norm-.125),
                         normalized_row_residual=residual))
    return rows


def upwind_exact(N):
    # Integrate temporal faces from zero incoming flux, retaining U_N as
    # a solved consequence of the final balance. In the remaining system
    # U_0+U_1=2F_0, -U_{n-1}+4U_n+U_{n+1}=4F_n and U_N=sum w_l f_l.
    # Each RHS here is an exactly unit *integrated* load on one future cell.
    past, future = windows(N)
    pivots = [Fraction(1)]
    for n in range(1, N):
        pivots.append(4+1/pivots[-1])
    columns = []
    for ell in future:
        rhs = [Fraction(0)]*N
        for n in range(1, N):
            rhs[n] = 4*int(n>=ell)+rhs[n-1]/pivots[n-1]
        solution = [Fraction(0)]*N+[Fraction(1)]
        for n in range(N-1, -1, -1):
            solution[n] = (rhs[n]-solution[n+1])/pivots[n]
        # All reconstructed face fluxes must equal the cumulative integrated
        # load exactly, including the first and last balances.
        assert (solution[0]+solution[1])/2 == 0
        assert all(-solution[n-1]+4*solution[n]+solution[n+1] == 4*int(n>=ell)
                   for n in range(1, N))
        columns.append(solution[:len(past)])
    # Rank-one certificate: exact rational minors against a nonzero pivot.
    pivot = columns[0][0]
    assert pivot and all(pivot*v==c[0]*columns[0][i]
                         for c in columns for i, v in enumerate(c))
    # When rank is one, Frobenius and spectral norms coincide. Weight each
    # input/output using its physical cell measure, keeping their product exact.
    weights = [Fraction(1,N)]*(N+1)
    weights[0] = weights[N] = Fraction(1, 2*N)
    sigma_sq = sum(weights[int(j)]*sum(weights[i]*v*v for i,v in enumerate(c))
                   for j,c in zip(future, columns))
    with mp.workdps(90):
        norm = mp.sqrt(mp.mpf(sigma_sq.numerator)/sigma_sq.denominator)
        p = mp.sqrt(5)-2
        b = -1/p
        t = p/b
        gamma, eta = -(1+b)/(1+p), (1-b)/(1-p)
        worst_relative = mp.mpf(0)
        for j, col in zip(future.tolist(), columns):
            for n, value in enumerate(col):
                exact = mp.mpf(value.numerator)/value.denominator
                predicted = ((1-p)/(b-p)*b**(n+1-j)
                             * (1+gamma*t**n)*(1-eta*t**(N+1-j))/(1+gamma*t**N))
                worst_relative = max(worst_relative, abs(predicted/exact-1))
        if worst_relative > mp.mpf("1e-80"):
            raise ArithmeticError("Independent exact rows and Green entries disagree.")
        return dict(N=N, weighted_block_gain=mp.nstr(norm, 40),
                    normalized_N_gain_over_p_halfpower=mp.nstr(N*norm/p**(N//2), 40),
                    exact_rank=1, all_face_residuals_exactly_zero=True,
                    max_relative_Green_entry_discrepancy_at_90_digits=mp.nstr(worst_relative, 7))


def modal_matrix(M, N, k, scheme):
    # Direct design-matrix LSQ from the 8 (interior) or 5 (endpoint)
    # neighboring nodal offsets; columns of eye are individual temporal
    # unknowns. Apply the literal face reconstruction at a spatial Fourier
    # node. Spatial Fourier factors multiply values at neighboring nodes.
    eye = np.eye(N+1, dtype=complex)
    phase = np.exp(2j*np.pi*k/M)
    dx = np.empty_like(eye); dt = np.empty_like(eye)
    for n in range(N+1):
        offsets = [(j, l) for l in (-1, 0, 1) for j in (-1, 0, 1)
                   if (j or l) and 0<=n+l<=N]
        design = np.array(offsets, dtype=float)
        neighbor = np.array([(phase**j)*eye[n+l]-eye[n] for j,l in offsets])
        dx[n], dt[n] = np.linalg.solve(design.T @ design, design.T @ neighbor)
    h, d, a, D = 1/M, 1/N, 1., .01
    left = eye+dx/2
    right = phase*(eye-dx/2)
    xflux = a*left - D/h*((1+phase)*dx/2 + (4/3)*(right-left))
    tflux = eye[:-1]+dt[:-1]/2
    if scheme == "central":
        tflux = (tflux+eye[1:]-dt[1:]/2)/2
    all_tflux = np.vstack((np.zeros(N+1), tflux, eye[-1]))
    return sparse.csc_matrix(np.diff(all_tflux, axis=0)
                             + mass(N)[:, None]*(1-1/phase)*xflux/h)


def spatial_series():
    records = []
    for M,N in MESHES:
        for scheme in ("upwind","central"):
            per_mode = []
            for k in range(M):  # sign-reflected modes are computed separately
                gain, sigma2, err = response_from_rows(modal_matrix(M,N,k,scheme), N)
                per_mode.append(dict(M=M, N=N, scheme=scheme, spatial_index=k,
                                     weighted_block_gain=gain,
                                     second_singular_value=sigma2,
                                     normalized_row_residual=err))
            assert np.argmax([r["weighted_block_gain"] for r in per_mode])==0
            records.extend(per_mode)
    return records


def root_sample():
    # Reconstruct z^2 times the interior face-divergence symbol using its
    # three separate flux contributions. The positive grid matches the
    # original study; solve each of its reflected angles independently.
    angles = np.unique(np.r_[np.linspace(0., np.pi, 121), 1., 2*np.pi/3, np.pi/2])
    parameters = [0., .001, .1, .5, .75, 1., 2., 5., 10., 100., 1000.]
    samples = 0
    maximum, maximum_negative = -1., -1.
    maximizing_theta = None
    pair_error = 0.
    for theta in angles:
        for co in parameters:
            for fo in parameters:
                values = []
                for angle in (theta, -theta):
                    sine = np.sin(angle)
                    b = (1+2*np.cos(angle))/12
                    # Coefficients in ascending powers of z.
                    time = np.array([b, -1-b, 1-b, b])
                    adv = ((1-np.exp(-1j*angle))
                           *np.array([0., 1j*sine/6, 1+1j*sine/6, 1j*sine/6]))
                    d = -sine**2/9
                    diff = np.array([0., d, (16/3)*np.sin(angle/2)**2+d, d])
                    poly = time+co*adv+fo*diff
                    if theta == 2*np.pi/3:
                        poly[0] = 0
                    if (theta == np.pi/2 and co == 0 and fo == .75
                            or theta == 2*np.pi/3 and co == fo == 0):
                        poly[-1] = 0
                    # A missing leading coefficient is a projective zero
                    # of the reciprocal-root polynomial (a root at infinity).
                    reciprocal = (1/np.max(np.abs(np.roots(poly[::-1])))
                                  if poly[-1] else 0.)
                    values.append(reciprocal)
                if values[0] > maximum:
                    maximum = values[0]
                    maximizing_theta = theta
                maximum_negative = max(maximum_negative, values[1])
                pair_error = max(pair_error, abs(values[0]-values[1]))
                samples += 1
    assert maximizing_theta == 0 and pair_error < 2e-13
    return dict(nonnegative_angle_parameter_triples=samples,
                reflected_computations_including_zero=samples,
                max_reciprocal_exterior_root_magnitude=float(maximum),
                attaining_nonnegative_theta=float(maximizing_theta),
                exterior_root_magnitude_at_attaining_angle=float(1/maximum),
                max_reflected_reciprocal=float(maximum_negative),
                max_paired_reciprocal_discrepancy=float(pair_error),
                scope="sample maximum; exact zero-mode exterior root is -(2+sqrt(5))")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    up = [upwind_exact(N) for N in UPWIND_N]
    write_csv("upwind_exact_blocks.csv", up)
    central = central_series()
    write_csv("central_large_blocks.csv", central)
    (OUT / "signed_root_check.json").write_text(json.dumps(root_sample(), indent=2)+"\n")
    spatial = spatial_series()
    write_csv("spatial_modal_gains.csv", spatial)
    for row in up:
        print("upwind",row["N"],row["normalized_N_gain_over_p_halfpower"])
    for row in central:
        print("central",row["N"],row["weighted_block_gain"],row["N_times_excess_over_eighth"])


if __name__ == "__main__":
    main()
