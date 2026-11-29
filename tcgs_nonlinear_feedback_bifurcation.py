"""V10.4: local nonlinear branches of the registered periodic feedback model.

The positive-floor constitutive flux retains the declared external gradient.
The readout receives only the mean-zero perturbation.  All steady solutions
are computed in exact invariant stripe/square subspaces of the 3D problem.
Stability refers to the stated numerical Picard iteration, never physical time.
Prior engines and outputs are imported/read only and never overwritten.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy import linalg, optimize
from scipy.special import lambertw
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STEM = "tcgs_nonlinear_feedback_bifurcation"
ENGINE_NAME = "tcgs_v10_complete_geometry_verification.py"
ENGINE_SHA256 = "93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e"
A_STAR = 0.13270503772713213
U_STAR = 0.1706249626380529
BETA, DELTA, Y_EXTERNAL, NU, G = .45, 1e-4, 1.8, .05, 1.
LENGTH = 2*np.pi
VOLUME = LENGTH**3
P_EXTERNAL = np.array([0., 0., -Y_EXTERNAL*A_STAR])
AMPLITUDES = (5e-4, 1e-3, 2e-3, 4e-3, 6e-3)
COEFFICIENT_AMPLITUDES = (4e-3, 2e-3, 1e-3, 5e-4, 2.5e-4)
COEFFICIENT_DISCRETIZATIONS = ((6, 25), (8, 33))
BRANCH_DISCRETIZATIONS = ((10, 41), (14, 65))


def mu_derivative(y):
    exponential = np.exp(-y-BETA*y**3)
    return (DELTA+(1-DELTA)*(-np.expm1(-y-BETA*y**3)),
            (1-DELTA)*(1+3*BETA*y*y)*exponential)


MU_E, MU_PRIME_E = map(float, mu_derivative(Y_EXTERNAL))
LAMBDA_STAR = U_STAR*VOLUME*MU_E/(4*np.pi*G)
LAMBDA_C = -float(lambertw(-NU*LAMBDA_STAR, 0).real)/NU
T_CRITICAL = NU*LAMBDA_C
ALPHA = -np.exp(-T_CRITICAL)*(1-T_CRITICAL)/(VOLUME*U_STAR)


def rms(a):
    return float(np.sqrt(np.mean(np.abs(a)**2)))


def write_json(path, data):
    def native(value):
        if isinstance(value, np.generic):
            return value.item()
        raise TypeError(type(value).__name__)
    path.write_text(json.dumps(data, indent=2, allow_nan=False, default=native)+"\n")


class PlaneGrid:
    """Exact z-independent reduction; Fourier evaluation remains periodic."""
    def __init__(self, n):
        if n % 2 == 0:
            raise ValueError("Odd grids are required.")
        self.n = n
        axis = np.arange(n)*LENGTH/n
        self.x, self.y = np.meshgrid(axis, axis, indexing="ij")
        modes = np.fft.fftfreq(n, d=1/n)
        self.kx, self.ky = np.meshgrid(modes, modes, indexing="ij")
        self.q = self.kx**2+self.ky**2

    def derivative(self, values, axis):
        wave = self.kx if axis == 0 else self.ky
        return np.fft.ifft2(1j*wave*np.fft.fft2(values))

    def gradient(self, values):
        spectrum = np.fft.fft2(values)
        return tuple(np.fft.ifft2(1j*k*spectrum) for k in (self.kx, self.ky))

    def hessian(self, values):
        spectrum = np.fft.fft2(values)
        return tuple(np.fft.ifft2(-k*spectrum) for k in
                     (self.kx**2, self.kx*self.ky, self.ky**2))

    def divergence(self, vx, vy):
        return np.fft.ifft2(1j*self.kx*np.fft.fft2(vx)+1j*self.ky*np.fft.fft2(vy))

    def heat(self, values, lam, nz=0):
        return np.fft.ifft2(np.exp(-NU*lam*(self.q+nz*nz))*np.fft.fft2(values))

    def fields(self, u, lam):
        gx, gy = (v.real for v in self.gradient(u))
        y = np.sqrt(P_EXTERNAL[2]**2+gx*gx+gy*gy)/A_STAR
        mu, dmu = mu_derivative(y)
        aop = -self.divergence(mu*gx, mu*gy).real
        phi0 = -u/U_STAR
        shift = float(phi0.max())
        weight = np.exp((phi0-shift)/(2*NU))
        psi = self.heat(weight, lam).real
        if psi.min() <= 64*np.finfo(float).eps*psi.max():
            raise ArithmeticError("Heat field failed the registered roundoff screen.")
        phi = shift+2*NU*np.log(psi)
        cxx, cxy, cyy = (v.real for v in self.hessian(phi))
        hxx, hxy, hyy = 1+lam*cxx, lam*cxy, 1+lam*cyy
        rho = hxx*hyy-hxy*hxy
        min_eigen = min(1., float(np.min(.5*(hxx+hyy-np.sqrt((hxx-hyy)**2+4*hxy*hxy)))))
        if min_eigen <= 0:
            raise ArithmeticError("Convex Hessian failed the registered positivity screen.")
        residual = aop/(4*np.pi*G)-(rho-1)/VOLUME
        return dict(u=u, lam=lam, gx=gx, gy=gy, mu=mu, dmu=dmu, y=y,
                    aop=aop, weight=weight, psi=psi, phi=phi, rho=rho,
                    cxx=cxx, cxy=cxy, cyy=cyy, hxx=hxx, hxy=hxy, hyy=hyy,
                    minimum_hessian_eigenvalue=min_eigen, residual=residual)

    def tangent(self, fields, h, nz=0):
        """Exact derivatives for h(x,y) exp(i*nz*z); nz may be nonzero."""
        hx, hy = self.gradient(h)
        hz = 1j*nz*h
        p = (fields["gx"], fields["gy"], P_EXTERNAL[2])
        dot = p[0]*hx+p[1]*hy+p[2]*hz
        radial = fields["dmu"]/(A_STAR*A_STAR*fields["y"])
        flux = tuple(fields["mu"]*dh+radial*pj*dot for dh, pj in zip((hx, hy, hz), p))
        ja = -self.divergence(flux[0], flux[1])-1j*nz*flux[2]
        dc = -self.heat(fields["weight"]*h, fields["lam"], nz)/(U_STAR*fields["psi"])
        dcxx, dcxy, dcyy = self.hessian(dc)
        drho = fields["lam"]*(fields["hyy"]*dcxx+fields["hxx"]*dcyy
                 -2*fields["hxy"]*dcxy-fields["rho"]*(nz*nz)*dc)
        return ja, drho

    def lambda_derivative(self, fields):
        psil = np.fft.ifft2(-NU*self.q*np.fft.fft2(fields["psi"])).real
        cl = 2*NU*psil/fields["psi"]
        clxx, clxy, clyy = (v.real for v in self.hessian(cl))
        dhxx = fields["cxx"]+fields["lam"]*clxx
        dhxy = fields["cxy"]+fields["lam"]*clxy
        dhyy = fields["cyy"]+fields["lam"]*clyy
        return -(fields["hyy"]*dhxx+fields["hxx"]*dhyy-2*fields["hxy"]*dhxy)/VOLUME


class CosineBasis:
    def __init__(self, grid, kind, cutoff):
        self.grid, self.kind, self.cutoff = grid, kind, cutoff
        if kind == "stripe":
            self.modes = [(m, 0) for m in range(1, cutoff+1)]
        elif kind == "square":
            self.modes = [(m, n) for n in range(1, cutoff+1) for m in range(n+1)]
        else:
            raise ValueError(kind)
        values = []
        for m, n in self.modes:
            value = np.cos(m*grid.x)*np.cos(n*grid.y)
            if kind == "square" and m != n:
                value = value+np.cos(n*grid.x)*np.cos(m*grid.y)
            values.append(value)
        self.values = np.array(values)
        self.norms = np.mean(self.values*self.values, axis=(1, 2))
        self.q = np.array([m*m+n*n for m, n in self.modes], dtype=float)
        self.linear_scale = MU_E*self.q/(4*np.pi*G)

    def project(self, values):
        return np.einsum("aij,ij->a", self.values, values)/self.grid.n**2/self.norms

    def synthesize(self, coefficients):
        return np.einsum("a,aij->ij", coefficients, self.values)


def closed_coefficients():
    """Analytic Lyapunov--Schmidt coefficients, including quadratic slaving."""
    t, r = T_CRITICAL, np.exp(-T_CRITICAL)
    d = U_STAR**2*MU_PRIME_E/(2*MU_E*A_STAR*A_STAR*Y_EXTERNAL)
    second_self_h = r*(1-r*r)/(8*NU*(1-r**3))
    second_cross_h = LAMBDA_STAR/(2*(1-r))
    self_h = LAMBDA_STAR*(3*d/4+(1-r)*(1+r)**3/(32*NU**2*(1+r+r*r)))
    cross_h = LAMBDA_STAR*(d/2+t*r*(1-(1+2*t)*r*r)/(8*NU**2*(1-r)))
    gs = self_h/(VOLUME*U_STAR**3)
    gc = cross_h/(VOLUME*U_STAR**3)
    return dict(alpha=ALPHA, quadratic_self=second_self_h/U_STAR,
                quadratic_cross=second_cross_h/U_STAR,
                self_cubic=gs, cross_cubic=gc,
                stripe_lambda2=-gs/ALPHA,
                square_lambda2=-(gs+gc)/ALPHA,
                dimensionless_h_self_cubic=self_h,
                dimensionless_h_cross_cubic=cross_h,
                dimensionless_h_constitutive_cubic=d,
                dimensionless_h_alpha=ALPHA*VOLUME*U_STAR,
                dimensionless_h_quadratic_self=second_self_h,
                dimensionless_h_quadratic_cross=second_cross_h,
                dimensionless_h_stripe_lambda2=-gs*U_STAR**2/ALPHA,
                dimensionless_h_square_lambda2=-(gs+gc)*U_STAR**2/ALPHA)


def polynomial_control(grid, kind):
    """Independent spectral polynomial expansion through cubic order."""
    v = np.cos(grid.x)+(np.cos(grid.y) if kind == "square" else 0.)
    hv = grid.heat(v, LAMBDA_C).real
    hv2 = grid.heat(v*v, LAMBDA_C).real
    hv3 = grid.heat(v**3, LAMBDA_C).real
    c1 = -hv/U_STAR
    c2 = (hv2-hv*hv)/(4*NU*U_STAR**2)
    h1 = [LAMBDA_C*a.real for a in grid.hessian(c1)]
    h2 = [LAMBDA_C*a.real for a in grid.hessian(c2)]
    rho2 = h2[0]+h2[2]+h1[0]*h1[2]-h1[1]**2
    f2 = -rho2/VOLUME
    symbol = MU_E*grid.q/(4*np.pi*G)-LAMBDA_C*grid.q*np.exp(-T_CRITICAL*grid.q)/(VOLUME*U_STAR)
    active = grid.q > 1.5
    w2hat = np.zeros_like(grid.q, dtype=complex)
    w2hat[active] = -np.fft.fft2(f2)[active]/symbol[active]
    w2 = np.fft.ifft2(w2hat).real
    hw2 = grid.heat(w2, LAMBDA_C).real
    c2_total = -hw2/U_STAR+c2
    c3 = (grid.heat(v*w2, LAMBDA_C).real-hv*hw2)/(2*NU*U_STAR**2)
    c3 -= (hv3-3*hv*hv2+2*hv**3)/(24*NU**2*U_STAR**3)
    h2_total = [LAMBDA_C*a.real for a in grid.hessian(c2_total)]
    h3 = [LAMBDA_C*a.real for a in grid.hessian(c3)]
    rho3 = h3[0]+h3[2]+h1[0]*h2_total[2]+h1[2]*h2_total[0]-2*h1[1]*h2_total[1]
    vx, vy = (a.real for a in grid.gradient(v))
    square_gradient = vx*vx+vy*vy
    constitutive_factor = MU_PRIME_E/(2*A_STAR*A_STAR*Y_EXTERNAL)
    a3 = -constitutive_factor*grid.divergence(square_gradient*vx, square_gradient*vy).real
    f3 = a3/(4*np.pi*G)-rho3/VOLUME
    coefficient = 2*float(np.mean(f3*np.cos(grid.x)))
    second_self = 2*float(np.mean(w2*np.cos(2*grid.x)))
    second_cross = 4*float(np.mean(w2*np.cos(grid.x)*np.cos(grid.y)))
    return dict(kind=kind, grid=grid.n, cubic_projection=coefficient,
                quadratic_self=second_self, quadratic_cross=second_cross,
                quadratic_residual_fundamental=2*float(np.mean(f2*np.cos(grid.x))),
                quadratic_residual_rms=rms(f2))


def solve_amplitude(basis, amplitude, coefficients, *, fixed_lambda=None, initial=None):
    grid = basis.grid
    if initial is None:
        initial_coeff = np.zeros(len(basis.modes))
        initial_coeff[0] = amplitude
        for j, mode in enumerate(basis.modes):
            if mode in ((2, 0), (0, 2)):
                initial_coeff[j] = coefficients["quadratic_self"]*amplitude**2
            if basis.kind == "square" and mode == (1, 1):
                initial_coeff[j] = coefficients["quadratic_cross"]*amplitude**2
        unknown = initial_coeff[1:]/amplitude
        if fixed_lambda is None:
            unknown = np.r_[unknown, LAMBDA_C+coefficients[basis.kind+"_lambda2"]*amplitude**2]
    else:
        unknown = initial
    evaluations = 0
    cached = {}

    def unpack(x):
        lam = float(fixed_lambda if fixed_lambda is not None else x[-1])
        tail = x if fixed_lambda is not None else x[:-1]
        cs = np.r_[amplitude, amplitude*tail]
        return cs, lam

    def get_fields(x):
        if not cached or not np.array_equal(x, cached["x"]):
            cs, lam = unpack(x)
            cached.update(x=x.copy(), fields=grid.fields(basis.synthesize(cs), lam))
        return cached["fields"]

    def objective(x):
        nonlocal evaluations
        evaluations += 1
        raw = basis.project(get_fields(x)["residual"])/(basis.linear_scale*amplitude)
        return raw[1:] if fixed_lambda is not None else raw

    def jacobian(x):
        fields = get_fields(x)
        columns = []
        for direction in basis.values[1:]:
            ja, drho = grid.tangent(fields, direction)
            column = basis.project((ja/(4*np.pi*G)-drho/VOLUME).real)/basis.linear_scale
            columns.append(column)
        if fixed_lambda is None:
            columns.append(basis.project(grid.lambda_derivative(fields))/(basis.linear_scale*amplitude))
        matrix = np.column_stack(columns)
        return matrix[1:, :] if fixed_lambda is not None else matrix

    solution = optimize.root(objective, unknown, jac=jacobian, method="hybr",
                             options={"xtol": 2e-11, "maxfev": 200})
    error = float(np.max(np.abs(objective(solution.x))))
    if error > 2e-10:
        raise RuntimeError(f"{basis.kind} amplitude {amplitude}: residual {error}: {solution.message}")
    cs, lam = unpack(solution.x)
    fields = get_fields(solution.x)
    scale = rms(fields["aop"]/(4*np.pi*G))
    mass_error = abs(float(fields["rho"].mean())-1)
    report = dict(kind=basis.kind, amplitude=float(amplitude), lambda_value=lam,
                  lambda_minus_critical=lam-LAMBDA_C,
                  lambda_shift_over_amplitude_squared=(lam-LAMBDA_C)/amplitude**2,
                  cutoff=basis.cutoff, grid=grid.n, solver_success_flag=bool(solution.success),
                  solver_message=str(solution.message), solver_evaluations=evaluations,
                  maximum_scaled_projected_residual=error,
                  full_collocation_relative_residual=rms(fields["residual"])/scale,
                  full_collocation_absolute_residual=rms(fields["residual"]),
                  fundamental_physical_residual=float(basis.project(fields["residual"])[0]),
                  raw_mass_defect=mass_error,
                  minimum_heat=float(fields["psi"].min()),
                  minimum_heat_to_peak_ratio=float(fields["psi"].min()/fields["psi"].max()),
                  minimum_hessian_eigenvalue=fields["minimum_hessian_eigenvalue"],
                  density_min=float(fields["rho"].min()), density_max=float(fields["rho"].max()),
                  potential_mean=float(fields["u"].mean()),
                  maximum_transverse_gradient_over_external=float(np.max(np.hypot(fields["gx"], fields["gy"]))/abs(P_EXTERNAL[2])),
                  coefficients=[dict(mode=list(mode), potential_cosine_coefficient=float(value))
                                for mode, value in zip(basis.modes, cs)],
                  screens_passed=bool(mass_error <= 1e-10 and fields["minimum_hessian_eigenvalue"] > 0))
    return report, cs, fields


def coefficient_controls(coefficients, checks):
    polynomial = [polynomial_control(PlaneGrid(n), kind)
                  for n in (25, 33) for kind in ("stripe", "square")]
    for row in polynomial:
        expected = coefficients["self_cubic"]+(coefficients["cross_cubic"] if row["kind"] == "square" else 0.)
        row["relative_cubic_error"] = abs(row["cubic_projection"]/expected-1)
    checks.append(dict(name="independent_spectral_polynomial_cubic", passed=all(r["relative_cubic_error"] < 1e-11 for r in polynomial),
                       maximum_relative_error=max(r["relative_cubic_error"] for r in polynomial)))
    rows = []
    extrapolations = []
    for cutoff, n in COEFFICIENT_DISCRETIZATIONS:
        for kind in ("stripe", "square"):
            basis = CosineBasis(PlaneGrid(n), kind, cutoff)
            sequence = []
            for amplitude in COEFFICIENT_AMPLITUDES:
                plus, _, _ = solve_amplitude(basis, amplitude, coefficients, fixed_lambda=LAMBDA_C)
                minus, _, _ = solve_amplitude(basis, -amplitude, coefficients, fixed_lambda=LAMBDA_C)
                measured = (plus["fundamental_physical_residual"]-minus["fundamental_physical_residual"])/(2*amplitude**3)
                expected = coefficients["self_cubic"]+(coefficients["cross_cubic"] if kind == "square" else 0.)
                row = dict(kind=kind, cutoff=cutoff, grid=n, amplitude=amplitude,
                           centered_cubic=measured, expected_cubic=expected,
                           relative_error=abs(measured/expected-1),
                           plus_minus_symmetry_defect=abs(plus["fundamental_physical_residual"]+minus["fundamental_physical_residual"]),
                           maximum_complement_solve_residual=max(plus["maximum_scaled_projected_residual"],minus["maximum_scaled_projected_residual"]))
                rows.append(row)
                sequence.append(row)
            xs = np.array([r["amplitude"]**2 for r in sequence[-3:]])
            ys = np.array([r["centered_cubic"] for r in sequence[-3:]])
            extrapolated = float(np.polynomial.polynomial.polyfit(xs, ys, 2)[0])
            orders = [float(np.log2(a["relative_error"]/b["relative_error"])) for a,b in zip(sequence[:-1],sequence[1:])]
            extrapolations.append(dict(kind=kind, cutoff=cutoff, grid=n, zero_amplitude_cubic=extrapolated,
                                       analytic_cubic=expected, relative_error=abs(extrapolated/expected-1),
                                       finite_amplitude_error_orders=orders))
    checks.append(dict(name="centered_complement_slaved_cubic_extrapolation",
                       passed=all(r["relative_error"] < 2e-6 and all(1.8 < a < 2.2 for a in r["finite_amplitude_error_orders"][-2:]) for r in extrapolations),
                       maximum_relative_error=max(r["relative_error"] for r in extrapolations)))
    return dict(polynomial_controls=polynomial, centered_sequences=rows, extrapolations=extrapolations)


def continuation(coefficients, checks):
    records, solutions = [], {}
    coarse_cutoff, fine_cutoff = [item[0] for item in BRANCH_DISCRETIZATIONS]
    for cutoff, n in BRANCH_DISCRETIZATIONS:
        for kind in ("stripe", "square"):
            basis = CosineBasis(PlaneGrid(n), kind, cutoff)
            previous = None
            for amplitude in AMPLITUDES:
                initial = None
                if previous is not None:
                    previous_amplitude, previous_cs, previous_lambda = previous
                    ratio = amplitude/previous_amplitude
                    initial = np.r_[previous_cs[1:]*ratio**2/amplitude,
                                    LAMBDA_C+(previous_lambda-LAMBDA_C)*ratio**2]
                row, cs, fields = solve_amplitude(basis, amplitude, coefficients, initial=initial)
                row["continuation_predictor"] = ("analytic local cubic start" if previous is None else
                                                 "previous corrected branch point, with quadratic amplitude rescaling")
                previous = amplitude, cs, fields["lam"]
                records.append(row)
                solutions[(kind, amplitude, cutoff)] = (basis, cs, fields)
    comparisons = []
    for kind in ("stripe", "square"):
        for amplitude in AMPLITUDES:
            coarse = next(r for r in records if r["kind"]==kind and r["amplitude"]==amplitude and r["cutoff"]==coarse_cutoff)
            fine = next(r for r in records if r["kind"]==kind and r["amplitude"]==amplitude and r["cutoff"]==fine_cutoff)
            coarse_coeff = {tuple(r["mode"]): r["potential_cosine_coefficient"] for r in coarse["coefficients"]}
            coeff_error = max(abs(r["potential_cosine_coefficient"]-coarse_coeff.get(tuple(r["mode"]),0.)) for r in fine["coefficients"])
            comparisons.append(dict(kind=kind, amplitude=amplitude,
                                    absolute_lambda_difference=abs(coarse["lambda_value"]-fine["lambda_value"]),
                                    maximum_coefficient_difference=coeff_error,
                                    fine_relative_full_residual=fine["full_collocation_relative_residual"],
                                    fine_lambda2_relative_error=abs(fine["lambda_shift_over_amplitude_squared"]/coefficients[kind+"_lambda2"]-1)))
    checks.append(dict(name="independent_branch_grid_and_truncation_refinement",
                       passed=all(r["absolute_lambda_difference"] < 5e-9 and r["maximum_coefficient_difference"] < 5e-11 and r["fine_relative_full_residual"] < 2e-9 for r in comparisons),
                       maximum_lambda_difference=max(r["absolute_lambda_difference"] for r in comparisons),
                       maximum_coefficient_difference=max(r["maximum_coefficient_difference"] for r in comparisons),
                       maximum_fine_relative_residual=max(r["fine_relative_full_residual"] for r in comparisons)))
    checks.append(dict(name="all_continued_readouts_pass_registered_screens", passed=all(r["screens_passed"] for r in records),
                       minimum_heat_ratio=min(r["minimum_heat_to_peak_ratio"] for r in records),
                       minimum_hessian_eigenvalue=min(r["minimum_hessian_eigenvalue"] for r in records),
                       maximum_raw_mass_defect=max(r["raw_mass_defect"] for r in records)))
    for kind in ("stripe", "square"):
        first = next(r for r in comparisons if r["kind"] == kind and r["amplitude"] == AMPLITUDES[0])
        checks.append(dict(name=kind+"_nonlinear_branch_matches_cubic_direction",
                           passed=first["fine_lambda2_relative_error"] < 2e-3,
                           smallest_amplitude_relative_lambda2_error=first["fine_lambda2_relative_error"]))
    return dict(branches=records, refinement_comparisons=comparisons), solutions


def picard_spectrum(grid, fields, cutoff, nz, kind):
    """Galerkin DP=J_A^{-1}(4*pi*G/V)D rho, including both phases."""
    modes = [(m,n) for m in range(-cutoff,cutoff+1) for n in range(-cutoff,cutoff+1)
             if nz != 0 or (m,n)!=(0,0)]
    indices = tuple(np.array(modes, dtype=int).T % grid.n)
    amat, bmat = [], []
    for m,n in modes:
        h = np.exp(1j*(m*grid.x+n*grid.y))
        ja, drho = grid.tangent(fields,h,nz)
        amat.append(np.fft.fft2(ja)[indices]/grid.n**2)
        bmat.append((4*np.pi*G/VOLUME)*np.fft.fft2(drho)[indices]/grid.n**2)
    amat, bmat = np.column_stack(amat), np.column_stack(bmat)
    eigenvalues, eigenvectors = linalg.eig(bmat,amat,check_finite=True)
    order = np.argsort(-np.abs(eigenvalues))
    leading = []
    for j in order[:8]:
        eig, vec = eigenvalues[j], eigenvectors[:,j]
        residual = np.linalg.norm(bmat@vec-eig*(amat@vec))/max(np.linalg.norm(bmat@vec),np.linalg.norm(amat@vec))
        leading.append(dict(real=float(eig.real),imag=float(eig.imag),modulus=float(abs(eig)),generalized_eigen_residual=float(residual)))
    phase_expected = (1 if kind=="stripe" else 2) if nz==0 else 0
    nearest = list(np.argsort(np.abs(eigenvalues-1))[:phase_expected])
    nonphase = np.array([eig for j,eig in enumerate(eigenvalues) if j not in nearest])
    phase_errors = [float(abs(eigenvalues[j]-1)) for j in nearest]
    phase_residuals = []
    if nz==0:
        for derivative in (fields["gx"],fields["gy"]):
            if rms(derivative)<1e-14:
                continue
            vec=np.fft.fft2(derivative)[indices]/grid.n**2
            phase_residuals.append(float(np.linalg.norm((bmat-amat)@vec)/np.linalg.norm(amat@vec)))
    return dict(kind=kind,lambda_value=fields["lam"],cutoff=cutoff,grid=grid.n,
                longitudinal_mode=nz,matrix_dimension=len(modes),
                spectral_radius=float(np.max(np.abs(eigenvalues))),
                nonphase_spectral_radius=float(np.max(np.abs(nonphase))),
                eigenvalues_outside_unit_circle=int(np.count_nonzero(np.abs(nonphase)>1+1e-8)),
                expected_phase_modes=phase_expected,phase_eigenvalue_errors=phase_errors,
                translation_vector_residuals=phase_residuals,
                elliptic_matrix_hermitian_defect=float(np.linalg.norm(amat-amat.conj().T)/np.linalg.norm(amat)),
                minimum_elliptic_matrix_eigenvalue=float(linalg.eigvalsh(.5*(amat+amat.conj().T))[0]),
                leading_eigenvalues=leading)


def stability_controls(solutions,checks):
    records=[]
    for kind in ("stripe","square"):
        for amplitude in (2e-3,6e-3):
            basis,cs,fields=solutions[(kind,amplitude,BRANCH_DISCRETIZATIONS[-1][0])]
            for cutoff in (4,6,8):
                for nz in (0,1,2):
                    row=picard_spectrum(basis.grid,fields,cutoff,nz,kind)
                    row["amplitude"]=amplitude
                    records.append(row)
    comparisons=[]
    for coarse in records:
        if coarse["cutoff"] not in (4,6):
            continue
        fine=next(r for r in records if r["cutoff"]==coarse["cutoff"]+2 and all(r[k]==coarse[k] for k in ("kind","amplitude","longitudinal_mode")))
        comparisons.append(dict(kind=coarse["kind"],amplitude=coarse["amplitude"],longitudinal_mode=coarse["longitudinal_mode"],
                                coarse_cutoff=coarse["cutoff"],fine_cutoff=fine["cutoff"],
                                absolute_nonphase_radius_difference=abs(coarse["nonphase_spectral_radius"]-fine["nonphase_spectral_radius"])))
    accepted = [r for r in records if r["cutoff"]>=6]
    coarse_diagnostics = [r for r in records if r["cutoff"]==4]
    resolved_comparisons = [r for r in comparisons if r["coarse_cutoff"]==6]
    checks.append(dict(name="picard_stability_Fourier_refinement",passed=all(r["absolute_nonphase_radius_difference"]<2e-6 for r in resolved_comparisons),
                       maximum_nonphase_radius_difference=max(r["absolute_nonphase_radius_difference"] for r in resolved_comparisons)))
    checks.append(dict(name="picard_translation_neutrality",passed=all(max(r["phase_eigenvalue_errors"]+[0.])<2e-7 and max(r["translation_vector_residuals"]+[0.])<2e-7 for r in accepted),
                       maximum_phase_eigenvalue_error=max(max(r["phase_eigenvalue_errors"]+[0.]) for r in accepted),
                       maximum_translation_vector_residual_at_both_accepted_cutoffs=max(max(r["translation_vector_residuals"]+[0.]) for r in accepted),
                       coarse_cutoff4_maximum_translation_vector_residual=max(max(r["translation_vector_residuals"]+[0.]) for r in coarse_diagnostics),
                       interpretation="Cutoff 4 failed the translation-vector residual threshold and is retained as a coarse diagnostic. Cutoffs 6 and 8 both pass the original 2e-7 threshold; no threshold was relaxed."))
    checks.append(dict(name="picard_generalized_eigenproblem_residual",passed=all(max(e["generalized_eigen_residual"] for e in r["leading_eigenvalues"])<2e-12 for r in records),
                       maximum_residual=max(e["generalized_eigen_residual"] for r in records for e in r["leading_eigenvalues"])))
    return dict(executed=True,convention="P(u)=A^{-1}((4*pi*G/V)*(rho[u]-1)); numerical local linear iteration stability only; no physical-time inference.",
                tested_modes="Accepted full complex transverse Fourier rectangles |kx|,|ky|<=6 and <=8, with longitudinal kz=0,1,2; negative kz blocks are complex conjugates. Cutoff 4 is retained separately as an unresolved translation-vector diagnostic. Tests include sine phases and perturbations outside the steady stripe/square restrictions.",
                finite_truncation_scope=True,records=accepted,coarse_diagnostic_records=coarse_diagnostics,refinement_comparisons=comparisons)


def load_engine(path):
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest!=ENGINE_SHA256:
        raise ValueError("The recorded unchanged V10 engine is required.")
    spec=importlib.util.spec_from_file_location("tcgs_v10_unchanged",path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module,digest


def independent_engine_controls(engine,solutions,checks):
    rows=[]
    derivative_rows=[]
    for kind in ("stripe","square"):
        oldbasis,cs,oldfields=solutions[(kind,6e-3,BRANCH_DISCRETIZATIONS[-1][0])]
        for n in (33,49):
            plane=PlaneGrid(n)
            basis=CosineBasis(plane,kind,BRANCH_DISCRETIZATIONS[-1][0])
            u2=basis.synthesize(cs)
            local=plane.fields(u2,oldfields["lam"])
            grid=engine.PeriodicGrid(n)
            u3=np.broadcast_to(u2[:,:,None],(n,n,n)).copy()
            report,fields=engine.convex_readout(grid,u3,oldfields["lam"],NU,U_STAR)
            full_gradient=tuple(g+b for g,b in zip(grid.grad(u3),P_EXTERNAL))
            magnitude=np.sqrt(sum(g*g for g in full_gradient))
            mu=engine.permeability(magnitude/A_STAR,BETA,DELTA)
            aop=-grid.div(tuple(mu*g for g in full_gradient))
            rhs=(4*np.pi*G/VOLUME)*(fields["rho_shadow"]-1)
            returned,pde=engine.solve_periodic(grid,rhs,A_STAR,beta=BETA,delta=DELTA,
                                              background=tuple(P_EXTERNAL),initial=u3*1.0001,
                                              tolerance=2e-11,max_updates=1000)
            row=dict(kind=kind,grid=n,amplitude=6e-3,lambda_value=oldfields["lam"],
                      original_engine_readout_max_difference=float(np.max(np.abs(fields["rho_shadow"]-local["rho"][:,:,None]))),
                      original_engine_flux_max_difference=float(np.max(np.abs(aop-local["aop"][:,:,None]))),
                      full_3d_relative_feedback_residual=rms(aop-rhs)/rms(rhs),
                      actual_picard_return_relative_error=rms(returned-u3)/rms(u3),
                      inverse_field_solve=pde,original_engine_readout_report=report,
                      normalization_override_explanation="The unchanged engine retains its historical fixture-normalization text. This call passes the fixed registered U_star explicitly; it never recomputes std(u) on the branch.")
            rows.append(row)
            if kind=="square" and n==33:
                h1=np.exp(1j*(plane.x+plane.y))
                h2=.4*np.exp(1j*(2*plane.x-plane.y))
                ja1,dr1=plane.tangent(local,h1,1)
                ja2,dr2=plane.tangent(local,h2,2)
                z=grid.xyz[2]
                h=(h1[:,:,None]*np.exp(1j*z)+h2[:,:,None]*np.exp(2j*z)).real
                ja_exact=(ja1[:,:,None]*np.exp(1j*z)+ja2[:,:,None]*np.exp(2j*z)).real
                dr_exact=(dr1[:,:,None]*np.exp(1j*z)+dr2[:,:,None]*np.exp(2j*z)).real
                for eps in (4e-4,2e-4,1e-4):
                    ar=[];rr=[]
                    for sign in (-1,1):
                        trial=u3+sign*eps*h
                        gradient=tuple(g+b for g,b in zip(grid.grad(trial),P_EXTERNAL))
                        mag=np.sqrt(sum(g*g for g in gradient))
                        muv=engine.permeability(mag/A_STAR,BETA,DELTA)
                        ar.append(-grid.div(tuple(muv*g for g in gradient)))
                        _,rf=engine.convex_readout(grid,trial,oldfields["lam"],NU,U_STAR)
                        rr.append(rf["rho_shadow"])
                    derivative_rows.append(dict(epsilon=eps,
                        flux_relative_error=rms((ar[1]-ar[0])/(2*eps)-ja_exact)/rms(ja_exact),
                        readout_relative_error=rms((rr[1]-rr[0])/(2*eps)-dr_exact)/rms(dr_exact)))
    checks.append(dict(name="unchanged_3d_engine_and_actual_Picard_fixed_point",passed=all(r["original_engine_readout_max_difference"]<1e-9 and r["full_3d_relative_feedback_residual"]<2e-9 and r["actual_picard_return_relative_error"]<2e-9 and r["inverse_field_solve"]["converged"] for r in rows),
                       maximum_relative_feedback_residual=max(r["full_3d_relative_feedback_residual"] for r in rows),
                       maximum_actual_picard_return_error=max(r["actual_picard_return_relative_error"] for r in rows)))
    orders={}
    for name in ("flux","readout"):
        errors=[r[name+"_relative_error"] for r in derivative_rows]
        orders[name]=[float(np.log2(a/b)) for a,b in zip(errors[:-1],errors[1:])]
        checks.append(dict(name="nonlinear_3d_"+name+"_Jacobian_centered_difference",passed=errors[-1]<2e-5 and all(1.8<x<2.2 for x in orders[name]),
                           finest_relative_error=errors[-1],orders=orders[name]))
    return dict(embedding_checks=rows,nonlinear_3d_derivative_sequence=derivative_rows,derivative_orders=orders)


def make_figure(results,outdir):
    coefficients=results["normal_form_coefficients"]
    branches=results["continuation"]["branches"]
    stability=results["picard_stability"]["records"]
    fig,axes=plt.subplots(2,2,figsize=(11.4,8.5),layout="constrained")
    colors={"stripe":"#2468a2","square":"#b24d2b"}
    for kind in ("stripe","square"):
        selected=[r for r in branches if r["kind"]==kind and r["cutoff"]==BRANCH_DISCRETIZATIONS[-1][0]]
        a=np.array([r["amplitude"] for r in selected])
        change=np.array([r["lambda_minus_critical"] for r in selected])
        axes[0,0].plot(a,change,"o-",color=colors[kind],label=kind+" branch")
        axes[0,0].plot(a,coefficients[kind+"_lambda2"]*a*a,"--",color=colors[kind],alpha=.65,label=kind+" cubic prediction")
        axes[0,1].plot(a,[r["minimum_hessian_eigenvalue"] for r in selected],"o-",color=colors[kind],label=kind)
        sub=[r for r in stability if r["kind"]==kind and r["cutoff"]==8 and r["longitudinal_mode"]==0]
        axes[1,0].plot([r["amplitude"] for r in sub],[r["nonphase_spectral_radius"]-1 for r in sub],"o-",color=colors[kind],label=kind)
        rows=[r for r in results["coefficient_controls"]["centered_sequences"] if r["kind"]==kind and r["cutoff"]==8]
        axes[1,1].loglog([r["amplitude"] for r in rows],[r["relative_error"] for r in rows],"o-",color=colors[kind],label=kind+" cubic projection")
    axes[0,0].set(xlabel="Potential cosine amplitude A",ylabel=r"$\lambda-\lambda_c$",title="Nonlinear periodic branches")
    axes[0,1].set(xlabel="Potential cosine amplitude A",ylabel="Minimum Hessian eigenvalue",title="Convex-readout admissibility")
    axes[0,1].axhline(0,color=".6",lw=.7)
    axes[1,0].axhline(0,color=".3",lw=.8)
    axes[1,0].set(xlabel="Potential cosine amplitude A",ylabel="Nonphase spectral radius minus 1",title="Picard iteration: transverse perturbations")
    axes[1,1].set(xlabel="Centered-difference amplitude",ylabel="Relative error from analytic cubic",title="Complement-slaved cubic verification")
    for ax in axes.flat:
        ax.grid(alpha=.2)
        ax.legend(fontsize=8)
    fig.suptitle("V10.4 registered periodic feedback: local nonlinear calculation\n"
                 r"$\nu=0.05$, $y_e=1.8$, $\beta=0.45$, $\delta=10^{-4}$; numerical iteration, not physical time",fontsize=12)
    fig.savefig(outdir/(STEM+".png"),dpi=180)
    fig.savefig(outdir/(STEM+".pdf"))
    plt.close(fig)


def write_summary(results,outdir):
    c=results["normal_form_coefficients"]
    checks={item["name"]:item for item in results["checks"]}
    fine=[row for row in results["continuation"]["branches"] if row["cutoff"]==BRANCH_DISCRETIZATIONS[-1][0]]
    lines=[
        "# V10.4: nonlinear feedback branches in the registered periodic model",
        "",
        "The calculation finds and continues nonuniform stripe and square solutions of the previously registered positive-floor, external-field periodic feedback equation. Both families are supercritical at the lower transverse fundamental crossing. In the tested Fourier approximations of the actual source/readout Picard iteration, stripes have two amplifying transverse perturbations; squares have contracting nonphase perturbations and two neutral translations. These are mathematical results for the stated periodic model. The numerical controls alone are not a continuum existence proof, an isolated-source solution, or a physical-time stability calculation.",
        "",
        "## Frozen model and viscosity",
        "",
        r"The equation is $F_{\rm phys}(u,\lambda)=\mathcal A(u)/(4\pi G)-(\rho[u;\lambda]-1)/V=0$, with $\langle u\rangle=0$, $\mathcal A(u)=-\nabla\cdot[\mu(|p_e+\nabla u|/a_*)(p_e+\nabla u)]$, and $V=(2\pi)^3$. Here $F_{\rm phys}$ denotes the source-density residual in registered code units; its symbol does not imply a physical calibration.",
        "",
        r"The constitutive law is $\mu(y)=\delta+(1-\delta)(1-e^{-y-\beta y^3})$, with $\beta=0.45$, $\delta=10^{-4}$, $a_*=0.13270503772713213$, $U_*=0.1706249626380529$, $G=1$, and $p_e=-1.8a_*e_z$. The value $y_e=1.8$ is a declared total-gradient code-unit convention; it is not an observed Galactic field.",
        "",
        r"The readout uses only the perturbation: $\Phi_0=-u/U_*$, $C=2\nu\log[e^{\nu\lambda\Delta}e^{\Phi_0/(2\nu)}]$, and $\rho=\det(I+\lambda D^2C)$. The full external gradient remains in the constitutive flux. The reference mass is fixed at one; no density normalization is applied after evaluation.",
        "",
        f"The viscosity nu={NU} was fixed before cubic coefficient inspection. The lower transverse crossing is lambda_c={LAMBDA_C:.15g}. At that crossing, the next transverse shell has gain {np.exp(-T_CRITICAL):.12g}, and the longitudinal fundamental has gain {MU_E/(MU_E+Y_EXTERNAL*MU_PRIME_E):.12g}. The four real transverse fundamental modes are therefore isolated from the remaining linear modes. This is an illustrative model choice, not a parameter fit or observational preregistration.",
        "",
        "## Normalization and normal form",
        "",
        r"The literal potential amplitudes are defined by $u=A_u\cos x+B_u\cos y+w$, with $w$ orthogonal to the mean and both critical cosines. The source-density residual in registered code units has cosine projection $F_x=A_u[\alpha_u(\lambda-\lambda_c)+g_s A_u^2+g_c B_u^2+\cdots]$. Its exchanged equation gives $F_y$. Quadratic complement slaving is included; vanishing direct quadratic critical projection does not mean that quadratic nonlinearities vanish.",
        "",
        r"For comparison with the normalized mathematical formulation, let $h=u/U_*$ and $F_{\rm norm}(h)=V F_{\rm phys}(U_*h)$. Then $A_h=A_u/U_*$, $C_s=VU_*^3g_s$, $C_x=VU_*^3g_c$, and $\alpha_h=VU_*\alpha_u$. A coefficient multiplying $A_h^2$ in the selector shift equals the corresponding coefficient for $A_u^2$ multiplied by $U_*^2$.",
        "",
        "| Quantity | Source-density residual in registered code units, potential amplitude | Normalized determinant residual, h amplitude |",
        "|---|---:|---:|",
        f"| Linear parameter coefficient | {c['alpha']:.14g} | {c['dimensionless_h_alpha']:.14g} |",
        f"| Self cubic | {c['self_cubic']:.14g} | {c['dimensionless_h_self_cubic']:.14g} |",
        f"| Cross cubic | {c['cross_cubic']:.14g} | {c['dimensionless_h_cross_cubic']:.14g} |",
        f"| Stripe selector shift per amplitude squared | {c['stripe_lambda2']:.14g} | {c['dimensionless_h_stripe_lambda2']:.14g} |",
        f"| Square selector shift per amplitude squared | {c['square_lambda2']:.14g} | {c['dimensionless_h_square_lambda2']:.14g} |",
        "",
        r"The quadratic complement is $w=t_2(A_u^2\cos2x+B_u^2\cos2y)+t_m A_uB_u\cos x\cos y+O((|A_u|+|B_u|)^3)$.",
        f"Here t_2={c['quadratic_self']:.14g} and t_m={c['quadratic_cross']:.14g}. In h amplitudes the corresponding values are {c['dimensionless_h_quadratic_self']:.14g} and {c['dimensionless_h_quadratic_cross']:.14g}.",
        "",
        f"An independent Fourier polynomial expansion of the heat/readout map agrees with the analytic cubic coefficients to {checks['independent_spectral_polynomial_cubic']['maximum_relative_error']:.3e} relative. Centered positive/negative amplitude sequences solve the nonlinear complement before projection; extrapolation agrees to {checks['centered_complement_slaved_cubic_extrapolation']['maximum_relative_error']:.3e} relative. The sequences retain the coarser amplitudes and explicitly show their higher-order contamination.",
        "",
        "## Actual amplitude-constrained nonlinear continuation",
        "",
        "The stripe subspace is independent of y and z and even in x. The square subspace is independent of z, even in x and y, and invariant under x-y exchange. These are exact invariant subspaces of the registered 3D equation. The branch solver fixes the critical cosine amplitude, solves all retained complementary cosine coefficients together with lambda, and corrects a predictor from the preceding branch point. No rescaling is applied to make a one-pass output resemble a source.",
        "",
        "| Potential amplitude A_u | Stripe lambda | Square lambda |",
        "|---:|---:|---:|"
    ]
    for amplitude in AMPLITUDES:
        rows={row["kind"]:row for row in fine if row["amplitude"]==amplitude}
        lines.append(f"| {amplitude:.6g} | {rows['stripe']['lambda_value']:.12f} | {rows['square']['lambda_value']:.12f} |")
    branch_check=checks["independent_branch_grid_and_truncation_refinement"]
    screen_check=checks["all_continued_readouts_pass_registered_screens"]
    engine_check=checks["unchanged_3d_engine_and_actual_Picard_fixed_point"]
    lines += [
        "",
        f"Independent continuation calculations use cosine cutoffs 10 and 14 on odd grids 41 and 65. The maximum selector difference is {branch_check['maximum_lambda_difference']:.3e}; the maximum coefficient difference is {branch_check['maximum_coefficient_difference']:.3e}. The largest refined full collocation relative residual, including modes outside the solved coefficient equations, is {branch_check['maximum_fine_relative_residual']:.3e}.",
        "",
        f"All continued readouts pass the unchanged heat-floor, Hessian-positivity, and raw-mass screens. Across both grids, the minimum heat-to-peak ratio is {screen_check['minimum_heat_ratio']:.9g}, the minimum Hessian eigenvalue is {screen_check['minimum_hessian_eigenvalue']:.9g}, and the largest raw mass defect is {screen_check['maximum_raw_mass_defect']:.3e}. No heat, density, or Hessian clipping is used.",
        "",
        f"The largest-amplitude stripe and square are independently embedded on odd 3D grids 33 and 49 and evaluated by the unchanged V10 engine. The maximum full feedback residual is {engine_check['maximum_relative_feedback_residual']:.3e}. Applying the actual nonlinear field inverse to the readout source returns the branch within {engine_check['maximum_actual_picard_return_error']:.3e} relative. Centered 3D perturbations with nonzero longitudinal modes verify both the flux and determinant Jacobians with quadratic error reduction.",
        "",
        "## Stability of the stated Picard iteration",
        "",
        r"The tested iteration is $P(u)=\mathcal A^{-1}[(4\pi G/V)(\rho[u]-1)]$, with the mean-zero gauge. At a branch, its derivative is $DP=J_{\mathcal A}^{-1}(4\pi G/V)D\rho$. The numerical calculation solves the generalized Fourier eigenproblem $Bv=zAv$, where $A=J_{\mathcal A}$ and $B=(4\pi G/V)D\rho$. Stability means amplification or contraction under this explicitly defined numerical iteration; no physical time is introduced.",
        "",
        "The accepted transverse Fourier cutoffs are 6 and 8, with full complex modes, so the stability calculation restores both sine phases and perturbations outside the steady stripe/square symmetry restriction. Longitudinal Fourier sectors kz=0,1,2 are evaluated; negative sectors are conjugates. This finite numerical coverage does not by itself certify every continuum perturbation.",
        "",
        "| Branch | A_u | Largest nonphase modulus, kz=0 | Largest modulus, kz=1 | Largest modulus, kz=2 | Neutral translations |",
        "|---|---:|---:|---:|---:|---:|"
    ]
    for kind in ("stripe","square"):
        for amplitude in (2e-3,6e-3):
            rows={row["longitudinal_mode"]:row for row in results["picard_stability"]["records"]
                  if row["kind"]==kind and row["amplitude"]==amplitude and row["cutoff"]==8}
            if rows:
                lines.append(f"| {kind} | {amplitude:g} | {rows[0]['nonphase_spectral_radius']:.10f} | {rows[1]['spectral_radius']:.10f} | {rows[2]['spectral_radius']:.10f} | {rows[0]['expected_phase_modes']} |")
    if results["complete"]:
        eigcheck=checks["picard_stability_Fourier_refinement"]
        phasecheck=checks["picard_translation_neutrality"]
        lines += [
            "",
            f"The accepted-cutoff nonphase radii differ by at most {eigcheck['maximum_nonphase_radius_difference']:.3e}. The largest phase eigenvalue error at accepted cutoffs is {phasecheck['maximum_phase_eigenvalue_error']:.3e}. The projected translation-vector residual is at most {phasecheck['maximum_translation_vector_residual_at_both_accepted_cutoffs']:.3e} at both accepted cutoffs. Stripes have two growing transverse directions in these tests, while square nonphase multipliers remain inside the unit disk.",
            "",
            "## Numerical refinement history and limits",
            "",
            "The registered code-unit model and nu were frozen before inspecting the cubic coefficients. The initial cutoff-10 branch had a largest full residual of about 3.4e-8, which prompted the cutoff-14 refinement. The first cutoff-4 stability calculation had a projected translation-vector residual of about 3.3e-5 and failed the 2e-7 screen, despite accurate phase eigenvalues. Its records remain in the results as an unresolved coarse diagnostic; both accepted cutoffs 6 and 8 satisfy the original threshold. The smaller centered amplitude 0.00025 resolves the asymptotic coefficient convergence. These numerical error-control refinements are documented after execution and are not represented as independent preregistration.",
            "",
            "The branch geometry is tied to the registered periodic box. The computation does not assign this wavelength to a physical source, determine a unique selector, solve the isolated-boundary/reference-measure problem, calibrate the physical acceleration scale, compute a Cassini quadrupole, or classify all viscosities and external fields. Any continuum branch-existence or local-stability theorem must be assessed separately from these numerical controls.",
        ]
    lines += [
        "",
        "## Reproduction and provenance",
        "",
        "Run the script beside the unchanged V10 engine, or pass its path:",
        "",
        "```bash",
        "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_nonlinear_feedback_bifurcation.py --engine tcgs_v10_complete_geometry_verification.py",
        "```",
        "",
        "Dependencies are NumPy, SciPy, and Matplotlib, already present in the earlier numerical package. The script writes new results, the summary, and standalone PNG/PDF figures; it does not overwrite prior engines or prior outputs.",
        "",
        f"Initial pre-coefficient protocol SHA-256: `{results['environment']['initial_pre_coefficient_protocol_sha256']}`. The protocol includes the deterministic reconstruction rule for that original registration plus separate post-execution refinement notes.",
        "",
        f"Unchanged V10 engine SHA-256: `{ENGINE_SHA256}`.",
        "",
        f"Final check status: **{sum(item['passed'] for item in results['checks'])}/{len(results['checks'])} checks passed**. The complete flag is `{str(results['complete']).lower()}` and means this numerical control suite is complete only. Physical Gate-0 registration remains incomplete."
    ]
    (outdir/"NONLINEAR_FEEDBACK_BIFURCATION_SUMMARY.md").write_text("\n".join(lines)+"\n")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine",type=Path)
    parser.add_argument("--output-dir",type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument("--skip-stability",action="store_true",help="Development only; marks the output incomplete.")
    args=parser.parse_args()
    outdir=args.output_dir.resolve();outdir.mkdir(parents=True,exist_ok=True)
    script=Path(__file__).resolve()
    protocol=script.with_name(STEM+"_protocol.json")
    protocol_data=json.loads(protocol.read_text())
    for key,value in dict(nu=NU,beta=BETA,delta=DELTA,a_star=A_STAR,U_star=U_STAR,G=G,y_external=Y_EXTERNAL).items():
        if protocol_data["constants"][key]!=value:
            raise ValueError("Frozen model protocol mismatch: "+key)
    initial_protocol={key:value for key,value in protocol_data.items()
                      if key not in ("pre_coefficient_registration_sha256","post_execution_refinement_record")}
    initial_digest=hashlib.sha256((json.dumps(initial_protocol,indent=2)+"\n").encode()).hexdigest()
    if initial_digest!=protocol_data["pre_coefficient_registration_sha256"]:
        raise ValueError("The reconstructed initial registration hash does not match.")
    candidates=[script.with_name(ENGINE_NAME),script.parents[3]/"deliverables_v10_2/packages/methods"/ENGINE_NAME]
    engine_path=args.engine or next((p for p in candidates if p.exists()),None)
    if engine_path is None:
        raise FileNotFoundError("Pass --engine with the unchanged V10 engine.")
    engine,engine_digest=load_engine(engine_path)
    start=time.monotonic();checks=[]
    coefficients=closed_coefficients()
    print("Frozen protocol loaded; evaluating independent cubic controls.",flush=True)
    coefficient_results=coefficient_controls(coefficients,checks)
    print("Cubic controls complete; continuing amplitude-constrained nonlinear branches.",flush=True)
    continuation_results,solutions=continuation(coefficients,checks)
    print("Nonlinear branches complete; verifying against the unchanged 3D engine.",flush=True)
    engine_results=independent_engine_controls(engine,solutions,checks)
    print("3D controls complete; evaluating the actual Picard-map derivative.",flush=True)
    stability=stability_controls(solutions,checks) if not args.skip_stability else {"executed":False,"records":[]}
    results=dict(version="V10.4",scope="Numerical local bifurcation of the registered periodic positive-floor external-field feedback model. No isolated physical source or physical-time instability is claimed.",
                 environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                                  script_sha256=hashlib.sha256(script.read_bytes()).hexdigest(),
                                  protocol_with_execution_notes_sha256=hashlib.sha256(protocol.read_bytes()).hexdigest(),
                                  initial_pre_coefficient_protocol_sha256=initial_digest,
                                  unchanged_engine_sha256=engine_digest),
                 constants=dict(a_star=A_STAR,U_star=U_STAR,beta=BETA,delta=DELTA,y_external=Y_EXTERNAL,
                                p_external=P_EXTERNAL.tolist(),nu=NU,L=LENGTH,V=VOLUME,G=G,
                                mu_e=MU_E,mu_prime_e=MU_PRIME_E,lambda_star=LAMBDA_STAR,lambda_c=LAMBDA_C,
                                next_transverse_shell_gain=float(np.exp(-T_CRITICAL)),
                                longitudinal_fundamental_gain=MU_E/(MU_E+Y_EXTERNAL*MU_PRIME_E)),
                 normal_form_convention="u=A*cos(x)+B*cos(y)+w; F_phys=-div(flux)/(4*pi*G)-(rho-1)/V is the source-density residual in registered code units, without physical calibration; F_x=A[alpha*(lambda-lambda_c)+g_s*A^2+g_c*B^2+...]. Quadratic complement slaving is included.",
                 normalization_conversion=dict(h="u/U_star",h_amplitudes="A_h=A_u/U_star, B_h=B_u/U_star",
                       F_phys_definition="Source-density residual in registered code units; the symbol does not imply physical calibration.",
                       normalized_residual="F_norm(h)=V*F_phys(U_star*h)",
                       physical_cubics="g_s=C_s/(V*U_star^3), g_c=C_x/(V*U_star^3)",
                       physical_linear_parameter_coefficient="alpha_u=alpha_h/(V*U_star)",
                       selector_shift="lambda2_h=U_star^2*lambda2_u"),
                 normal_form_coefficients=coefficients,coefficient_controls=coefficient_results,
                 continuation=continuation_results,independent_engine_controls=engine_results,
                 picard_stability=stability,checks=checks,all_checks_passed=all(c["passed"] for c in checks),
                 complete=not args.skip_stability,
                 complete_scope="Completion of this numerical control suite only; physical Gate-0 registration remains incomplete.",
                 elapsed_seconds=time.monotonic()-start,
                 limitations=dict(numerical_controls_alone_prove_continuum_existence=False,physical_time_instability_claimed=False,
                                  isolated_boundary_problem_solved=False,physical_acceleration_calibrated=False,
                                  physical_Gate0_registration_complete=False,
                                  all_parameter_families_classified=False,global_branch_continuation_claimed=False,
                                  prior_engine_or_outputs_modified=False))
    write_json(outdir/(STEM+"_results.json"),results)
    make_figure(results,outdir)
    write_summary(results,outdir)
    print(json.dumps(dict(all_checks_passed=results["all_checks_passed"],checks=len(checks),
                          elapsed_seconds=results["elapsed_seconds"],coefficients=coefficients),indent=2),flush=True)
    if not results["all_checks_passed"]:
        raise SystemExit("Some registered numerical checks failed; inspect results.")


if __name__=="__main__":
    main()
