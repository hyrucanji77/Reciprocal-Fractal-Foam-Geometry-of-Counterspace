"""Finite geometric verification and a prescribed-source 3D AQUAL/readout example.

This revises the submitted V10 diagnostics. It verifies an exact-form cochain
fixture, compares analytic constitutive curves, and solves one regularized,
dimensionless periodic field problem before a one-way convex readout. It does
not close the coupled source problem, physical Gate B, or any observational gate.
The optional legacy Q2 quantity is an unvalidated proxy, never a prediction or
statistical significance. An odd grid avoids the even-grid Nyquist nullspace.

Run from the desired output directory. Original output filenames are retained;
the additional NPZ contains numerical arrays only. No manuscript is required.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import platform
import sys
import time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def exact_rank(matrix):
    rows = [[Fraction(int(v)) for v in row] for row in matrix]
    rank = 0
    for col in range(matrix.shape[1]):
        pivot = next((j for j in range(rank, len(rows)) if rows[j][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        value = rows[rank][col]
        rows[rank] = [v / value for v in rows[rank]]
        for j in range(rank + 1, len(rows)):
            value = rows[j][col]
            if value:
                rows[j] = [v - value * w for v, w in zip(rows[j], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def build_4ball_simplicial_complex(skew=False):
    verts = [np.zeros(4)]
    for axis in range(4):
        for sgn in (1.0, -1.0):
            v = np.zeros(4)
            v[axis] = sgn
            verts.append(v)
    V = np.array(verts, dtype=float)
    if skew:
        A = np.array([
            [1.0, 0.15, -0.08, 0.05],
            [0.0, 0.92,  0.12, -0.07],
            [0.0, 0.0,   1.08,  0.11],
            [0.0, 0.0,   0.0,   0.95],
        ])
        V = V @ A.T

    bdy_tets = []
    pentatopes = []
    for c in itertools.product((1, 2), (3, 4), (5, 6), (7, 8)):
        bdy_tets.append(tuple(sorted(c)))
        pentatopes.append(tuple(sorted((0,) + c)))

    simplices = {0: [(i,) for i in range(len(V))], 1: set(), 2: set(), 3: set(), 4: set()}
    for p in pentatopes:
        simplices[4].add(p)
        for k in (1, 2, 3):
            for sub in itertools.combinations(p, k + 1):
                simplices[k].add(sub)
    for k in (1, 2, 3, 4):
        simplices[k] = sorted(simplices[k])

    idx_map = {k: {s: i for i, s in enumerate(simplices[k])} for k in range(5)}

    d_mats = {}
    for k in range(4):
        rows = len(simplices[k + 1])
        cols = len(simplices[k])
        D = np.zeros((rows, cols), dtype=np.int64)
        for r, s in enumerate(simplices[k + 1]):
            for pos in range(k + 2):
                face = s[:pos] + s[pos + 1:]
                c_idx = idx_map[k][face]
                D[r, c_idx] = (-1.0) ** pos
        d_mats[k] = D

    dd_norms = {
        f"d{k+1}_d{k}": float(np.max(np.abs(d_mats[k + 1] @ d_mats[k])))
        for k in range(3)
    }

    def eval_A(x):
        return np.array([-0.5 * x[1], 0.5 * x[0], -x[3], x[2]])

    A_h = np.zeros(len(simplices[1]))
    for i, (u, v) in enumerate(simplices[1]):
        xm = 0.5 * (V[u] + V[v])
        A_h[i] = float(np.dot(eval_A(xm), V[v] - V[u]))

    F_h = d_mats[1] @ A_h
    d2_F_err = float(np.max(np.abs(d_mats[2] @ F_h)))

    rng = np.random.default_rng(20261128)
    chi_h = rng.normal(0.0, 1.0, size=len(simplices[0]))
    F_h_gauge = d_mats[1] @ (A_h + d_mats[0] @ chi_h)
    gauge_err = float(np.max(np.abs(F_h_gauge - F_h)))

    bdy_simplices = {
        k: [s for s in simplices[k] if 0 not in s]
        for k in range(4)
    }
    bdy_idx = {k: {s: i for i, s in enumerate(bdy_simplices[k])} for k in range(4)}

    X_mats = {}
    for k in range(4):
        X = np.zeros((len(bdy_simplices[k]), len(simplices[k])), dtype=float)
        for r, s in enumerate(bdy_simplices[k]):
            X[r, idx_map[k][s]] = 1.0
        X_mats[k] = X

    d3_mats = {}
    for k in range(3):
        D3 = np.zeros((len(bdy_simplices[k + 1]), len(bdy_simplices[k])), dtype=np.int64)
        for r, s in enumerate(bdy_simplices[k + 1]):
            for pos in range(k + 2):
                face = s[:pos] + s[pos + 1:]
                D3[r, bdy_idx[k][face]] = (-1.0) ** pos
        d3_mats[k] = D3

    comm_errs = {
        f"comm_deg_{k}": float(np.max(np.abs(d3_mats[k] @ X_mats[k] - X_mats[k + 1] @ d_mats[k])))
        for k in range(3)
    }
    F_bdy = X_mats[2] @ F_h
    bianchi_3d_err = float(np.max(np.abs(d3_mats[2] @ F_bdy)))

    ranks = [exact_rank(d_mats[k]) for k in range(4)]
    boundary_ranks = [exact_rank(d3_mats[k]) for k in range(3)]
    betti = [len(simplices[k]) - (ranks[k] if k < 4 else 0) - (ranks[k-1] if k > 0 else 0) for k in range(5)]
    boundary_betti = [len(bdy_simplices[k]) - (boundary_ranks[k] if k < 3 else 0) - (boundary_ranks[k-1] if k > 0 else 0) for k in range(4)]
    exact_flux = []
    for a,b,c in simplices[2]:
        p,q = V[b]-V[a],V[c]-V[a]
        exact_flux.append(.5*(p[0]*q[1]-p[1]*q[0]+2*(p[2]*q[3]-p[3]*q[2])))
    stokes_error = float(np.max(np.abs(F_h-np.array(exact_flux))))
    return {
        "scope": "Manufactured exact two-form on a cone ball and its boundary; no weighted codifferential, junction solve, nontrivial period sector, or production source topology.",
        "incidence_storage": "dense integer arrays",
        "cochain_ranks_exact": ranks,
        "boundary_cochain_ranks_exact": boundary_ranks,
        "betti_exact": betti,
        "boundary_betti_exact": boundary_betti,
        "analytic_triangle_flux_error": stokes_error,
        "counts": {f"C{k}": len(simplices[k]) for k in range(5)},
        "bdy_3D_counts": {f"C{k}": len(bdy_simplices[k]) for k in range(4)},
        "dd_norms": dd_norms,
        "d2_F_err": d2_F_err,
        "gauge_invariance_err": gauge_err,
        "pullback_commutation_errs": comm_errs,
        "bianchi_3d_pullback_err": bianchi_3d_err,
        "F_bdy_l2_norm": float(np.linalg.norm(F_bdy)),
    }


def mu_n(y, n):
    return y / (1.0 + y**n)**(1.0 / n)


def mu_foam_wall(y, beta=0.45):
    return 1.0 - np.exp(-y - beta * (y**3))


def invert_mu_to_nu(x_arr, mu_fn):
    ys = np.empty_like(x_arr, dtype=float)
    for i, x in enumerate(x_arr):
        lo = 0.0
        hi = max(x, np.sqrt(x)) * 3.0 + 1.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if mid * mu_fn(mid) < x:
                lo = mid
            else:
                hi = mid
        ys[i] = 0.5 * (lo + hi)
    return ys / x_arr




class PeriodicGrid:
    def __init__(self, n, length=2*np.pi):
        if n < 9 or n % 2 == 0:
            raise ValueError('Use an odd N >= 9: the only derivative null mode is then the constant mode.')
        self.n, self.length, self.dx = n, length, length / n
        axis = np.arange(n) * self.dx
        self.xyz = np.meshgrid(axis, axis, axis, indexing='ij')
        modes = 2*np.pi*np.fft.fftfreq(n, d=self.dx)
        self.k = np.meshgrid(modes, modes, modes, indexing='ij')
        self.k2 = sum(k*k for k in self.k)
        self.active = self.k2 > 0

    def grad(self, u):
        uk = np.fft.fftn(u)
        return tuple(np.fft.ifftn(1j*k*uk).real for k in self.k)

    def div(self, values):
        return np.fft.ifftn(sum(1j*k*np.fft.fftn(v) for k, v in zip(self.k, values))).real

    def inverse_negative_laplacian(self, rhs):
        rk = np.fft.fftn(rhs)
        uk = np.zeros_like(rk)
        uk[self.active] = rk[self.active] / self.k2[self.active]
        return np.fft.ifftn(uk).real


def rms(a):
    return float(np.sqrt(np.mean(np.asarray(a)**2)))


def permeability(y, beta=.45, delta=1e-4):
    return delta + (1-delta)*(-np.expm1(-y-beta*y**3))


def solve_periodic(grid, rhs, a0, *, beta=.45, delta=1e-4,
                   tolerance=1e-7, max_updates=4000, initial=None,
                   background=(0., 0., 0.), constant_mu=None):
    rhs = np.asarray(rhs, dtype=float)
    mean = float(np.mean(rhs))
    scale = max(rms(rhs), 1.)
    if abs(mean) > 1e-12 * scale:
        raise ValueError('Periodic right-hand side is incompatible: its mean is nonzero.')
    if not (a0 > 0 and 0 < delta <= 1 and beta >= 0):
        raise ValueError('Require a0>0, 0<delta<=1 and beta>=0.')
    u = grid.inverse_negative_laplacian(rhs) if initial is None else np.array(initial, copy=True)
    u -= np.mean(u)
    history = []
    rhs_norm = rms(rhs)
    if rhs_norm == 0:
        raise ValueError('The manufactured solve requires a nonzero mean-zero source.')
    updates = 0
    while True:
        gradients = tuple(g + b for g, b in zip(grid.grad(u), background))
        magnitude = np.sqrt(sum(g*g for g in gradients))
        mu = permeability(magnitude/a0, beta, delta) if constant_mu is None else np.full_like(u, constant_mu)
        residual = -grid.div(tuple(mu*g for g in gradients)) - rhs
        relative = rms(residual)/rhs_norm
        if updates % 100 == 0 or relative < tolerance or updates == max_updates:
            history.append({'updates': updates, 'relative_residual': relative})
        if relative < tolerance or updates == max_updates:
            break
        update = -grid.inverse_negative_laplacian(residual)/float(np.mean(mu))
        u += .65*update
        u -= np.mean(u)
        updates += 1
    result = {
        'converged': bool(relative < tolerance), 'updates': updates,
        'target_relative_residual': tolerance, 'final_relative_residual': relative,
        'absolute_residual_rms': rms(residual), 'rhs_mean': mean,
        'mu_min': float(mu.min()), 'mu_max': float(mu.max()),
        'global_divergence_mean': float(np.mean(grid.div(tuple(mu*g for g in gradients)))),
        'solution_mean': float(u.mean()), 'history': history,
        'residual_evaluated_at_returned_iterate': True,
    }
    return u, result


def constitutive_curve_comparison():
    x = np.geomspace(1e-2, 1e2, 200)
    reference_nu = 1/(-np.expm1(-np.sqrt(x)))
    curves, rows = {}, []
    models = [('mu_n=1 (simple)', lambda y: mu_n(y, 1.)),
              ('mu_n=2 (standard)', lambda y: mu_n(y, 2.)),
              ('mu_n=3', lambda y: mu_n(y, 3.)),
              ('mu_foam (beta=0)', lambda y: mu_foam_wall(y, 0.)),
              ('mu_foam_wall (beta=0.45)', lambda y: mu_foam_wall(y, .45))]
    for name, fn in models:
        values = invert_mu_to_nu(x, fn)
        diff = np.log10(values/reference_nu)
        # Retain the submitted convention: e_N=1.8 is a Newtonian input.
        y = float(1.8*invert_mu_to_nu(np.array([1.8]), fn)[0])
        dy = 1e-6*y
        mu = float(fn(y)); slope = float(y/mu*(fn(y+dy)-fn(y-dy))/(2*dy))
        q = (slope/(1+slope))*(1-mu)/(y*mu)
        rows.append({'model': name, 'analytic_rar_curve_rms_dex': rms(diff),
                     'analytic_rar_curve_max_abs_dex': float(np.max(np.abs(diff))),
                     'assumed_external_newtonian_ratio': 1.8, 'algebraic_y_ext': y,
                     'mu_ext': mu, 'logarithmic_mu_slope_ext': slope,
                     'legacy_q_proxy': q})
        curves[name] = values
    reference_q = rows[1]['legacy_q_proxy']
    for row in rows:
        row['legacy_calibrated_Q2_proxy_s_minus2'] = 4.3e-27*row['legacy_q_proxy']/reference_q
    return {'scope': 'Analytic curve distances only; no SPARC data or likelihood. The Q2 column is an unvalidated local proxy, not a Cassini prediction or significance.',
            'beta': .45, 'beta_status': 'prescribed illustration, not fitted, independently inferred, or preregistered',
            'x_range': [1e-2,1e2], 'x_count': 200, 'x_weighting': 'equal weights on a logarithmic grid',
            'physical_a_star_for_curve_units_m_s2': 1.2e-10,
            'legacy_Q2_normalization_s_minus2': 4.3e-27, 'rows': rows}, x, reference_nu, curves


def manufactured_controls():
    records = []
    beta, delta, a0 = .45, 1e-4, 1.3
    background = (0., 0., 1.)
    for n in (9, 17, 33):
        grid = PeriodicGrid(n); x,y,z = grid.xyz
        exact = .15*np.cos(x)+.12*np.sin(y)+.07*np.cos(z)
        exact -= exact.mean()
        grad = (-.15*np.sin(x), .12*np.cos(y), 1.-.07*np.sin(z))
        hess_diag = (-.15*np.cos(x), -.12*np.sin(y), -.07*np.cos(z))
        mag = np.sqrt(sum(g*g for g in grad)); r = mag/a0
        mu = permeability(r,beta,delta)
        muprime = (1-delta)*np.exp(-r-beta*r**3)*(1+3*beta*r*r)
        rhs_analytic = -mu*sum(hess_diag)-muprime/(a0*mag)*sum(g*g*h for g,h in zip(grad,hess_diag))
        removed_mean = float(rhs_analytic.mean())
        rhs = rhs_analytic-removed_mean
        u, report = solve_periodic(grid, rhs, a0, beta=beta,delta=delta,tolerance=1e-11,max_updates=500,background=background)
        error = rms(u-exact)/rms(exact)
        records.append({'N': n,'relative_solution_l2_error':error,'analytic_rhs_discrete_mean_removed':removed_mean,
                        'minimum_total_gradient':float(mag.min()),**report})
    grid = PeriodicGrid(17); x,y,z=grid.xyz
    exact = np.cos(x)+.2*np.sin(y)+.1*np.cos(2*z); exact-=exact.mean()
    rhs = .7*(np.cos(x)+.2*np.sin(y)+.4*np.cos(2*z))
    u, linear = solve_periodic(grid,rhs,1.,constant_mu=.7,tolerance=1e-12,max_updates=200)
    linear['relative_solution_l2_error']=rms(u-exact)/rms(exact)
    rejected = False
    try:
        solve_periodic(grid,np.ones_like(rhs),1.)
    except ValueError:
        rejected = True
    return {'scope':'Independent analytic manufactured PDEs. The fixed background gradient is a solver control, not a Solar-System or galactic external-field solution.',
            'nonlinear_beta':beta,'nonlinear_delta':delta,'nonlinear_a0':a0,
            'nonlinear_background_gradient':list(background),'nonlinear':records,
            'constant_mu':linear,'incompatible_constant_rhs_rejected':rejected,
            'all_controls_converged': all(r['converged'] for r in records) and linear['converged']}


def convex_readout(grid, u, lam=.08, nu=.45, ustar=None):
    ustar=float(np.std(u)) if ustar is None else float(ustar)
    phi0=-u/ustar
    shift=float(phi0.max())
    weight=np.exp((phi0-shift)/(2*nu))
    psi=np.fft.ifftn(np.fft.fftn(weight)*np.exp(-nu*lam*grid.k2)).real
    if not np.all(np.isfinite(psi)) or psi.min()<=0:
        raise ArithmeticError('Nonpositive sampled heat field: do not take its logarithm.')
    phi=shift+2*nu*np.log(psi); pk=np.fft.fftn(phi)
    h=np.empty(u.shape+(3,3))
    for i in range(3):
        for j in range(i,3):
            h[...,i,j]=h[...,j,i]=(1. if i==j else 0.)-lam*np.fft.ifftn(grid.k[i]*grid.k[j]*pk).real
    eigen=np.linalg.eigvalsh(h)
    density=np.linalg.det(h)
    if eigen.min()<=0:
        raise ArithmeticError('Sampled Hessian is not positive definite; grid must be refined.')
    center_phase=np.exp(1j*np.pi*sum(grid.k))
    center_h=np.eye(3)
    for i in range(3):
        for j in range(3):
            center_h[i,j]-=lam*float(np.sum(grid.k[i]*grid.k[j]*pk*center_phase).real/u.size)
    report={'lambda':lam,'nu':nu,'s_U':-1,'U_star':ustar,'normalization':'U_star=std(U) on the primary fixture, then held fixed for refinement; no production source registration',
            'heat_min':float(psi.min()),'hessian_eigenvalue_min':float(eigen.min()),
            'density_min':float(density.min()),'density_max':float(density.max()),
            'density_mean':float(density.mean()),'mass_residual':float(abs(density.mean()-1)),
            'density_renormalized':False,'viscosity_removal_tested':False,
            'center_density_from_potential_fourier_interpolant':float(np.linalg.det(center_h))}
    return report, {'Phi0':phi0,'Phi':phi,'psi':psi,'hessian':h,'rho_shadow':density}


def source_fixture(grid):
    radius=np.sqrt(sum(((x-np.pi+np.pi)%grid.length-np.pi)**2 for x in grid.xyz))
    sigma=.40
    normalizer=(np.sqrt(2*np.pi)*sigma*math.erf(np.pi/(np.sqrt(2)*sigma)))**3
    raw=np.exp(-.5*(radius/sigma)**2)/normalizer
    contrast=raw-raw.mean()
    return radius,raw,contrast


def fourier_interpolate_odd(values,new_n):
    old_n=values.shape[0]
    if old_n%2==0 or new_n%2==0 or new_n<old_n:
        raise ValueError('Interpolation requires odd grids and new_n >= old_n.')
    centered=np.fft.fftshift(np.fft.fftn(values))
    padded=np.zeros((new_n,)*3,dtype=complex)
    start=(new_n-old_n)//2
    padded[start:start+old_n,start:start+old_n,start:start+old_n]=centered
    return np.fft.ifftn(np.fft.ifftshift(padded)).real*(new_n/old_n)**3


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--grid',type=int,default=33)
    parser.add_argument('--max-iterations',type=int,default=4000)
    parser.add_argument('--tolerance',type=float,default=1e-7)
    parser.add_argument('--refinement-grid',type=int,default=65,
                        help='Odd refinement grid; 0 skips the optional comparison. The primary a0 and U_star are frozen.')
    args=parser.parse_args()
    start=time.monotonic()
    cochains={'regular_16cell_ball':build_4ball_simplicial_complex(False),'affine_skew_ball':build_4ball_simplicial_complex(True)}
    curves_report,x,reference,curves=constitutive_curve_comparison()
    controls=manufactured_controls()
    if not controls['all_controls_converged'] or not controls['incompatible_constant_rhs_rejected']:
        raise RuntimeError('Manufactured PDE controls did not pass.')
    grid=PeriodicGrid(args.grid)
    radius,raw,contrast=source_fixture(grid); rhs=4*np.pi*contrast
    un=grid.inverse_negative_laplacian(rhs)
    gn=np.sqrt(sum(v*v for v in grid.grad(un)))
    a0=float(gn.max()/10.)
    u,pde=solve_periodic(grid,rhs,a0,tolerance=args.tolerance,max_updates=args.max_iterations)
    if not pde['converged']:
        Path('tcgs_v10_geometry_closure_failure.json').write_text(json.dumps({'reason':'AQUAL convergence target not reached','pde':pde},indent=2)+'\n')
        raise RuntimeError('AQUAL iteration cap reached; no successful verification is reported.')
    convex,fields=convex_readout(grid,u)
    ga=np.sqrt(sum(v*v for v in grid.grad(u)))
    edges=np.linspace(1.5*grid.dx,2.5,13)
    rm=[];gnp=[];gap=[]
    for left,right in zip(edges[:-1],edges[1:]):
        mask=(radius>=left)&(radius<right)
        rm.append((left+right)/2);gnp.append(float(gn[mask].mean()/a0));gap.append(float(ga[mask].mean()/a0))
    shadow=fields['rho_shadow']; volume=grid.length**3
    raw_feedback=(shadow-1)/volume
    projected_feedback=(shadow-shadow.mean())/volume
    feedback={'scope':'Diagnostic under the declared matching-unit-total-mass conversion, not a physical source identification.',
              'matching_total_mass':1.,'reference_density':1/volume,
              'relative_l2_contrast_mismatch':rms(raw_feedback-contrast)/rms(contrast),
              'mean_zero_projected_relative_l2_contrast_mismatch':rms(projected_feedback-contrast)/rms(contrast),
              'raw_feedback_mean':float(raw_feedback.mean()),
              'density_fed_back_into_AQUAL':False,'fixed_point_solved':False}
    peak_source=np.unravel_index(int(raw.argmax()),raw.shape)
    peak_shadow=np.unravel_index(int(shadow.argmax()),shadow.shape)
    convex['source_peak_index']=list(map(int,peak_source));convex['shadow_peak_index']=list(map(int,peak_shadow))
    source_peaks=np.isclose(raw,raw.max(),rtol=1e-10,atol=0)
    shadow_peaks=np.isclose(shadow,shadow.max(),rtol=1e-10,atol=0)
    convex['single_argmax_equal']=peak_source==peak_shadow
    convex['peak_set_relative_tolerance']=1e-10
    convex['source_peak_gridpoint_count']=int(source_peaks.sum())
    convex['shadow_peak_gridpoint_count']=int(shadow_peaks.sum())
    convex['peak_sets_equal_on_this_symmetric_fixture']=bool(np.array_equal(source_peaks,shadow_peaks))
    refinement={'executed':False}
    if args.refinement_grid:
        fine=PeriodicGrid(args.refinement_grid)
        if fine.n<=grid.n:
            raise ValueError('--refinement-grid must exceed --grid, or be 0.')
        _,raw_f,contrast_f=source_fixture(fine)
        uf,pdef=solve_periodic(fine,4*np.pi*contrast_f,a0,tolerance=args.tolerance,
                              max_updates=args.max_iterations)
        if not pdef['converged']:
            raise RuntimeError('Refinement did not meet the AQUAL target.')
        cf,ff=convex_readout(fine,uf,ustar=convex['U_star'])
        u_interp=fourier_interpolate_odd(u,fine.n)
        rho_interp=fourier_interpolate_odd(shadow,fine.n)
        refinement={'executed':True,'N':fine.n,'a0_code_frozen':a0,'U_star_frozen':convex['U_star'],
                    'source_rule':'Same analytically normalized periodic minimum-image Gaussian; only the sampled mean is removed for compatibility.',
                    'raw_source_mass':float(raw_f.sum()*fine.dx**3),
                    'relative_U_l2_difference':rms(uf-u_interp)/rms(uf),
                    'relative_density_l2_difference':rms(ff['rho_shadow']-rho_interp)/rms(ff['rho_shadow']),
                    'aqual_solver':pdef,'convex_readout_3d':cf,
                    'scope':'One fixed-parameter spatial comparison, not an asymptotic error estimate, zero-mu-floor limit or viscosity-removal study.'}
    source={'N':grid.n,'L':grid.length,'gaussian_sigma':.40,'raw_mass':float(raw.sum()*grid.dx**3),
            'source_normalization':'Analytic integral over the periodic minimum-image cube; no grid-dependent raw-density normalization.',
            'mean_density':float(raw.mean()),'contrast_mean':float(contrast.mean()),
            'rhs_factor':4*np.pi,'a0_code':a0,'a0_code_rule':'max(abs(grad U_Newton))/10; fixture scale, not physical a_star prediction',
            'beta':.45,'delta':1e-4,'zero_mu_floor_limit_tested':False,
            'grid_nullspace':'Only constant mode because N is odd.',
            'source_status':'Prescribed periodic Gaussian-minus-mean; not derived from Xi.'}
    profiles={'radius':rm,'newtonian_g_over_a0':gnp,'aqual_g_over_a0':gap,
              'outer_sqrt_r_g_ratio':float(np.sqrt(gap[-1]/gnp[-1])),
              'scope':'Shell-averaged field magnitudes and sqrt(r*mean|g|) visualization in a periodic box, not orbit solutions.'}
    summary={'revision':'V10 verified finite fixtures','scope':'Exact-form cochain checks, analytic curve comparison, and converged one-way prescribed-source AQUAL/readout. No production or observational gate is closed.',
             'verification_program_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             'runtime':{'python':platform.python_version(),'numpy':np.__version__,'matplotlib':matplotlib.__version__},
             'gate_b_4d_cochains':cochains,'constitutive_curve_comparison':curves_report,
             'manufactured_pde_controls':controls,'source_fixture':source,'aqual_solver':pde,
             'convex_readout_3d':convex,'feedback_diagnostic':feedback,'radial_profiles':profiles,
             'spatial_refinement':refinement,
             'elapsed_seconds':time.monotonic()-start}
    fields.update(U=u,U_Newton=un,rho_raw=raw,rho_contrast=contrast,rhs=rhs,
                  radius=radius,grad_magnitude_Newton=gn,grad_magnitude_AQUAL=ga)
    np.savez_compressed('tcgs_v10_geometry_closure_fields.npz',**fields)
    summary['field_archive_sha256']=hashlib.sha256(Path('tcgs_v10_geometry_closure_fields.npz').read_bytes()).hexdigest()
    fig,axes=plt.subplots(1,3,figsize=(15.2,4.7))
    axes[0].semilogx(x,np.zeros_like(x),'k-',lw=1,label='Empirical RAR reference curve')
    for name,label in [('mu_n=1 (simple)',r'$\mu_1$ (simple)'),('mu_n=2 (standard)',r'$\mu_2$ (standard)'),('mu_foam_wall (beta=0.45)',r'$\mu_{\rm wall},\ \beta=0.45$')]:
        axes[0].semilogx(x,np.log10(curves[name]/reference),label=label)
    axes[0].set(xlabel=r'$g_{\rm bar}/a_*$',ylabel='Difference from reference curve (dex)',title='Analytic interpolation comparison')
    axes[0].legend(fontsize=7.5);axes[0].grid(alpha=.25)
    vn=np.sqrt(np.array(rm)*np.array(gnp));va=np.sqrt(np.array(rm)*np.array(gap))
    axes[1].plot(rm,va/va[-1],'o-',label='Regularized AQUAL')
    axes[1].plot(rm,vn/va[-1],'--',label='Newtonian Poisson')
    axes[1].set(xlabel='Radius (periodic box units)',ylabel=r'$\sqrt{r\langle |g|\rangle}$, normalized',title=f'Prescribed source, N={grid.n}; residual={pde["final_relative_residual"]:.2e}')
    axes[1].legend(fontsize=8);axes[1].grid(alpha=.25)
    k=int(round(grid.n/2))
    im=axes[2].imshow(np.log1p(shadow[:,:,k]).T,origin='lower',extent=[0,grid.length,0,grid.length],cmap='magma')
    fig.colorbar(im,ax=axes[2],fraction=.046,pad=.04,label=r'$\log(1+\rho_{\rm shadow})$')
    axes[2].set(title=f'One-way convex readout; nearest central slice\nmin eig(H)={convex["hessian_eigenvalue_min"]:.3f}, mass error={convex["mass_residual"]:.2e}',xlabel='x',ylabel='y')
    fig.suptitle('TCGS-SEQUENTION: finite geometric and prescribed-source verification',fontsize=12,fontweight='bold')
    fig.tight_layout();fig.savefig('tcgs_v10_geometry_closure.png',dpi=200,bbox_inches='tight');plt.close(fig)
    Path('tcgs_v10_geometry_closure_results.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'N':grid.n,'updates':pde['updates'],'final_relative_residual':pde['final_relative_residual'],'min_hessian_eigenvalue':convex['hessian_eigenvalue_min'],'mass_error':convex['mass_residual'],'feedback_mismatch':feedback['relative_l2_contrast_mismatch'],'manufactured_controls_converged':controls['all_controls_converged']},indent=2))


if __name__=='__main__':
    main()
