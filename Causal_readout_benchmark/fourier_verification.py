"""Check Nishikawa's Fourier symbol with exact formal series and numerical controls.

Run: python fourier_verification.py --output results
The sampled root table is a diagnostic. An interior root count follows
independently from positive real parts, as shown in the methods manuscript.
"""
import argparse
import csv
import json
from pathlib import Path
from math import factorial

import numpy as np
import sympy as sp

from fv_system import fourier_coefficients, mode_matrix, physical_balance, solve_grid


def series_check():
    """Exact order-four check using truncated series over Q[i,Co,Fo]."""
    degree = 4
    c, d = sp.symbols("Co Fo", real=True)
    i, rat = sp.I, sp.Rational

    def const(x):
        return [sp.sympify(x)] + [sp.S.Zero] * degree

    def add(*args):
        return [sp.expand(sum(p[j] for p in args)) for j in range(degree + 1)]

    def scale(p, k):
        return [sp.expand(k * v) for v in p]

    def mul(p, q):
        return [sp.expand(sum(p[j] * q[n-j] for j in range(n+1)))
                for n in range(degree + 1)]

    def expzero(p):
        assert p[0] == 0
        e = const(1)
        for n in range(1,degree+1):
            e[n] = sp.expand(sum(j*p[j]*e[n-j] for j in range(1,n+1)) / n)
        return e

    one = const(1)
    sine = [0,1,0,-rat(1,6),0]
    cosine = [1,0,-rat(1,2),0,rat(1,24)]
    adv = add(one,scale(expzero([0,-i,0,0,0]),-1))
    A = scale(add(one,scale(cosine,2)),rat(1,12))
    physical = [0,-i*c,-d,i*c*(c**2-1)/12,
                5*c**2*d/36-c*(3*c**3+4*c**2+4*c+3)/24]
    z = expzero(physical)
    zinv = expzero(scale(physical,-1))
    triple = add(zinv,one,z)
    T = mul(add(one,scale(zinv,-1)),add(one,mul(A,add(z,scale(zinv,-1)))))
    F = mul(adv,add(one,scale(mul(sine,triple),i/6)))
    H = add(scale(add(one,scale(cosine,-1)),rat(8,3)),
            scale(mul(mul(sine,sine),triple),-rat(1,9)))
    residual = add(T,scale(F,c),scale(H,d))
    if any(v != 0 for v in residual):
        raise ArithmeticError(f"order-four physical exponent failed: {residual}")

    # Unit-circle real parts derived using 1−cos²(phi) and 1−cos²(theta).
    x, y = sp.symbols("x y", real=True)
    m = (1+2*x)/3
    real_part = [1-y - m*(1-y*y)/2,
                 1-x-(1-x*x)*(1+2*y)/6,
                 rat(8,3)*(1-x)-(1-x*x)*(1+2*y)/9]
    factored = [(1-y)*(1-m*(1+y)/2),
                (1-x)*(1-(1+x)*(1+2*y)/6),
                (1-x)*(rat(8,3)-(1+x)*(1+2*y)/9)]
    assert all(sp.expand(a-b)==0 for a,b in zip(real_part,factored))
    return {
        "log_physical_root_coefficients_theta_1_to_4": [str(sp.expand(v)) for v in physical[1:]],
        "symbol_coefficients_theta_0_to_4_after_substitution": list(map(str,residual)),
        "unit_circle_real_part_factors":list(map(str,factored)),
        "expansion_regime":"fixed Co,Fo; this Taylor check does not establish a uniform joint limit",
    }


def sampled_roots():
    """Root magnitudes incl exact algebraic degree drops on targeted inputs."""
    angles = np.unique(np.r_[np.linspace(0, np.pi, 121),1.0,2*np.pi/3,np.pi/2])
    axis = [0.0,1.e-3,0.1,0.5,0.75,1.0,2.0,5.0,10.0,100.0,1000.0]
    rows = []
    for theta in angles:
        for co in axis:
            for fo in axis:
                poly = fourier_coefficients(theta,co,fo)
                # Two exact degeneracies included in the grid. Floating-point
                # near-zero coefficients elsewhere are left untouched.
                drop_a = theta == np.pi/2 and co == 0.0 and fo == 0.75
                drop_b = theta == 2*np.pi/3 and co == 0.0 and fo == 0.0
                if drop_a or drop_b:
                    assert abs(poly[0]) < 1.e-15
                    poly[0] = 0
                if theta == 2*np.pi/3:
                    assert abs(poly[-1]) < 1.e-15
                    poly[-1] = 0
                roots = sorted(abs(np.roots(poly)))
                count_infinite = 3-len(roots)
                reciprocal_max = 0.0 if count_infinite else 1/roots[-1]
                rows.append({
                    "theta":theta,"Co":co,"Fo":fo,"n_infinity":count_infinite,
                    "small_magnitude":roots[0],"middle_magnitude":roots[1],
                    "backward_reciprocal_magnitude":reciprocal_max,
                })
    return rows


def matrix_check():
    """Independent physical residual, modal stencil coefficients and exact roots."""
    rng = np.random.default_rng(20261203)
    matrix_err = spectral_err = solve_err = balance_err = 0.0
    M, N, h, dt = 13, 12, 0.13, 0.04
    coeffs = [(0,0),(1,0),(0,1),(0.6,0.04)]
    for scheme in ("upwind","central"):
        for a,D in coeffs:
            u = rng.standard_normal((N+1,M))
            forcing = rng.standard_normal(u.shape)
            inflow = rng.standard_normal(M)
            raw = physical_balance(u,inflow, forcing,h,dt,a,D,scheme)
            w = np.full(N+1,dt);w[[0,-1]] /= 2.0
            uh = np.fft.fft(u,axis=1)
            values = np.zeros(uh.shape, complex)
            for k,theta in enumerate(2*np.pi*np.arange(M)/M):
                J = mode_matrix(theta,N,h,dt,a,D,scheme)
                values[:,k] = J @ uh[:,k]
                if scheme=="upwind":
                    n=5
                    row = J.getrow(n).toarray().ravel()
                    coeff = fourier_coefficients(theta,a*dt/h,D*dt/h**2)
                    spectral_err = max(spectral_err, np.max(abs(row[n-2:n+2][::-1]-coeff)))
            measured = np.fft.ifft(values,axis=1).real-w[:,None]*forcing
            measured[0] -= inflow
            matrix_err=max(matrix_err,float(np.max(abs(measured-raw))))
            solved=solve_grid(inflow,forcing,h,dt,a,D,scheme)
            solve_err=max(solve_err,float(np.max(abs(physical_balance(solved,inflow,forcing,h,dt,a,D,scheme)))))
            balance_err=max(balance_err,float(h*abs(np.sum(solved[-1]-inflow)-np.sum(w[:,None]*forcing))))
    assert max(matrix_err,spectral_err,solve_err,balance_err)<2e-12

    # Figure 3a describes a sampled envelope. 1/(2+sqrt(5)) has an
    # unambiguous, well-conditioned limiting value at zero wave number.
    roots = np.sort(np.roots(fourier_coefficients(0.,2.,5.)).real)
    reference = np.array([-2-np.sqrt(5), np.sqrt(5)-2, 1.])
    assert np.max(abs(roots-reference))<2e-14
    return {"physical_vs_fourier_integrated_residual_max":matrix_err,
            "interior_row_vs_cubic_max":float(spectral_err),
            "direct_face_balance_solved_max":solve_err,
            "periodic_mass_balance_solved_max":balance_err,
            "uniform_roots_computed": roots.tolist(),
            "uniform_roots_max_error":float(np.max(abs(roots-reference)))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path("results"))
    args=parser.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    rows=sampled_roots()
    with (args.output/"fourier_root_sample.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys())
        writer.writeheader();writer.writerows(rows)
    report={**series_check(),**matrix_check(),"sampled_mode_cases":len(rows),
            "sampled_max_backward_reciprocal":max(row["backward_reciprocal_magnitude"] for row in rows),
            "sampled_max_middle_magnitude":max(row["middle_magnitude"] for row in rows),
            "sampled_degree_drops":sum(row["n_infinity"]!=0 for row in rows)}
    with (args.output/"fourier_checks.json").open("w") as f:
        json.dump(report,f,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(report,indent=2))


if __name__ == "__main__":
    main()
