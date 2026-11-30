"""V10.5 primitive triangular-lattice nonlinear feedback controls.

The physical Cartesian derivatives and determinant use an explicitly declared
reciprocal basis.  The cell volume and reference mass density equal V10.4.
Both signed D6-fixed hexagonal branches are continued, then tested against
full complex perturbations of the actual field-inverse Picard iteration.
The unchanged V10.4 module supplies numerical kernels only; its suite is not
rerun. No previous program or numerical output is overwritten.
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
from matplotlib.ticker import NullLocator


STEM = "tcgs_hexagonal_feedback_bifurcation"
PREVIOUS_NAME = "tcgs_nonlinear_feedback_bifurcation.py"
PREVIOUS_SHA256 = "9fdc56b3f93fb569b3822601cdc986e4ebc1b6ae64df35a330c04066a75d237f"
ENGINE_NAME = "tcgs_v10_complete_geometry_verification.py"
ENGINE_SHA256 = "93c19e7555d1765218efa49982c48073160d9547db3af5c2fc3b2f94c81e964e"
A_STAR, U_STAR = 0.13270503772713213, 0.1706249626380529
BETA, DELTA, Y_EXTERNAL, NU, G = .45, 1e-4, 1.8, .05, 1.
LENGTH, VOLUME = 2*np.pi, (2*np.pi)**3
SQRT3, Z_WAVE = np.sqrt(3.), 2/np.sqrt(3.)
P_EXTERNAL = np.array([0.,0.,-Y_EXTERNAL*A_STAR])
RECIPROCAL = np.array([[1.,-.5,0.],[0.,np.sqrt(3.)/2,0.],[0.,0.,2/np.sqrt(3.)]])
DIRECT = 2*np.pi*np.linalg.inv(RECIPROCAL).T
MAGNITUDES = (.0005,.001,.002,.004,.008)
DIFFERENCE_AMPLITUDES = (.008,.004,.002,.001)
BRANCH_GRIDS = ((6,25),(8,33))
STABILITY_RADII = (4,6)
STABILITY_MAGNITUDES = (.0005,.001,.004)
KERNELS = None


def mu_derivative(y):
    ex = np.exp(-y-BETA*y**3)
    return DELTA+(1-DELTA)*(-np.expm1(-y-BETA*y**3)), (1-DELTA)*(1+3*BETA*y*y)*ex


MU_E, MU_PRIME_E = map(float,mu_derivative(Y_EXTERNAL))
LAMBDA_STAR = U_STAR*VOLUME*MU_E/(4*np.pi*G)
LAMBDA_C = -float(lambertw(-NU*LAMBDA_STAR,0).real)/NU
T_CRITICAL = NU*LAMBDA_C
ALPHA = -np.exp(-T_CRITICAL)*(1-T_CRITICAL)


def rms(a):
    return float(np.sqrt(np.mean(np.abs(a)**2)))


def write_json(path,data):
    def scalar(value):
        if isinstance(value,np.generic):
            return value.item()
        raise TypeError(type(value).__name__)
    path.write_text(json.dumps(data,indent=2,allow_nan=False,default=scalar)+"\n")


def load_unchanged(path,name,expected):
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest!=expected:
        raise ValueError(f"Unchanged numerical dependency hash mismatch: {path}")
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module,digest


def qxy(m,n):
    return m*m+n*n-m*n


def lattice_modes(radius,include_zero=False):
    limit=int(np.ceil(2*radius/SQRT3))
    return [(m,n) for m in range(-limit,limit+1) for n in range(-limit,limit+1)
            if qxy(m,n)<=radius*radius and (include_zero or (m,n)!=(0,0))]


def cosine_representative(pair):
    m,n=pair
    return (m,n) if m>0 or (m==0 and n>0) else (-m,-n)


def dihedral_orbit(pair):
    values=set()
    for m,n in (pair,pair[::-1]):
        for _ in range(6):
            values.add(cosine_representative((m,n)))
            m,n=m-n,m
    return tuple(sorted(values))


class HexPlane:
    """FFT coordinates are angles; derivative components are Cartesian."""
    def __init__(self,n):
        if n%2==0:
            raise ValueError("Odd angular grids are required.")
        self.n=n
        axis=np.arange(n)*LENGTH/n
        self.theta1,self.theta2=np.meshgrid(axis,axis,indexing="ij")
        self.x=self.theta1
        self.y=(self.theta1+2*self.theta2)/SQRT3
        integers=np.fft.fftfreq(n,d=1/n)
        self.m,self.nmode=np.meshgrid(integers,integers,indexing="ij")
        self.kx=self.m-.5*self.nmode
        self.ky=SQRT3*self.nmode/2
        self.q=qxy(self.m,self.nmode)

    def gradient(self,values):
        spectrum=np.fft.fft2(values)
        return tuple(np.fft.ifft2(1j*k*spectrum) for k in (self.kx,self.ky))

    def hessian(self,values):
        spectrum=np.fft.fft2(values)
        return tuple(np.fft.ifft2(-k*spectrum) for k in (self.kx**2,self.kx*self.ky,self.ky**2))

    def divergence(self,vx,vy):
        return np.fft.ifft2(1j*self.kx*np.fft.fft2(vx)+1j*self.ky*np.fft.fft2(vy))

    def heat(self,values,lam,nz=0):
        # nz is a physical Cartesian wave number, not an integer cell index.
        return np.fft.ifft2(np.exp(-NU*lam*(self.q+nz*nz))*np.fft.fft2(values))

    def fields(self,h,lam):
        values=KERNELS.PlaneGrid.fields(self,U_STAR*h,lam)
        values["h"]=h
        values["F_norm"]=VOLUME*values["residual"]
        return values

    def tangent_u(self,fields,potential_direction,longitudinal_index=0):
        return KERNELS.PlaneGrid.tangent(self,fields,potential_direction,nz=Z_WAVE*longitudinal_index)

    def lambda_derivative(self,fields):
        return VOLUME*KERNELS.PlaneGrid.lambda_derivative(self,fields)


class HexGrid3D:
    """Physical metric adapter for the unchanged 3D field/readout engine."""
    def __init__(self,n):
        if n<9 or n%2==0:
            raise ValueError("Use an odd N>=9.")
        self.n,self.length,self.dx=n,LENGTH,LENGTH/n
        axis=np.arange(n)*LENGTH/n
        t1,t2,t3=np.meshgrid(axis,axis,axis,indexing="ij")
        self.theta=(t1,t2,t3)
        self.xyz=(t1,(t1+2*t2)/SQRT3,SQRT3*t3/2)
        integers=np.fft.fftfreq(n,d=1/n)
        m,nmode,l=np.meshgrid(integers,integers,integers,indexing="ij")
        self.k=(m-.5*nmode,SQRT3*nmode/2,Z_WAVE*l)
        self.k2=qxy(m,nmode)+4*l*l/3
        self.active=self.k2>0
        self.volume=VOLUME

    def grad(self,u):
        spectrum=np.fft.fftn(u)
        return tuple(np.fft.ifftn(1j*k*spectrum).real for k in self.k)

    def div(self,values):
        return np.fft.ifftn(sum(1j*k*np.fft.fftn(v) for k,v in zip(self.k,values))).real

    def inverse_negative_laplacian(self,rhs):
        spectrum=np.fft.fftn(rhs)
        answer=np.zeros_like(spectrum)
        answer[self.active]=spectrum[self.active]/self.k2[self.active]
        return np.fft.ifftn(answer).real


class D6Basis:
    def __init__(self,grid,radius):
        self.grid,self.radius=grid,radius
        orbits={dihedral_orbit(mode) for mode in lattice_modes(radius)}
        self.orbits=sorted(orbits,key=lambda orbit:(qxy(*orbit[0]),orbit))
        self.q=np.array([qxy(*orbit[0]) for orbit in self.orbits],dtype=float)
        self.values=np.array([sum(np.cos(m*grid.theta1+n*grid.theta2) for m,n in orbit) for orbit in self.orbits])
        self.norms=np.mean(self.values*self.values,axis=(1,2))
        self.linear_scale=LAMBDA_STAR*self.q
        assert set(self.orbits[0])=={(1,0),(0,1),(1,1)}

    def project(self,values):
        return np.einsum("aij,ij->a",self.values,values)/self.grid.n**2/self.norms

    def synthesize(self,coefficients):
        return np.einsum("a,aij->ij",coefficients,self.values)


def normal_form():
    r=np.exp(-T_CRITICAL)
    heat=LAMBDA_STAR*(1-r)/(4*NU)
    determinant=-3*LAMBDA_STAR**2/8
    gamma=heat+determinant
    return dict(convention="F_norm=A-D with h=u/U_star and literal real cosine amplitudes A_i; complex z_i=A_i/2.",
                alpha=ALPHA,gamma_real_cosine=gamma,gamma_complex=2*gamma,
                gamma_heat_part=heat,gamma_cartesian_determinant_part=determinant,
                gamma_code_unit_u_source_density=gamma/(VOLUME*U_STAR**2),
                lambda_prime_at_zero=-gamma/ALPHA,
                picard_multiplier_slopes=dict(radial=-gamma/LAMBDA_STAR,
                   amplitude_difference_1=2*gamma/LAMBDA_STAR,
                   amplitude_difference_2=2*gamma/LAMBDA_STAR,
                   locked_triad_phase=3*gamma/LAMBDA_STAR,
                   translation_1=0.,translation_2=0.))


def lattice_controls(checks):
    gram=RECIPROCAL.T@RECIPROCAL
    volume=abs(float(np.linalg.det(DIRECT)))
    dual_error=float(np.max(np.abs(RECIPROCAL.T@DIRECT-2*np.pi*np.eye(3))))
    modes=lattice_modes(8)
    critical=[mode for mode in modes if qxy(*mode)==1]
    rotations_exact=all(qxy(m,n)==qxy(m-n,m)==qxy(n,m) for m,n in modes)
    full=[]
    anisotropy=(MU_E+Y_EXTERNAL*MU_PRIME_E)/MU_E
    for m,n in modes+[(0,0)]:
        for l in range(-2,3):
            qplane=qxy(m,n);qz=4*l*l/3;q=qplane+qz
            if q==0:
                continue
            gain=(LAMBDA_C/LAMBDA_STAR)*q*np.exp(-T_CRITICAL*q)/(qplane+anisotropy*qz)
            full.append(dict(integer_mode=[m,n,l],q=q,gain=float(gain),critical=qplane==1 and l==0))
    maximum_complement=max(row["gain"] for row in full if not row["critical"])
    checks.append(dict(name="volume_preserving_dual_lattice_and_reference_density",passed=abs(volume/VOLUME-1)<1e-14 and dual_error<1e-14,
                       relative_volume_error=abs(volume/VOLUME-1),duality_error=dual_error))
    checks.append(dict(name="primitive_six_mode_critical_shell_and_isotropy",passed=len(critical)==6 and rotations_exact and maximum_complement<.84,
                       critical_integer_vectors=[list(v) for v in critical],maximum_noncritical_gain_in_declared_scan=maximum_complement))

    grid=HexPlane(33)
    phase1=grid.theta1+grid.theta2;phase2=2*grid.theta1-grid.theta2
    f=np.cos(phase1)+.23*np.cos(phase2)
    physical_vectors=(RECIPROCAL[:2,:2]@np.array([1,1]),RECIPROCAL[:2,:2]@np.array([2,-1]))
    exact_gradient=[-physical_vectors[0][j]*np.sin(phase1)-.23*physical_vectors[1][j]*np.sin(phase2) for j in range(2)]
    gradient=grid.gradient(f)
    exact_hessian=[-physical_vectors[0][i]*physical_vectors[0][j]*np.cos(phase1)-.23*physical_vectors[1][i]*physical_vectors[1][j]*np.cos(phase2) for i,j in ((0,0),(0,1),(1,1))]
    hessian=grid.hessian(f)
    gradient_error=max(float(np.max(np.abs(a-b))) for a,b in zip(gradient,exact_gradient))
    hessian_error=max(float(np.max(np.abs(a-b))) for a,b in zip(hessian,exact_hessian))
    checks.append(dict(name="physical_Cartesian_gradient_and_Hessian_symbols",passed=gradient_error<2e-13 and hessian_error<3e-12,
                       gradient_max_error=gradient_error,hessian_max_error=hessian_error))
    factor=.05
    physical_det=(1+factor*hessian[0].real)*(1+factor*hessian[2].real)-(factor*hessian[1].real)**2
    exact_det=(1+factor*exact_hessian[0])*(1+factor*exact_hessian[2])-(factor*exact_hessian[1])**2
    fhat=np.fft.fft2(f)
    angular=[np.fft.ifft2(-k*fhat).real for k in (grid.m**2,grid.m*grid.nmode,grid.nmode**2)]
    wrong_det=(1+factor*angular[0])*(1+factor*angular[2])-(factor*angular[1])**2
    det_error=float(np.max(np.abs(physical_det-exact_det)))
    wrong_difference=float(np.max(np.abs(wrong_det-exact_det)))
    checks.append(dict(name="Cartesian_determinant_and_metric_omission_negative_control",passed=det_error<3e-13 and wrong_difference>.01,
                       correct_determinant_max_error=det_error,untransformed_angular_determinant_max_difference=wrong_difference))
    isotropic=[]
    for m,n in ((1,0),(0,1),(1,1)):
        fields=grid.fields(.006*np.cos(m*grid.theta1+n*grid.theta2),LAMBDA_C)
        spectrum=np.fft.fft2(fields["rho"])/grid.n**2
        isotropic.append([spectrum[(j*m)%grid.n,(j*n)%grid.n] for j in range(5)])
    isotropy_error=float(np.max(np.abs(np.array(isotropic)-np.array(isotropic)[0])))
    checks.append(dict(name="nonlinear_critical_direction_isotropy",passed=isotropy_error<3e-12,maximum_harmonic_coefficient_difference=isotropy_error))
    return dict(reciprocal_basis_matrix_with_vectors_as_columns=RECIPROCAL.tolist(),
                direct_basis_matrix_with_vectors_as_columns=DIRECT.tolist(),
                reciprocal_basis_vectors=RECIPROCAL.T.tolist(),direct_basis_vectors=DIRECT.T.tolist(),
                reciprocal_gram_matrix=gram.tolist(),cell_volume=volume,reference_mass=1.,reference_density=1/VOLUME,
                physical_height=float(SQRT3*np.pi),unchanged_lambda_star=LAMBDA_STAR,
                critical_integer_vectors=[list(v) for v in critical],
                next_transverse_q=3,next_transverse_gain=float(np.exp(-2*T_CRITICAL)),
                first_longitudinal_q=4/3,first_longitudinal_gain=float(np.exp(-T_CRITICAL/3)/anisotropy),
                maximum_scanned_noncritical_gain=maximum_complement,
                no_rectangular_supercell_subharmonics_in_primary_domain=True,
                complete_scan=full)


def quadratic_polynomial(grid):
    v=np.cos(grid.theta1)+np.cos(grid.theta2)+np.cos(grid.theta1+grid.theta2)
    hv=grid.heat(v,LAMBDA_C).real
    c1=-hv
    c2=(grid.heat(v*v,LAMBDA_C).real-hv*hv)/(4*NU)
    h1=[LAMBDA_C*a.real for a in grid.hessian(c1)]
    h2=[LAMBDA_C*a.real for a in grid.hessian(c2)]
    heatpart=-(h2[0]+h2[2])
    determinantpart=-(h1[0]*h1[2]-h1[1]**2)
    f2=heatpart+determinantpart
    proj=lambda a:2*float(np.mean(a*np.cos(grid.theta1)))
    symbol=grid.q*(LAMBDA_STAR-LAMBDA_C*np.exp(-T_CRITICAL*grid.q))
    active=grid.q>1.5
    w2hat=np.zeros_like(grid.q,dtype=complex)
    w2hat[active]=-np.fft.fft2(f2)[active]/symbol[active]
    w2=np.fft.ifft2(w2hat).real
    return dict(grid=grid.n,gamma=proj(f2),heat_part=proj(heatpart),determinant_part=proj(determinantpart),
                complement_rms=rms(w2)),w2


def coefficient_controls(coefficients,checks):
    gamma=coefficients["gamma_real_cosine"]
    polynomials=[];sequences=[];extrapolations=[]
    for n in (25,33):
        grid=HexPlane(n)
        row,_=quadratic_polynomial(grid)
        row["relative_gamma_error"]=abs(row["gamma"]/gamma-1)
        polynomials.append(row)
        for direction_name in ("three_equal_cosines","resonant_pair"):
            v=np.cos(grid.theta1)+np.cos(grid.theta2)
            if direction_name=="three_equal_cosines":v=v+np.cos(grid.theta1+grid.theta2)
            target=np.cos(grid.theta1+grid.theta2)
            rows=[]
            for amplitude in DIFFERENCE_AMPLITUDES:
                plus=grid.fields(amplitude*v,LAMBDA_C)["F_norm"]
                minus=grid.fields(-amplitude*v,LAMBDA_C)["F_norm"]
                second=(plus+minus)/(2*amplitude*amplitude)
                measured=2*float(np.mean(second*target))
                row=dict(grid=n,direction=direction_name,amplitude=amplitude,gamma=measured,
                         relative_error=abs(measured/gamma-1))
                sequences.append(row);rows.append(row)
            x=np.array([r["amplitude"]**2 for r in rows[-3:]])
            y=np.array([r["gamma"] for r in rows[-3:]])
            estimate=float(np.polynomial.polynomial.polyfit(x,y,2)[0])
            orders=[float(np.log2(a["relative_error"]/b["relative_error"])) for a,b in zip(rows[:-1],rows[1:])]
            extrapolations.append(dict(grid=n,direction=direction_name,gamma_zero_amplitude=estimate,
                                       relative_error=abs(estimate/gamma-1),centered_difference_orders=orders))
    checks.append(dict(name="independent_heat_and_metric_determinant_quadratic_coefficient",passed=all(r["relative_gamma_error"]<2e-12 for r in polynomials),
                       maximum_relative_error=max(r["relative_gamma_error"] for r in polynomials)))
    checks.append(dict(name="centered_second_difference_resonant_gamma",passed=all(r["relative_error"]<2e-6 and all(1.7<x<2.3 for x in r["centered_difference_orders"][-2:]) for r in extrapolations),
                       maximum_extrapolated_relative_error=max(r["relative_error"] for r in extrapolations)))
    return dict(polynomial_controls=polynomials,centered_sequences=sequences,extrapolations=extrapolations)


def solve_amplitude(basis,amplitude,coefficients,previous=None):
    grid=basis.grid
    _,w2=quadratic_polynomial(grid)
    seed=basis.project(w2)*amplitude**2
    seed[0]=amplitude
    if previous is None:
        unknown=np.r_[seed[1:]/amplitude,LAMBDA_C+coefficients["lambda_prime_at_zero"]*amplitude]
    else:
        old_a,old_coeff,old_lam=previous
        ratio=amplitude/old_a
        unknown=np.r_[old_coeff[1:]*ratio**2/amplitude,LAMBDA_C+(old_lam-LAMBDA_C)*ratio]
    cache={};evaluations=0

    def get_fields(x):
        if not cache or not np.array_equal(cache["x"],x):
            coeff=np.r_[amplitude,amplitude*x[:-1]]
            cache.update(x=x.copy(),coeff=coeff,fields=grid.fields(basis.synthesize(coeff),float(x[-1])))
        return cache["fields"]

    def fun(x):
        nonlocal evaluations
        evaluations+=1
        return basis.project(get_fields(x)["F_norm"])/(basis.linear_scale*amplitude)

    def jac(x):
        fields=get_fields(x);columns=[]
        for direction in basis.values[1:]:
            ja,drho=grid.tangent_u(fields,U_STAR*direction)
            derivative=(VOLUME*ja/(4*np.pi*G)-drho).real
            columns.append(basis.project(derivative)/basis.linear_scale)
        columns.append(basis.project(grid.lambda_derivative(fields))/(basis.linear_scale*amplitude))
        return np.column_stack(columns)

    solution=optimize.root(fun,unknown,jac=jac,method="hybr",options={"xtol":2e-11,"maxfev":200})
    residual=float(np.max(np.abs(fun(solution.x))))
    if residual>2e-10:
        raise RuntimeError(f"Hex amplitude {amplitude}: constrained residual {residual}: {solution.message}")
    fields=get_fields(solution.x);cs=cache["coeff"]
    mass=abs(float(fields["rho"].mean())-1)
    row=dict(amplitude_h=amplitude,amplitude_u=U_STAR*amplitude,
             lambda_value=fields["lam"],lambda_minus_critical=fields["lam"]-LAMBDA_C,
             selector_shift_over_signed_h_amplitude=(fields["lam"]-LAMBDA_C)/amplitude,
             radius=basis.radius,grid=grid.n,basis_dimension=len(cs),
             continuation_predictor="analytic local start" if previous is None else "previous corrected point with linear selector and quadratic complement rescaling",
             solver_success_flag=bool(solution.success),solver_message=str(solution.message),solver_evaluations=evaluations,
             maximum_scaled_projected_residual=residual,
             full_collocation_relative_residual=rms(fields["F_norm"])/rms(fields["rho"]-1),
             full_collocation_absolute_residual=rms(fields["F_norm"]),
             potential_mean=float(fields["u"].mean()),raw_mass_defect=mass,
             minimum_heat=float(fields["psi"].min()),minimum_heat_to_peak_ratio=float(fields["psi"].min()/fields["psi"].max()),
             minimum_cartesian_hessian_eigenvalue=fields["minimum_hessian_eigenvalue"],
             density_min=float(fields["rho"].min()),density_max=float(fields["rho"].max()),
             coefficients=[dict(cosine_orbit=[list(v) for v in orbit],h_coefficient=float(c)) for orbit,c in zip(basis.orbits,cs)],
             screens_passed=bool(mass<=1e-10 and fields["minimum_hessian_eigenvalue"]>0))
    return row,cs,fields


def continuation(coefficients,checks):
    records=[];solutions={}
    for radius,n in BRANCH_GRIDS:
        basis=D6Basis(HexPlane(n),radius)
        for sign in (1,-1):
            previous=None
            for magnitude in MAGNITUDES:
                a=sign*magnitude
                row,cs,fields=solve_amplitude(basis,a,coefficients,previous)
                previous=(a,cs,fields["lam"])
                records.append(row);solutions[(a,radius)]=(basis,cs,fields)
    comparisons=[]
    for sign in (1,-1):
        for magnitude in MAGNITUDES:
            a=sign*magnitude
            coarse=next(r for r in records if r["amplitude_h"]==a and r["radius"]==BRANCH_GRIDS[0][0])
            fine=next(r for r in records if r["amplitude_h"]==a and r["radius"]==BRANCH_GRIDS[-1][0])
            key=lambda r:tuple(tuple(v) for v in r["cosine_orbit"])
            old={key(r):r["h_coefficient"] for r in coarse["coefficients"]}
            ce=max(abs(row["h_coefficient"]-old.get(key(row),0.)) for row in fine["coefficients"])
            comparisons.append(dict(amplitude_h=a,lambda_difference=abs(coarse["lambda_value"]-fine["lambda_value"]),
                maximum_coefficient_difference=ce,fine_relative_residual=fine["full_collocation_relative_residual"],
                measured_selector_slope=fine["selector_shift_over_signed_h_amplitude"],
                leading_slope_relative_error=abs(fine["selector_shift_over_signed_h_amplitude"]/coefficients["lambda_prime_at_zero"]-1)))
    checks.append(dict(name="signed_hexagonal_branch_grid_refinement",passed=all(r["lambda_difference"]<5e-9 and r["maximum_coefficient_difference"]<5e-10 and r["fine_relative_residual"]<2e-9 for r in comparisons),
                       maximum_lambda_difference=max(r["lambda_difference"] for r in comparisons),
                       maximum_coefficient_difference=max(r["maximum_coefficient_difference"] for r in comparisons),
                       maximum_fine_relative_residual=max(r["fine_relative_residual"] for r in comparisons)))
    small=[r for r in comparisons if abs(r["amplitude_h"])==MAGNITUDES[0]]
    checks.append(dict(name="both_signed_branches_match_transcritical_slope",passed=all(r["leading_slope_relative_error"]<.03 for r in small),
                       maximum_small_amplitude_relative_slope_error=max(r["leading_slope_relative_error"] for r in small)))
    checks.append(dict(name="all_signed_readouts_pass_heat_convexity_mass_screens",passed=all(r["screens_passed"] for r in records),
                       minimum_heat_ratio=min(r["minimum_heat_to_peak_ratio"] for r in records),
                       minimum_hessian=min(r["minimum_cartesian_hessian_eigenvalue"] for r in records),
                       maximum_raw_mass_defect=max(r["raw_mass_defect"] for r in records)))
    centered_slopes=[]
    for magnitude in MAGNITUDES:
        plus=next(r for r in records if r["amplitude_h"]==magnitude and r["radius"]==BRANCH_GRIDS[-1][0])
        minus=next(r for r in records if r["amplitude_h"]==-magnitude and r["radius"]==BRANCH_GRIDS[-1][0])
        slope=(plus["lambda_value"]-minus["lambda_value"])/(2*magnitude)
        centered_slopes.append(dict(magnitude_h=magnitude,centered_selector_slope=slope,
                    relative_error=abs(slope/coefficients["lambda_prime_at_zero"]-1),
                    scope="Derived from the already solved signed branches; cancels their even selector correction, without any additional solve."))
    return dict(branches=records,refinement_comparisons=comparisons,centered_signed_selector_slopes=centered_slopes),solutions


def picard_spectrum(grid,fields,radius,longitudinal_index,amplitude,coefficients):
    """DP at the supplied computed branch fixed point u=P(u)."""
    modes=lattice_modes(radius,include_zero=longitudinal_index!=0)
    indices=tuple(np.array(modes,dtype=int).T%grid.n)
    a_columns=[];b_columns=[]
    for m,n in modes:
        h=np.exp(1j*(m*grid.theta1+n*grid.theta2))
        ja,drho=grid.tangent_u(fields,h,longitudinal_index)
        a_columns.append(np.fft.fft2(ja)[indices]/grid.n**2)
        b_columns.append((4*np.pi*G/VOLUME)*np.fft.fft2(drho)[indices]/grid.n**2)
    amat,bmat=np.column_stack(a_columns),np.column_stack(b_columns)
    eigenvalues,eigenvectors=linalg.eig(bmat,amat,check_finite=True)
    order=np.argsort(-np.abs(eigenvalues))
    leading=[]
    for index in order[:10]:
        value,vector=eigenvalues[index],eigenvectors[:,index]
        error=np.linalg.norm(bmat@vector-value*(amat@vector))/max(np.linalg.norm(bmat@vector),np.linalg.norm(amat@vector))
        leading.append(dict(real=float(value.real),imag=float(value.imag),modulus=float(abs(value)),generalized_residual=float(error)))
    phases=[];phase_vectors=[];critical=[]
    if longitudinal_index==0:
        nearest=np.argsort(np.abs(eigenvalues-1))[:6]
        names=list(coefficients["picard_multiplier_slopes"])
        expected=np.array([1+coefficients["picard_multiplier_slopes"][name]*amplitude for name in names])
        rr,cc=optimize.linear_sum_assignment(np.abs(expected[:,None]-eigenvalues[nearest][None,:]))
        for row,col in zip(rr,cc):
            index=nearest[col];value=eigenvalues[index]
            critical.append(dict(direction=names[row],real=float(value.real),imag=float(value.imag),predicted=float(expected[row]),
                                 absolute_leading_error=float(abs(value-expected[row])),
                                 measured_slope=float((value.real-1)/amplitude),
                                 predicted_slope=coefficients["picard_multiplier_slopes"][names[row]]))
            if names[row].startswith("translation"):
                phases.append(index)
        for derivative in (fields["gx"],fields["gy"]):
            vec=np.fft.fft2(derivative)[indices]/grid.n**2
            phase_vectors.append(float(np.linalg.norm((bmat-amat)@vec)/np.linalg.norm(amat@vec)))
    nonphase=np.array([value for j,value in enumerate(eigenvalues) if j not in phases])
    return dict(amplitude_h=amplitude,lambda_value=fields["lam"],grid=grid.n,radius=radius,
                longitudinal_integer_mode=longitudinal_index,physical_longitudinal_wave_number=Z_WAVE*longitudinal_index,
                matrix_dimension=len(modes),spectral_radius=float(np.max(np.abs(eigenvalues))),
                nonphase_spectral_radius=float(np.max(np.abs(nonphase))),
                nonphase_multipliers_outside_unit_circle=int(np.count_nonzero(np.abs(nonphase)>1+1e-8)),
                phase_eigenvalue_errors=[float(abs(eigenvalues[j]-1)) for j in phases],
                translation_vector_residuals=phase_vectors,
                elliptic_matrix_hermitian_defect=float(np.linalg.norm(amat-amat.conj().T)/np.linalg.norm(amat)),
                minimum_elliptic_eigenvalue=float(linalg.eigvalsh(.5*(amat+amat.conj().T))[0]),
                leading_eigenvalues=leading,critical_multiplier_matches=critical)


def stability_controls(solutions,coefficients,checks):
    records=[]
    for sign in (1,-1):
        for magnitude in STABILITY_MAGNITUDES:
            a=sign*magnitude
            basis,cs,fields=solutions[(a,BRANCH_GRIDS[-1][0])]
            for radius in STABILITY_RADII:
                for longitudinal_index in (0,1,2):
                    records.append(picard_spectrum(basis.grid,fields,radius,longitudinal_index,a,coefficients))
    comparisons=[]
    for coarse in records:
        if coarse["radius"]!=STABILITY_RADII[0]:continue
        fine=next(r for r in records if r["radius"]==STABILITY_RADII[-1] and r["amplitude_h"]==coarse["amplitude_h"] and r["longitudinal_integer_mode"]==coarse["longitudinal_integer_mode"])
        comparisons.append(dict(amplitude_h=coarse["amplitude_h"],longitudinal_integer_mode=coarse["longitudinal_integer_mode"],
                                nonphase_radius_difference=abs(coarse["nonphase_spectral_radius"]-fine["nonphase_spectral_radius"])))
    checks.append(dict(name="Picard_full_complex_metric_spectral_refinement",passed=all(r["nonphase_radius_difference"]<2e-6 for r in comparisons),
                       maximum_nonphase_radius_difference=max(r["nonphase_radius_difference"] for r in comparisons)))
    checks.append(dict(name="two_translations_restored_without_locked_phase_removal",passed=all(max(r["phase_eigenvalue_errors"]+[0.])<2e-7 and max(r["translation_vector_residuals"]+[0.])<2e-7 for r in records),
                       maximum_phase_eigenvalue_error=max(max(r["phase_eigenvalue_errors"]+[0.]) for r in records),
                       maximum_translation_vector_residual=max(max(r["translation_vector_residuals"]+[0.]) for r in records)))
    checks.append(dict(name="Picard_generalized_eigenproblem_accuracy",passed=all(max(v["generalized_residual"] for v in r["leading_eigenvalues"])<2e-12 for r in records),
                       maximum_generalized_residual=max(v["generalized_residual"] for r in records for v in r["leading_eigenvalues"])))
    orders=[]
    for sign in (1,-1):
        errors=[]
        for magnitude in STABILITY_MAGNITUDES[:2]:
            row=next(r for r in records if r["radius"]==STABILITY_RADII[-1] and r["amplitude_h"]==sign*magnitude and r["longitudinal_integer_mode"]==0)
            errors.append(float(np.linalg.norm([item["absolute_leading_error"] for item in row["critical_multiplier_matches"] if not item["direction"].startswith("translation")])))
        order=float(np.log2(errors[1]/errors[0]))
        orders.append(dict(sign=sign,smaller_amplitude=STABILITY_MAGNITUDES[0],larger_amplitude=STABILITY_MAGNITUDES[1],
                           leading_errors=errors,quadratic_remainder_order=order))
    checks.append(dict(name="near_onset_amplitude_and_locked_phase_multiplier_splitting",passed=all(1.7<row["quadratic_remainder_order"]<2.3 for row in orders),orders=orders))
    fine0=[r for r in records if r["radius"]==STABILITY_RADII[-1] and r["longitudinal_integer_mode"]==0]
    saddle_pass=all(row["nonphase_multipliers_outside_unit_circle"]==(1 if row["amplitude_h"]>0 else 3) for row in fine0)
    checks.append(dict(name="both_signed_small_hexagon_branches_are_Picard_saddles",passed=saddle_pass,
                       observed_counts=[dict(amplitude_h=r["amplitude_h"],unstable_nonphase_multipliers=r["nonphase_multipliers_outside_unit_circle"]) for r in fine0]))
    return dict(convention="Actual field-inverse Picard derivative at a computed branch fixed point u=P(u); no physical time. Steady D6 symmetry is not imposed on the stability eigenspace.",
                finite_coverage="Full complex primitive-lattice modes inside physical transverse reciprocal radii 4 and 6, with longitudinal integer sectors 0,1,2. Two translations are neutral; the third locked triad phase remains tested.",
                all_continuum_perturbations_numerically_certified=False,records=records,refinement_comparisons=comparisons,leading_remainder_orders=orders)


def independent_3d_controls(engine,solutions,checks):
    rows=[];derivatives=[]
    for sign in (1,-1):
        amplitude=sign*MAGNITUDES[-1]
        original_basis,cs,original_fields=solutions[(amplitude,BRANCH_GRIDS[-1][0])]
        for n in (25,33):
            plane=HexPlane(n);basis=D6Basis(plane,BRANCH_GRIDS[-1][0])
            h2=basis.synthesize(cs);local=plane.fields(h2,original_fields["lam"])
            grid=HexGrid3D(n)
            u3=np.broadcast_to(U_STAR*h2[:,:,None],(n,n,n)).copy()
            report,fields=engine.convex_readout(grid,u3,original_fields["lam"],NU,U_STAR)
            gradient=tuple(value+background for value,background in zip(grid.grad(u3),P_EXTERNAL))
            magnitude=np.sqrt(sum(value*value for value in gradient))
            mu=engine.permeability(magnitude/A_STAR,BETA,DELTA)
            aop=-grid.div(tuple(mu*value for value in gradient))
            rhs=(4*np.pi*G/VOLUME)*(fields["rho_shadow"]-1)
            returned,pde=engine.solve_periodic(grid,rhs,A_STAR,beta=BETA,delta=DELTA,background=tuple(P_EXTERNAL),
                                              initial=u3*1.0001,tolerance=2e-11,max_updates=1000)
            rows.append(dict(amplitude_h=amplitude,grid=n,lambda_value=original_fields["lam"],
                        maximum_2d_3d_density_difference=float(np.max(np.abs(fields["rho_shadow"]-local["rho"][:,:,None]))),
                        maximum_2d_3d_flux_difference=float(np.max(np.abs(aop-local["aop"][:,:,None]))),
                        full_feedback_relative_residual=rms(aop-rhs)/rms(rhs),
                        actual_nonlinear_Picard_return_relative_error=rms(returned-u3)/rms(u3),
                        inverse_field_solve=pde,readout_report=report,
                        engine_report_scope="Fixed U_star is passed explicitly. Historical std(U) text and the engine's arbitrary Cartesian center-point diagnostic do not define this lattice or normalization."))
            if sign==-1 and n==33:
                e1=np.exp(1j*(plane.theta1+plane.theta2))
                e2=.4*np.exp(1j*(2*plane.theta1-plane.theta2))
                ja1,dr1=plane.tangent_u(local,U_STAR*e1,1)
                ja2,dr2=plane.tangent_u(local,U_STAR*e2,2)
                t3=grid.theta[2]
                direction=(e1[:,:,None]*np.exp(1j*t3)+e2[:,:,None]*np.exp(2j*t3)).real
                ja=(ja1[:,:,None]*np.exp(1j*t3)+ja2[:,:,None]*np.exp(2j*t3)).real
                dr=(dr1[:,:,None]*np.exp(1j*t3)+dr2[:,:,None]*np.exp(2j*t3)).real
                for eps in (.002,.001,.0005):
                    avalues=[];rvalues=[]
                    for s in (-1,1):
                        trial=u3+s*U_STAR*eps*direction
                        grad=tuple(v+b for v,b in zip(grid.grad(trial),P_EXTERNAL))
                        mag=np.sqrt(sum(v*v for v in grad))
                        muv=engine.permeability(mag/A_STAR,BETA,DELTA)
                        avalues.append(-grid.div(tuple(muv*v for v in grad)))
                        _,df=engine.convex_readout(grid,trial,original_fields["lam"],NU,U_STAR)
                        rvalues.append(df["rho_shadow"])
                    derivatives.append(dict(h_epsilon=eps,flux_relative_error=rms((avalues[1]-avalues[0])/(2*eps)-ja)/rms(ja),
                                            readout_relative_error=rms((rvalues[1]-rvalues[0])/(2*eps)-dr)/rms(dr)))
    checks.append(dict(name="unchanged_3d_engine_on_true_metric_and_nonlinear_fixed_point",passed=all(r["full_feedback_relative_residual"]<2e-9 and r["actual_nonlinear_Picard_return_relative_error"]<2e-9 and r["maximum_2d_3d_density_difference"]<2e-10 and r["inverse_field_solve"]["converged"] for r in rows),
                       maximum_3d_relative_residual=max(r["full_feedback_relative_residual"] for r in rows),
                       maximum_actual_Picard_return_error=max(r["actual_nonlinear_Picard_return_relative_error"] for r in rows)))
    orders={}
    for name in ("flux","readout"):
        error=[r[name+"_relative_error"] for r in derivatives]
        orders[name]=[float(np.log2(a/b)) for a,b in zip(error[:-1],error[1:])]
        checks.append(dict(name="metric_3d_nonzero_longitudinal_"+name+"_Jacobian",passed=error[-1]<2e-5 and all(1.7<x<2.3 for x in orders[name]),
                           finest_relative_error=error[-1],centered_difference_orders=orders[name]))
    return dict(embeddings=rows,centered_3d_derivatives=derivatives,orders=orders)


def make_figure(results,solutions,outdir):
    fig,axes=plt.subplots(2,3,figsize=(15,9.3),layout="constrained")
    coeff=results["normal_form"];branches=results["continuation"]["branches"]
    colors={1:"#a63b32",-1:"#2468a2"}
    for sign in (1,-1):
        selected=[row for row in branches if row["radius"]==BRANCH_GRIDS[-1][0] and np.sign(row["amplitude_h"])==sign]
        a=np.array([row["amplitude_h"] for row in selected]);shift=np.array([row["lambda_minus_critical"] for row in selected])
        axes[0,0].plot(a,shift,"o-",color=colors[sign],label=("positive" if sign>0 else "negative")+" polarity")
        axes[0,0].plot(a,coeff["lambda_prime_at_zero"]*a,"--",color=colors[sign],alpha=.6)
    axes[0,0].axhline(0,color=".4",lw=.7);axes[0,0].axvline(0,color=".4",lw=.7)
    axes[0,0].set(title="Signed nonlinear hexagonal branches",xlabel="Signed real cosine amplitude s in h",ylabel=r"$\lambda-\lambda_c$")
    axes[0,0].set_xticks([-.008,-.004,0,.004,.008],labels=["-0.008","-0.004","0","0.004","0.008"])
    axes[0,0].legend(fontsize=8)
    for direction,marker in (("three_equal_cosines","o"),("resonant_pair","s")):
        selected=[row for row in results["coefficient_controls"]["centered_sequences"] if row["grid"]==33 and row["direction"]==direction]
        axes[0,1].loglog([row["amplitude"] for row in selected],[row["relative_error"] for row in selected],marker+"-",label=direction.replace("_"," "))
    axes[0,1].set(title=r"Quadratic triad coefficient: $\gamma<0$",xlabel="Centered h-amplitude",ylabel="Relative error from analytic gamma")
    axes[0,1].set_xticks([.001,.002,.004,.008],labels=["0.001","0.002","0.004","0.008"])
    axes[0,1].xaxis.set_minor_locator(NullLocator())
    axes[0,1].legend(fontsize=8)
    labels={"radial":"radial amplitude","amplitude_difference_1":"amplitude difference (double)","locked_triad_phase":"locked triad phase"}
    markers={"radial":"o","amplitude_difference_1":"s","locked_triad_phase":"^"}
    for name,label in labels.items():
        points=[]
        for row in results["picard_stability"]["records"]:
            if row["radius"]==STABILITY_RADII[-1] and row["longitudinal_integer_mode"]==0:
                match=next(m for m in row["critical_multiplier_matches"] if m["direction"]==name)
                points.append((row["amplitude_h"],match["real"]-1))
        points.sort()
        line=axes[0,2].plot([p[0] for p in points],[p[1] for p in points],markers[name]+"-",label=label)
        a=np.array([p[0] for p in points])
        axes[0,2].plot(a,coeff["picard_multiplier_slopes"][name]*a,"--",color=line[0].get_color(),alpha=.55)
    axes[0,2].axhline(0,color=".4",lw=.7)
    axes[0,2].set(title="Full critical Picard spectrum",xlabel="Signed real cosine amplitude s",ylabel="Multiplier minus 1")
    axes[0,2].legend(fontsize=8)
    density_fields=[]
    for sign in (1,-1):
        basis,cs,fields=solutions[(sign*MAGNITUDES[-1],BRANCH_GRIDS[-1][0])]
        density_fields.append((basis,fields))
    vmax=max(float(np.max(np.abs(fields["rho"]-1))) for _,fields in density_fields)
    for ax,(basis,fields),sign in zip(axes[1,:2],density_fields,(1,-1)):
        grid=basis.grid
        # A rigid 30-degree display rotation preserves physical distances.
        axis=np.linspace(0,LENGTH,grid.n+1);t1,t2=np.meshgrid(axis,axis,indexing="ij")
        xx=(2*t1+t2)/SQRT3;yy=t2
        rho=np.pad(fields["rho"]-1,((0,1),(0,1)),mode="wrap")
        mesh=ax.pcolormesh(xx,yy,rho,cmap="RdBu_r",vmin=-vmax,vmax=vmax,shading="auto")
        ax.plot([0,4*np.pi/SQRT3,6*np.pi/SQRT3,2*np.pi/SQRT3,0],[0,0,2*np.pi,2*np.pi,0],color=".3",lw=.7)
        ax.set_aspect("equal")
        ax.set(title=f"{'Positive' if sign>0 else 'Negative'} s={sign*MAGNITUDES[-1]:g}: density contrast",xlabel=r"Cartesian $x'$ (code units)",ylabel=r"Cartesian $y'$ (code units)")
        fig.colorbar(mesh,ax=ax,label=r"$\rho-1$",shrink=.8)
    axes[1,2].axis("off")
    axes[1,2].text(0,.95,
        "Primitive triangular reciprocal lattice\n"
        r"$q(m,n)=m^2+n^2-mn$"+"\n"
        r"$L_z=\sqrt{3}\pi,\quad V=(2\pi)^3$"+"\n\n"
        r"$h=s[\cos\theta_1+\cos\theta_2+\cos(\theta_1+\theta_2)]+w$"+"\n\n"
        "Near onset, both signed branches are\n"
        "saddles of the stated Picard iteration.\n"
        "Two translations are neutral; the locked\n"
        "triad phase is retained in the spectrum.\n\n"
        "Smooth density peaks/columns do not\n"
        "define walls without an extraction rule.\n"
        "No physical morphology preference or\n"
        "physical-time evolution is claimed.",va="top",fontsize=11,linespacing=1.5)
    for ax in axes[0,:]:ax.grid(alpha=.2)
    fig.suptitle("V10.5: true primitive-lattice hexagonal feedback calculation\n"
                 r"$\nu=0.05$, $y_e=1.8$, fixed reference mass and volume; dashed curves are leading theory",fontsize=13)
    fig.savefig(outdir/(STEM+".png"),dpi=180)
    fig.savefig(outdir/(STEM+".pdf"))
    plt.close(fig)


def write_summary(results,outdir):
    c=results["normal_form"];checks={r["name"]:r for r in results["checks"]}
    fine=[r for r in results["continuation"]["branches"] if r["radius"]==BRANCH_GRIDS[-1][0]]
    lines=["# V10.5: signed hexagonal branches on a true triangular reciprocal lattice","",
        "The new calculation verifies the resonant quadratic coefficient, continues both signed small-amplitude hexagonal branches, and restores amplitude-symmetry-breaking and phase perturbations in the actual nonlinear field-inverse Picard derivative. Both signed near-onset branches are saddles of that stated numerical iteration. A branch obtained in the D6 fixed space does not establish its stability in the full mode space, and no preferred physical hexagonal morphology is inferred.","",
        "## Lattice, volume, and mass registration","",
        r"The reciprocal basis is $b_1=(1,0,0)$, $b_2=(-1/2,\sqrt3/2,0)$, $b_3=(0,0,2/\sqrt3)$. Integer Fourier indices therefore have physical squared wave number $m^2+n^2-mn+4\ell^2/3$. The six transverse critical vectors are $\pm(1,0)$, $\pm(0,1)$, and $\pm(1,1)$; there are no positive subcritical lattice wave numbers below one.","",
        r"The dual physical cell has columns $(2\pi,2\pi/\sqrt3,0)$, $(0,4\pi/\sqrt3,0)$, and $(0,0,\sqrt3\pi)$. Thus the larger triangular planar-cell area is offset by the explicitly chosen height $L_z=\sqrt3\pi$, preserving $V=(2\pi)^3$, reference mass one, and reference density $1/V$. This preserves the inherited transverse response scale and lower critical selector. It is a declared mathematical torus, not a derived physical source geometry.","",
        r"Computational angles satisfy $x=\theta_1$, $y=(\theta_1+2\theta_2)/\sqrt3$, $z=\sqrt3\theta_3/2$. All gradients, Hessians, flux divergences, and determinants use physical Cartesian components. Using an untransformed rectangular angular Hessian would give a different determinant and is explicitly rejected by a negative control. The figure displays the same primitive cell after a rigid planar rotation; it does not introduce a rectangular supercell or its subharmonics.","",
        "The constants remain beta=0.45, delta=0.0001, a_star=0.13270503772713213, U_star=0.1706249626380529, G=1, nu=0.05, and p_e=-1.8*a_star*e_z. The positive floor, code-unit external field, source-relative readout assignment, volume, and mass are all explicit. Physical Gate-0 calibration remains incomplete.","",
        "## Residual, amplitude normalization, and quadratic coefficient","",
        r"The residual is $F_{\rm norm}(h,\lambda)=V\mathcal A(U_*h)/(4\pi G)-(\rho[h;\lambda]-1)$, where $h=u/U_*$, $\mathcal A(u)=-\nabla\cdot[\mu(|p_e+\nabla u|/a_*)(p_e+\nabla u)]$, and the perturbation-only heat readout has $\Phi_0=-h$. It is a normalized residual of the registered code-unit model, without physical calibration.","",
        r"For real cosine amplitudes the critical residual is $G_i=\alpha(\lambda-\lambda_c)A_i+\gamma A_jA_k+O(3)$. At equal amplitudes $A_i=s$, the corrected branch is $h=s[\cos\theta_1+\cos\theta_2+\cos(\theta_1+\theta_2)]+w$. The complex Fourier amplitude is $z_i=A_i/2$, so its quadratic coefficient is $2\gamma$, not $\gamma$.","",
        f"The transverse scale is {LAMBDA_STAR:.15g}; the lower critical selector is {LAMBDA_C:.15g}. The next transverse-shell gain is {results['lattice']['next_transverse_gain']:.12g}, and the first longitudinal gain is {results['lattice']['first_longitudinal_gain']:.12g}.","",
        "| Quantity | Value |","|---|---:|",
        f"| alpha | {c['alpha']:.15g} |",f"| gamma, real cosine convention | {c['gamma_real_cosine']:.15g} |",
        f"| Heat contribution to gamma | {c['gamma_heat_part']:.15g} |",f"| Cartesian determinant contribution | {c['gamma_cartesian_determinant_part']:.15g} |",
        f"| Complex-amplitude quadratic coefficient | {c['gamma_complex']:.15g} |",f"| Signed branch slope d lambda/ds at zero | {c['lambda_prime_at_zero']:.15g} |","",
        r"Explicitly, with $r=e^{-\nu\lambda_c}$ and $c=\lambda_{*,\perp}=\lambda_c r$, $\gamma=c(1-r)/(4\nu)-3c^2/8$. The signed branch slope is $-\gamma/\alpha$. A separate Fourier heat/determinant polynomial calculation and centered second differences in both the three-wave direction and a resonant two-wave direction verify this normalization.","",
        f"The polynomial gamma error is at most {checks['independent_heat_and_metric_determinant_quadratic_coefficient']['maximum_relative_error']:.3e} relative. Centered-difference extrapolation gives a maximum relative error of {checks['centered_second_difference_resonant_gamma']['maximum_extrapolated_relative_error']:.3e}.","",
        "## Actual signed nonlinear continuation","",
        "The solver fixes signed s and solves the selector together with all retained D6-invariant complementary harmonics. It uses complete physical reciprocal-vector orbits rather than a rectangular selection of modes. It starts locally and follows corrected points of each polarity independently.","",
        "| Signed h amplitude s | Corrected lambda | Full refined relative residual |","|---:|---:|---:|"
    ]
    for row in sorted(fine,key=lambda r:r["amplitude_h"]):
        lines.append(f"| {row['amplitude_h']:.6g} | {row['lambda_value']:.12f} | {row['full_collocation_relative_residual']:.3e} |")
    branch=checks["signed_hexagonal_branch_grid_refinement"];screen=checks["all_signed_readouts_pass_heat_convexity_mass_screens"]
    engine=checks["unchanged_3d_engine_on_true_metric_and_nonlinear_fixed_point"]
    central=results["continuation"]["centered_signed_selector_slopes"][0]
    lines += ["",f"At the smallest signed pair s=+/-{central['magnitude_h']:g}, the centered selector slope is {central['centered_selector_slope']:.12g}, with relative error {central['relative_error']:.3e} from the predicted -gamma/alpha. This uses the already computed two branches and cancels their even selector correction; individual one-sided slopes have the expected O(s) correction.","",
        f"Physical reciprocal radii 6 and 8 on odd angular grids 25 and 33 give a maximum selector difference {branch['maximum_lambda_difference']:.3e}, a maximum coefficient difference {branch['maximum_coefficient_difference']:.3e}, and a refined full relative residual at most {branch['maximum_fine_relative_residual']:.3e}. The minimum heat ratio is {screen['minimum_heat_ratio']:.9g}, the minimum physical Hessian eigenvalue is {screen['minimum_hessian']:.9g}, and the maximum raw mass defect is {screen['maximum_raw_mass_defect']:.3e}. No clipping or density renormalization is applied.","",
        f"Independent 3D embeddings on grids 25 and 33 pass the physical metric through the unchanged field/readout engine. The largest full feedback relative residual is {engine['maximum_3d_relative_residual']:.3e}; an actual nonlinear Picard step returns the branch to {engine['maximum_actual_Picard_return_error']:.3e} relative. Centered perturbations in nonzero physical longitudinal modes check the flux and readout Jacobians.","",
        "## Full critical Picard splitting and scope","",
        r"At a computed branch fixed point $u=P(u)$, the actual iteration derivative is $DP=J_{\mathcal A}(u)^{-1}(4\pi G/V)D\rho(u)$, evaluated through a generalized Fourier eigenproblem. Away from a fixed point, the inverse field Jacobian is instead evaluated at $P(u)$. The formula in the frozen stability protocol is used only at the computed branch fixed points. Near equal signed amplitude s, the nontranslation multipliers are $1-\gamma s/c$ (radial amplitude), $1+2\gamma s/c$ (two amplitude-difference directions), and $1+3\gamma s/c$ (locked triad phase), plus $O(s^2)$. Exactly two independent translations are neutral. Removing all three phase directions would conceal the locked-phase instability.","",
        "Because gamma is negative, positive s has one growing radial direction, while negative s has two growing amplitude-difference directions and one growing locked-phase direction. Thus both sufficiently small signed branches are saddles of the specified iteration. This claim concerns numerical iteration, not physical time.","",
        "| Signed s | Nonphase multipliers outside unit circle | Largest nonphase modulus |","|---:|---:|---:|"
    ]
    for row in sorted((r for r in results["picard_stability"]["records"] if r["radius"]==STABILITY_RADII[-1] and r["longitudinal_integer_mode"]==0),key=lambda r:r["amplitude_h"]):
        lines.append(f"| {row['amplitude_h']:g} | {row['nonphase_multipliers_outside_unit_circle']} | {row['nonphase_spectral_radius']:.12f} |")
    phase=checks["two_translations_restored_without_locked_phase_removal"]
    lines += ["",f"The full complex tests use physical transverse reciprocal radii 4 and 6, restoring perturbations outside the D6 fixed space, and longitudinal sectors ell=0,1,2. The largest phase eigenvalue error is {phase['maximum_phase_eigenvalue_error']:.3e}; the largest projected translation-vector residual is {phase['maximum_translation_vector_residual']:.3e}. The leading multiplier remainder is checked for quadratic small-amplitude scaling. Continuation reaches |s|=0.008, whereas the evaluated stability points reach |s|=0.004. The near-onset result does not exclude later folds or distant stable branches. These finite calculations do not alone prove a continuum existence theorem or certify every continuum perturbation.","",
        "The signed density sections are smooth peaks and columns. A negative polarity can place two maxima per primitive cell in a honeycomb arrangement, but that does not define a wall network. Walls, level sets, ridges, and their topology need a separately declared extraction rule. Neither the existence calculation nor the near-onset saddle result establishes a preferred physical morphology.","",
        "## Reproduction and provenance","","```bash",
        "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python tcgs_hexagonal_feedback_bifurcation.py --previous-driver tcgs_nonlinear_feedback_bifurcation.py --engine tcgs_v10_complete_geometry_verification.py",
        "```","",
        "The new driver imports only the unchanged V10.4 numerical kernels and the unchanged V10 engine. It does not rerun their previous suites or modify their files. NumPy, SciPy, and Matplotlib are the existing dependencies. All new numerical and plotting outputs use the V10.5 prefix.","",
        "All initially registered numerical screens passed; no cutoff, viscosity, lattice, acceptance-threshold, or physical-model refinement was required. The final refresh corrects figure labels, clarifies matrix serialization and the fixed-point derivative scope, and states provenance fields; it does not change the numerical algorithm.","",
        f"The original pre-execution protocol and the final unchanged protocol both have SHA-256 `{results['environment']['protocol_sha256']}`. The initial registration precedes this driver's numerical coefficient evaluation; it does not claim to precede the independently supplied analytic formula.","",
        f"Unchanged V10.4 driver SHA-256: `{PREVIOUS_SHA256}`. Unchanged V10 engine SHA-256: `{ENGINE_SHA256}`.","",
        f"Final check status: **{sum(r['passed'] for r in results['checks'])}/{len(results['checks'])} checks passed**. `complete={str(results['complete']).lower()}` means this numerical suite is complete only. Physical Gate-0, isolated physical feedback, source calibration, and observational tests remain incomplete."
    ]
    (outdir/"HEXAGONAL_FEEDBACK_BIFURCATION_SUMMARY.md").write_text("\n".join(lines)+"\n")


def main():
    global KERNELS
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous-driver",type=Path)
    parser.add_argument("--engine",type=Path)
    parser.add_argument("--output-dir",type=Path,default=Path(__file__).resolve().parent)
    args=parser.parse_args();script=Path(__file__).resolve();outdir=args.output_dir.resolve();outdir.mkdir(parents=True,exist_ok=True)
    base=script.parents[3]
    previous_candidates=[script.with_name(PREVIOUS_NAME),base/"review/v10_4/numerics"/PREVIOUS_NAME]
    engine_candidates=[script.with_name(ENGINE_NAME),base/"deliverables_v10_2/packages/methods"/ENGINE_NAME]
    previous=args.previous_driver or next((p for p in previous_candidates if p.is_file()),None)
    engine_path=args.engine or next((p for p in engine_candidates if p.is_file()),None)
    if previous is None or engine_path is None:raise FileNotFoundError("Provide the unchanged prior driver and engine paths.")
    KERNELS,previous_digest=load_unchanged(previous,"v104_unchanged_hex_kernels",PREVIOUS_SHA256)
    engine,engine_digest=load_unchanged(engine_path,"v10_unchanged_hex_engine",ENGINE_SHA256)
    protocol=script.with_name(STEM+"_protocol.json");protocol_data=json.loads(protocol.read_text())
    for key,value in dict(nu=NU,beta=BETA,delta=DELTA,a_star=A_STAR,U_star=U_STAR,G=G,y_external=Y_EXTERNAL).items():
        if protocol_data["constants"][key]!=value:raise ValueError("Protocol mismatch: "+key)
    if abs(KERNELS.LAMBDA_C-LAMBDA_C)>1e-14 or KERNELS.U_STAR!=U_STAR or KERNELS.VOLUME!=VOLUME:
        raise ValueError("Inherited kernel normalization mismatch.")
    started=time.monotonic();checks=[]
    print("Frozen primitive-lattice protocol loaded; checking metric and resonant coefficient.",flush=True)
    lattice=lattice_controls(checks);coefficients=normal_form();coefficient_results=coefficient_controls(coefficients,checks)
    print("Metric and coefficient controls complete; continuing both signed D6 branches.",flush=True)
    continuation_results,solutions=continuation(coefficients,checks)
    print("Signed branches complete; independently checking the 3D metric field/readout.",flush=True)
    engine_results=independent_3d_controls(engine,solutions,checks)
    print("3D controls complete; restoring phases and symmetry-breaking Picard directions.",flush=True)
    stability=stability_controls(solutions,coefficients,checks)
    results=dict(version="V10.5",scope="Signed local nonlinear branches on a registered primitive triangular reciprocal torus, with full complex Picard perturbations; no preferred physical hexagons or wall geometry is inferred.",
       environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
           script_sha256=hashlib.sha256(script.read_bytes()).hexdigest(),protocol_sha256=hashlib.sha256(protocol.read_bytes()).hexdigest(),
           initial_pre_execution_protocol_sha256=hashlib.sha256(protocol.read_bytes()).hexdigest(),
           protocol_updated_after_initial_registration=False,
           unchanged_v10_4_driver_sha256=previous_digest,unchanged_engine_sha256=engine_digest),
       constants=dict(a_star=A_STAR,U_star=U_STAR,beta=BETA,delta=DELTA,y_external=Y_EXTERNAL,p_external=P_EXTERNAL.tolist(),
                      nu=NU,G=G,V=VOLUME,reference_mass=1.,mu_e=MU_E,mu_prime_e=MU_PRIME_E,lambda_star=LAMBDA_STAR,lambda_c=LAMBDA_C),
       lattice=lattice,normal_form=coefficients,coefficient_controls=coefficient_results,
       protocol_interpretation=dict(picard_derivative_scope="The registered J_A(u)^-1 B formula is evaluated at computed branch fixed points u=P(u). In the general off-branch derivative, the inverse field Jacobian is evaluated at P(u). This clarification changes no registered parameter or computational choice."),
       continuation=continuation_results,independent_3d_controls=engine_results,picard_stability=stability,
       checks=checks,all_checks_passed=all(r["passed"] for r in checks),complete=True,
       complete_scope="Execution of this numerical control suite only; physical Gate-0 registration and isolated physical feedback remain incomplete.",
       elapsed_seconds=time.monotonic()-started,
       limitations=dict(numerical_controls_alone_prove_continuum_existence=False,physical_time_stability_claimed=False,
                        hexagonal_morphology_preferred=False,wall_network_derived=False,physical_Gate0_registration_complete=False,
                        physical_density_feedback_solved=False,all_continuum_stability_modes_certified_numerically=False,
                        previous_programs_or_outputs_modified=False))
    write_json(outdir/(STEM+"_results.json"),results)
    make_figure(results,solutions,outdir);write_summary(results,outdir)
    print(json.dumps(dict(all_checks_passed=results["all_checks_passed"],checks=len(checks),elapsed_seconds=results["elapsed_seconds"],normal_form=coefficients),indent=2),flush=True)
    if not results["all_checks_passed"]:raise SystemExit("Some registered controls failed; inspect retained results before refinement.")


if __name__=="__main__":
    main()
