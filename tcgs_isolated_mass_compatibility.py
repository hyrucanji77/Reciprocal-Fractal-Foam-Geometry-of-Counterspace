#!/usr/bin/env python3
"""Angular-flux and absolute-tail controls for a prescribed anisotropic monopole.

This does not solve the coupled isolated problem or rerun periodic controls.
The exact potential is u(x)=GM/[sqrt(det A)*sqrt(x.T A^-1 x)].
The script compares two angular flux formulas, the axial closed form, and
the coefficient of logarithmically divergent absolute Laplacian mass.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import math

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad


def sphere_integrals(A: np.ndarray, n: int) -> dict:
    """Gauss-Legendre in cos(theta), periodic trapezoidal rule in phi."""
    t, wt = leggauss(n)
    phi = 2*np.pi*np.arange(2*n)/(2*n)
    st = np.sqrt(1-t*t)
    x = np.stack(np.broadcast_arrays(st[:,None]*np.cos(phi),
                                    st[:,None]*np.sin(phi), t[:,None]), axis=-1)
    w = wt[:,None]*2*np.pi/(2*n)
    B = np.linalg.inv(A)
    q = np.einsum('...i,ij,...j->...', x,B,x)
    q2 = np.einsum('...i,ij,...j->...', x,B@B,x)
    qa = np.einsum('...i,ij,...j->...', x,A,x)
    sd = math.sqrt(np.linalg.det(A))
    flux = -float(np.sum(w/(sd*np.sqrt(q))))
    inverse_form_flux = -float(np.sum(w/qa))
    weighted_flux = -float(np.sum(w/(sd*q**1.5)))
    ellipsoid_flux = -float(np.sum(w*q))
    lap = (3*q2/q**2.5-np.trace(B)/q**1.5)/sd
    return {
        'polar_order':n,'azimuthal_nodes':2*n,
        'ordinary_gradient_flux_per_GM':flux,
        'minus_integral_inverse_A_form':inverse_form_flux,
        'identity_absolute_error':abs(flux-inverse_form_flux),
        'A_weighted_spherical_flux_per_GM':weighted_flux,
        'Gauss_weighted_flux_error':abs(weighted_flux+4*np.pi),
        'ordinary_gradient_flux_A_metric_ellipsoid_per_GM':ellipsoid_flux,
        'laplacian_signed_angular_integral_per_GM':float(np.sum(w*lap)),
        'laplacian_absolute_angular_integral_grid_per_absGM':float(np.sum(w*np.abs(lap))),
        'trace_inverse_mean_ellipsoid_flux_closed':-4*np.pi*np.trace(B)/3,
    }


def axial(mu: float, L: float) -> dict:
    if not (mu>0 and L>-1):
        raise ValueError('SPD axial tensor requires mu>0 and L>-1.')
    if L>0:
        kappa=math.atan(math.sqrt(L))/(mu*math.sqrt(L))
    elif L<0:
        kappa=math.atanh(math.sqrt(-L))/(mu*math.sqrt(-L))
    else:
        kappa=1/mu
    a=L/(1+L)
    pref=a/(mu*math.sqrt(1+L))
    def F(t):
        return pref*(1-(3-2*a)*t*t)/(1-a*t*t)**2.5
    t0=math.sqrt((1+L)/(3+L))
    signed=4*np.pi*quad(F,0,1,epsabs=2e-13,epsrel=2e-13)[0]
    absolute=4*np.pi*(quad(lambda t:abs(F(t)),0,t0,epsabs=2e-13,epsrel=2e-13)[0]
                     +quad(lambda t:abs(F(t)),t0,1,epsabs=2e-13,epsrel=2e-13)[0])
    closed=16*np.pi*abs(L)/(3*math.sqrt(3)*mu*(1+L))
    coefficient=closed/(4*np.pi*kappa)
    return {
        'mu':mu,'L':L,'kappa':kappa,
        'anisotropy_selector_factor':1/(mu*kappa),
        'ordinary_gradient_flux_per_GM_closed':-4*np.pi*kappa,
        'laplacian_signed_angular_integral_quadrature_per_GM':signed,
        'laplacian_absolute_angular_integral_quadrature_per_absGM':absolute,
        'laplacian_absolute_angular_integral_closed_per_absGM':closed,
        'absolute_tail_coefficient_error':abs(absolute-closed),
        'absolute_density_tail_per_absM_per_logR_at_formal_selector':coefficient,
        'absolute_laplacian_shell_integral_per_absGM':[
            {'outer_inner_radius_ratio':r,'value':closed*math.log(r)}
            for r in [10,100,1000,10000]
        ],
    }


def main():
    here=Path(__file__).resolve().parent
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture',type=Path,default=here/'tcgs_hexagonal_feedback_bifurcation_results.json')
    parser.add_argument('--output-dir',type=Path,default=here)
    args=parser.parse_args()
    fixture_path=args.fixture.resolve()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    fixture=json.loads(fixture_path.read_text())['constants']
    L=fixture['y_external']*fixture['mu_prime_e']/fixture['mu_e']
    fixture_axial=axial(fixture['mu_e'],L)
    fixture_axial['conditional_reference_density_1_over_V']=1/fixture['V']
    fixture_axial['formal_selector_if_bar_rho_equals_1_over_V']=fixture['lambda_star']*fixture_axial['anisotropy_selector_factor']
    fixture_axial['physical_background_selected']=False
    fixture_axial['formal_selector_assumes_background_density_one_over_V']=True
    fixture_axial['formal_selector_is_an_admissible_nonzero_L1_self_source_selector']=False
    fixture_axial['physical_calibration_supplied']=False
    fixture_axial['zero_external_field_floor_selector_if_bar_rho_equals_1_over_V']=fixture['delta']*fixture['U_star']*fixture['V']/(4*np.pi*fixture['G'])
    fixture_axial['mu_floor_zero_comparison']=axial(
        1-math.exp(-fixture['y_external']-fixture['beta']*fixture['y_external']**3),
        fixture['y_external']*(1+3*fixture['beta']*fixture['y_external']**2)
        *math.exp(-fixture['y_external']-fixture['beta']*fixture['y_external']**3)
        /(1-math.exp(-fixture['y_external']-fixture['beta']*fixture['y_external']**3)))
    fixture_axial['formal_external_selector_floor_zero_if_bar_rho_equals_1_over_V']=fixture['U_star']*fixture['V']/(4*np.pi*fixture['G']*fixture_axial['mu_floor_zero_comparison']['kappa'])
    theta=.43
    Q=np.array([[math.cos(theta),0,math.sin(theta)],[0,1,0],[-math.sin(theta),0,math.cos(theta)]])
    tensors={
        'diag_1_1_2':np.diag([1.,1.,2.]),
        'diag_0p3_1p2_4':np.diag([.3,1.2,4.]),
        'rotated_diag_0p3_1p2_4':Q@np.diag([.3,1.2,4.])@Q.T,
        'fixture':fixture['mu_e']*np.diag([1.,1.,1+L]),
        'isotropic_2I':2*np.eye(3),
    }
    results={
        'revision':'V10.7',
        'scope':'Prescribed anisotropic-monopole angular-flux and absolute-tail controls; no coupled isolated solve and no periodic continuation.',
        'script_file':Path(__file__).name,
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'new_periodic_computation':False,
        'physical_calibration_supplied':False,
        'normalization':'G*M=1 for signed flux and Laplacian; absolute coefficients are per G*abs(M).',
        'fixture_file':fixture_path.name,
        'fixture_sha256':hashlib.sha256(fixture_path.read_bytes()).hexdigest(),
        'tensor_controls':{name:{'A':A.tolist(),'orders':[sphere_integrals(A,n) for n in (48,96,192)]}
                           for name,A in tensors.items()},
        'diag_1_1_2_exact':axial(1.,1.),
        'fixture_axial':fixture_axial,
        'interpretation':{
            'ordinary_flux_identity_verified':True,
            'trace_inverse_mean_formula_is_spherical_flux_in_general':False,
            'trace_inverse_mean_formula_is_A_metric_ellipsoid_flux':True,
            'signed_ordinary_flux_exhaustion_shape_independent':False,
            'finite_signed_spherical_flux_implies_L1_excess':False,
            'nonzero_axial_anisotropy_produces_logarithmic_absolute_tail':True,
            'formal_selector_proves_existence':False,
            'physical_gate0_completed':False,
        },
    }
    errors=[v['orders'][-1]['identity_absolute_error'] for v in results['tensor_controls'].values()]
    assert max(errors)<1e-10
    gauss_errors=[v['orders'][-1]['Gauss_weighted_flux_error'] for v in results['tensor_controls'].values()]
    ellipsoid_errors=[abs(v['orders'][-1]['ordinary_gradient_flux_A_metric_ellipsoid_per_GM']-v['orders'][-1]['trace_inverse_mean_ellipsoid_flux_closed']) for v in results['tensor_controls'].values()]
    assert max(gauss_errors)<1e-10
    assert max(ellipsoid_errors)<1e-10
    assert results['diag_1_1_2_exact']['absolute_tail_coefficient_error']<1e-11
    assert fixture_axial['absolute_tail_coefficient_error']<1e-11
    results['verification']={'angular_identity_max_absolute_error':max(errors),
                            'weighted_Gauss_flux_max_absolute_error':max(gauss_errors),
                            'ellipsoid_trace_flux_max_absolute_error':max(ellipsoid_errors),
                            'laplacian_absolute_tail_closed_form_verified':True,
                            'all_controls_passed':True}
    destination=args.output_dir/'tcgs_isolated_mass_compatibility_results.json'
    destination.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'output':str(destination),
                     'diag112_flux':results['diag_1_1_2_exact']['ordinary_gradient_flux_per_GM_closed'],
                     'diag112_absolute_tail':results['diag_1_1_2_exact']['laplacian_absolute_angular_integral_closed_per_absGM'],
                     'fixture_L':L,'fixture_factor':fixture_axial['anisotropy_selector_factor'],
                     'fixture_kappa':fixture_axial['kappa'],
                     'fixture_absolute_tail_at_formal_selector':fixture_axial['absolute_density_tail_per_absM_per_logR_at_formal_selector'],
                     'checks':results['verification']},indent=2))


if __name__=='__main__':
    main()
