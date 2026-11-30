"""V10.10 algebra, exact-sector cubical cochains, and prescribed scalar fixtures.

This amended driver retains the submitted N=33 samples and legacy fixture keys.
Those keys are identifiers, not assertions of topology, singularities, a physical
halo, a four-dimensional realization, or electromagnetic coupling. Refinement
uses the same normalized N=33 trigonometric interpolant at every grid: no new
random realization and no per-grid normalization. No density renormalization is
performed. The protocol is written before this amended execution, after the
submitted evidence was inspected; it is not independent preregistration.

Run: python tcgs_v10_10_duality_morphology_and_torus_em.py --output-dir .
Requires: Python 3, NumPy, Matplotlib. The published defaults are N=33,65,97.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


STEM = 'tcgs_v10_10_duality_morphology'
DRIVER_STEM = STEM + '_and_torus_em'
LABELS = {
    'isolated_bubble_4d_cylinder': 'Localized Gaussian input',
    'toroidal_donut_S1': 'Ring-shaped input',
    'thin_filament_line': 'Transverse Gaussian input (z-invariant)',
    'multiscale_foam_3d': 'Band-limited multiscale input',
    'mixed_singular_domain': 'Mixed prescribed input',
}
SUBMITTED_HASHES = {
    'tcgs_v10_10_duality_morphology_and_torus_em.py': '5ac1ecd95bfe50636e1eb0489c21670676de487ea44b2a430df26482fb775a7e',
    'tcgs_v10_10_duality_morphology_results.json': 'df831e1c4f56043765196936a3fe8f77d07b137f544ad016d88f353f7aa09d69',
    'tcgs_v10_10_duality_morphology_protocol.json': 'b55d4b0b60828c629dec29a58fb03db1eec68ae15a1eee09239453ffeb516255',
}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def array_hash(array):
    return sha256(np.asarray(array, dtype='<f8', order='C').tobytes())


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + '\n')


def frequencies(n, length):
    k = 2 * np.pi * np.fft.fftfreq(n, d=length / n)
    return np.meshgrid(k, k, k, indexing='ij')


def verify_compton_schwarzschild_duality():
    hbar, c, G = 1.054571817e-34, 2.99792458e8, 6.67430e-11
    lp = np.sqrt(hbar * G / c**3)
    ms = np.sqrt(hbar * c / (2 * G))
    rs = np.sqrt(2) * lp
    masses = np.array([9.1093837015e-31, 1.67262192369e-27, ms, 1., 1.98847e30, 1e41])
    schwarzschild = lambda m: 2 * G * m / c**2
    compton = lambda m: hbar / (m * c)
    dual = lambda m: ms**2 / m
    mu = np.log(masses / ms)
    return {
        'm_star_kg': float(ms), 'r_star_m': float(rs), 'l_P_m': float(lp),
        'test_masses_kg': masses.tolist(),
        'constants_as_entered': {'hbar_J_s': hbar, 'c_m_s': c, 'G_m3_kg_s2': G},
        'product_identity_rel_err': float(np.max(abs(schwarzschild(masses) * compton(masses) / (2 * lp**2) - 1))),
        'involution_rel_err': float(np.max(abs(dual(dual(masses)) / masses - 1))),
        'exchange_rS_to_lambdaC_rel_err': float(np.max(abs(schwarzschild(dual(masses)) / compton(masses) - 1))),
        'exchange_lambdaC_to_rS_rel_err': float(np.max(abs(compton(dual(masses)) / schwarzschild(masses) - 1))),
        'fixed_point_rel_err': float(abs(schwarzschild(ms) / rs - 1) + abs(compton(ms) / rs - 1)),
        'log_convex_wedge_err': float(np.max(abs(np.log(schwarzschild(masses) / rs) - mu)) + np.max(abs(np.log(compton(masses) / rs) + mu))),
        'scope': 'Algebra of the stated formulas. The wedge additionally assumes r >= max(r_S, reduced_Compton); no common constitutive origin or action symmetry is inferred.',
        'convex_conjugate': 'The convex indicator of [-1,1] is 0 inside and +infinity outside; proved analytically, not established by sampling.',
    }


def d0(chi):
    return tuple(np.roll(chi, -1, axis=i) - chi for i in range(3))


def d1(a):
    ax, ay, az = a
    return (ax + np.roll(ay, -1, 0) - np.roll(ax, -1, 1) - ay,
            ay + np.roll(az, -1, 1) - np.roll(ay, -1, 2) - az,
            az + np.roll(ax, -1, 2) - np.roll(az, -1, 0) - ax)


def d2(f):
    xy, yz, zx = f
    return np.roll(yz, -1, 0) - yz + np.roll(zx, -1, 1) - zx + np.roll(xy, -1, 2) - xy


def d1_adjoint(f):
    xy, yz, zx = f
    backward = lambda value, axis: np.roll(value, 1, axis) - value
    return (-backward(xy, 1) + backward(zx, 2),
            backward(xy, 0) - backward(yz, 2),
            backward(yz, 1) - backward(zx, 0))


def period_diagnostics(f):
    xy, yz, zx = f
    periods = {'xy': np.sum(xy, axis=(0, 1)), 'yz': np.sum(yz, axis=(1, 2)), 'zx': np.sum(zx, axis=(2, 0))}
    return {name: {'minimum': float(v.min()), 'maximum': float(v.max()), 'max_absolute': float(np.max(abs(v)))} for name, v in periods.items()}


def cochain_control(n=33, length=2*np.pi, radius=1.2):
    h = length / n
    coordinates = np.arange(n) * h
    wrap = lambda d: (d + length/2) % length - length/2

    def vector_potential(x, y, z):
        rx, ry, rz = wrap(x-length/2), wrap(y-length/2), wrap(z-length/2)
        rho = np.sqrt(rx**2 + ry**2) + 1e-12
        env = np.exp(-((rho-radius)**2 + rz**2)/(2*.65**2))
        return -env*ry/rho, env*rx/rho, .75*env

    a = []
    for axis in range(3):
        point = np.meshgrid(*(coordinates + (.5*h if j==axis else 0) for j in range(3)), indexing='ij')
        a.append(vector_potential(*point)[axis]*h)
    f = d1(a)
    rng = np.random.default_rng(20261130)
    gauge = d0(rng.normal(size=(n,n,n)))
    fg = d1(tuple(a[i]+gauge[i] for i in range(3)))
    theta = np.arange(256)*2*np.pi/256
    ax, ay, _ = vector_potential(length/2+radius*np.cos(theta), length/2+radius*np.sin(theta), np.full(256,length/2))
    circulation = float(np.sum((ax*(-radius*np.sin(theta))+ay*radius*np.cos(theta))*2*np.pi/256))
    adj = d1_adjoint(f)
    raw_norm = float(np.sqrt(sum(np.sum(x*x) for x in adj)))
    flux_norm = float(np.sqrt(sum(np.sum(x*x) for x in f)))
    # Face fluxes are converted to face densities, then averaged to cell centers.
    cell_b = tuple((value+np.roll(value,-1,axis))/(2*h*h) for axis,value in enumerate((f[1],f[2],f[0])))
    harmonic = (np.ones((n,n,n))/n**2, np.zeros((n,n,n)), np.zeros((n,n,n)))
    return {
        'd2_F_bianchi_max_err': float(np.max(abs(d2(f)))),
        'gauge_invariance_max_err': float(max(np.max(abs(fg[i]-f[i])) for i in range(3))),
        'toroidal_core_holonomy': circulation,
        'core_circle_line_integral': circulation,
        'expected_2pi_R0': float(2*np.pi*radius),
        'holonomy_rel_err': float(abs(circulation-2*np.pi*radius)/(2*np.pi*radius)),
        'max_B_magnitude': float(np.max(np.sqrt(sum(x*x for x in cell_b)))),
        'B_magnitude_convention': 'Uniform face densities averaged to the same cell centers; differs from the uncollocated submitted diagnostic.',
        'exact_sector_two_torus_periods': period_diagnostics(f),
        'd1_transpose_F_max_abs': float(max(np.max(abs(x)) for x in adj)),
        'd1_transpose_F_relative_l2': raw_norm/flux_norm,
        'uniform_hodge_codifferential_max_abs': float(max(np.max(abs(x)) for x in adj)/(h*h)),
        'codifferential_convention': 'Edge cochain delta F = (star_1)^(-1) d1^T star_2 F = h^(-2) d1^T F for the uniform Euclidean cubical Hodge; no source-free 2-form coclosure solve is performed. This residual is not the codifferential of b=star F or an interface residual. Compatible dual coclosure associated with d2 F=0 is algebraic; no separately registered interface restriction, junction or constitutive field solve is performed.',
        'legacy_holonomy_key_scope': 'Ordinary unquantized A line integral around a contractible circle in unpunctured T^3; not a linked-meridian test and not a nonzero H^2 class.',
        'separate_constant_harmonic_T3_control': {
            'definition': 'F_xy=1/N^2; F_yz=F_zx=0 on the full periodic cubical T^3',
            'd2_max_abs': float(np.max(abs(d2(harmonic)))),
            'd1_transpose_max_abs': float(max(np.max(abs(x)) for x in d1_adjoint(harmonic))),
            'periods': period_diagnostics(harmonic),
            'scope': 'Nonzero coordinate-two-torus period contrasts with the exact sector. This is not a discretization of S^4 minus S^1 and is not coupled to the scalar readout.',
        },
        'weighted_coclosure_or_interface_solved': False,
        'nontrivial_S4_minus_S1_sector_solved': False,
        'scalar_and_cochain_problems_coupled': False,
    }


def registered_inputs(n=33, length=2*np.pi):
    h = length/n
    coordinates = np.arange(n)*h
    x,y,z = np.meshgrid(coordinates,coordinates,coordinates,indexing='ij')
    wrap = lambda d: (d+length/2)%length-length/2
    rx,ry,rz=wrap(x-length/2),wrap(y-length/2),wrap(z-length/2)
    cyl=np.sqrt(rx*rx+ry*ry)
    tor=np.sqrt((cyl-1.2)**2+rz*rz)
    kx,ky,kz=frequencies(n,length)
    kmag=np.sqrt(kx*kx+ky*ky+kz*kz)
    rng=np.random.default_rng(20261130)
    wh=np.fft.fftn(rng.normal(size=(n,n,n)))
    filt=np.where((kmag>=1)&(kmag<=8),(kmag+1e-30)**(-1.2),0.)
    foam=np.fft.ifftn(wh*filt).real
    foam=(foam-np.mean(foam))/(np.std(foam)+1e-30)
    rb=np.sqrt(wrap(x-1.5)**2+wrap(y-1.5)**2+wrap(z-1.5)**2)
    rt=np.sqrt((np.sqrt(wrap(x-4.7)**2+wrap(y-4.7)**2)-.85)**2+wrap(z-4.5)**2)
    rf=np.sqrt(wrap(x-4.7)**2+wrap(y-1.5)**2)
    raw={
        'isolated_bubble_4d_cylinder': np.exp(-.5*(np.sqrt(rx*rx+ry*ry+rz*rz)/.55)**2),
        'toroidal_donut_S1': np.exp(-.5*(tor/.38)**2),
        'thin_filament_line': np.exp(-.5*(cyl/.38)**2),
        'multiscale_foam_3d': foam,
        'mixed_singular_domain': .25*foam+np.exp(-.5*(rb/.48)**2)+np.exp(-.5*(rt/.35)**2)+.8*np.exp(-.5*(rf/.35)**2),
    }
    frozen={}; metadata={}
    for key,value in raw.items():
        mean=float(np.mean(value)); osc=float(np.max(value)-np.min(value))+1e-30
        normalized=2*(value-mean)/osc
        frozen[key]=normalized
        metadata[key]={'label':LABELS[key], 'raw_sample_mean':mean,'raw_sample_oscillation':osc,
                       'normalization_multiplier':2/osc,'normalized_samples_sha256_f64le':array_hash(normalized),
                       'raw_samples_sha256_f64le':array_hash(value)}
    return frozen,metadata


def resample_trigonometric(values,target):
    base=values.shape[0]
    if target==base:
        return values.copy()
    if target < base or base%2!=1 or target%2!=1:
        raise ValueError('Use odd target grids at least as large as the frozen odd source grid')
    indices=(np.rint(np.fft.fftfreq(base)*base).astype(int)%target)
    spectrum=np.zeros((target,target,target),complex)
    spectrum[np.ix_(indices,indices,indices)]=np.fft.fftn(values)/(base**3)
    result=np.fft.ifftn(spectrum)*(target**3)
    if np.max(abs(result.imag))>1e-12:
        raise ArithmeticError('Unexpected imaginary part in frozen-source interpolation')
    return result.real


def evaluate_on_base(values,base=33):
    """Evaluate a fine-grid trigonometric interpolant at the base grid, with alias folding."""
    n=values.shape[0]
    if n==base:
        return values.copy()
    indices=(np.rint(np.fft.fftfreq(n)*n).astype(int)%base)
    spectrum=np.zeros((base,base,base),complex)
    flat_indices=(indices[:,None,None]*base*base+indices[None,:,None]*base+indices[None,None,:]).ravel()
    np.add.at(spectrum.ravel(),flat_indices,(np.fft.fftn(values)/(n**3)).ravel())
    return (np.fft.ifftn(spectrum)*(base**3)).real


def scalar_readout(normalized,lam=.12,nu=.25,length=2*np.pi):
    n=normalized.shape[0]
    k=frequencies(n,length)
    k2=sum(x*x for x in k)
    peak=float(np.max(normalized))
    psi0=np.exp((normalized-peak)/(2*nu))
    psi_hat=np.fft.fftn(psi0)*np.exp(-nu*lam*k2)
    psi=np.fft.ifftn(psi_hat).real
    if np.min(psi)<=0:
        raise ArithmeticError('Nonpositive sampled heat field')
    potential=peak+2*nu*np.log(psi)
    potential_hat=np.fft.fftn(potential)
    hessian=np.empty((n,n,n,3,3),float)
    gradients=[np.fft.ifftn(1j*ki*psi_hat).real for ki in k]
    identity_error_squared=0.; hessian_norm_squared=0.; identity_max=0.
    for i in range(3):
        for j in range(i,3):
            component=(float(i==j)+lam*np.fft.ifftn(-k[i]*k[j]*potential_hat).real)
            hessian[...,i,j]=component; hessian[...,j,i]=component
            psi_second=np.fft.ifftn(-k[i]*k[j]*psi_hat).real
            independent=float(i==j)+2*nu*lam*(psi_second/psi-gradients[i]*gradients[j]/psi**2)
            difference=component-independent
            multiplicity=1 if i==j else 2
            identity_error_squared+=multiplicity*float(np.sum(difference*difference))
            hessian_norm_squared+=multiplicity*float(np.sum(component*component))
            identity_max=max(identity_max,float(np.max(abs(difference))))
    xx,yy,zz=hessian[...,0,0],hessian[...,1,1],hessian[...,2,2]
    xy,xz,yz=hessian[...,0,1],hessian[...,0,2],hessian[...,1,2]
    density=xx*(yy*zz-yz*yz)-xy*(xy*zz-yz*xz)+xz*(xy*yz-yy*xz)
    # LAPACK determinant is an independent implementation check, not a continuum test.
    determinant_error=float(np.max(abs(density-np.linalg.det(hessian))))
    minimum=float(np.min(np.linalg.eigvalsh(hessian)))
    metrics={
        'min_psi':float(np.min(psi)), 'max_psi':float(np.max(psi)),
        'min_hessian_eig':minimum,'mass_err':float(abs(np.mean(density)-1)),
        'raw_mean_rho':float(np.mean(density)), 'min_rho':float(np.min(density)), 'max_rho':float(np.max(density)),
        'sampled_input_oscillation':float(np.max(normalized)-np.min(normalized)),
        'heat_minimum_below_sampled_initial_minimum':float(max(0.,float(np.min(psi0))-float(np.min(psi)))),
        'chain_rule_hessian_relative_frobenius_error':float(np.sqrt(identity_error_squared/hessian_norm_squared)),
        'chain_rule_hessian_max_absolute_error':identity_max,
        'independent_determinant_max_absolute_error':determinant_error,
    }
    return metrics,density


def make_figure(fields,out,length=2*np.pi):
    n=next(iter(fields.values())).shape[0]
    h=length/n; mid=n//2; zslice=mid*h
    plt.rcParams.update({'font.size':13,'axes.titlesize':14,'axes.labelsize':13})
    fig,axes=plt.subplots(2,3,figsize=(12.5,8.2),layout='constrained')
    ax=axes.ravel()[0]
    mu=np.linspace(-3.5,3.5,401)
    ax.fill_between(mu,abs(mu),3.7,color='#d8eef8',label=r'Conditional $u\geq |\mu|$')
    ax.plot(mu,mu,color='#b63a31',label=r'$u_S=\mu$')
    ax.plot(mu,-mu,'--',color='#2366a2',label=r'$u_C=-\mu$')
    ax.scatter([0],[0],s=20,c='black',zorder=4)
    ax.set(xlim=(-3.2,3.2),ylim=(-1.1,3.6),xlabel=r'$\mu=\log(m/m_*)$',ylabel=r'$u=\log(r/r_*)$',title='(a) Reciprocal mass scales')
    ax.set_box_aspect(1)
    ax.legend(fontsize=11,loc='lower center');ax.grid(alpha=.2)
    figure_labels=['Localized input','Ring input','Tube input','Fourier input','Mixed input']
    for index,(key,density) in enumerate(fields.items(),start=1):
        ax=axes.ravel()[index]
        im=ax.imshow(density[:,:,mid].T,origin='lower',extent=(-h/2,length-h/2,-h/2,length-h/2),cmap='viridis')
        ax.set_title(f'({chr(97+index)}) {figure_labels[index-1]}')
        ax.set_xticks([0,np.pi,length-h]);ax.set_xticklabels(['0',r'$\pi$',r'$2\pi-h$'])
        ax.set_yticks([0,np.pi,length-h]);ax.set_yticklabels(['0',r'$\pi$',r'$2\pi-h$'])
        ax.set_xlabel('$x$');ax.set_ylabel('$y$')
        fig.colorbar(im,ax=ax,fraction=.046,pad=.04,label=r'$\rho_{\rm sh}$')
    fig.suptitle(f'Prescribed scalar readouts on $33^3$ samples\n$z=\\pi-\\pi/33={zslice:.5f}$; common readout',fontsize=15)
    fig.savefig(out/(DRIVER_STEM+'.png'),dpi=220)
    fig.savefig(out/(DRIVER_STEM+'.pdf'))
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=Path('.'))
    parser.add_argument('--grids',type=int,nargs='+',default=[33,65,97])
    parser.add_argument('--skip-figure',action='store_true')
    args=parser.parse_args()
    if args.grids[0]!=33 or args.grids!=sorted(set(args.grids)) or any(n<33 or n%2!=1 for n in args.grids):
        raise ValueError('Grid list must start at 33 and strictly increase through odd sizes')
    out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    runtime={'python':sys.version,'numpy':np.__version__,'matplotlib':matplotlib.__version__,'platform':platform.platform(),'float_dtype':'float64'}
    runtime_sha256=sha256(json.dumps(runtime,sort_keys=True).encode())
    protocol={
        'version':'V10.10 amended prescribed-fixture controls',
        'written_utc':datetime.now(timezone.utc).isoformat(),
        'written_before_this_amended_execution':True,'independent_preregistration':False,
        'provenance_note':'Thresholds and extra checks declared after inspecting the submitted results; no pre-observation or independent preregistration is asserted.',
        'grid':{'N':33,'L':float(2*np.pi),'parity':'odd','refinement_grids':args.grids},
        'operator_parameters':{'lambda':.12,'nu':.25,'osc_norm':2.},
        'source_policy':'Freeze normalized N33 trigonometric interpolants; resample their Fourier coefficients without random regeneration or renormalization.',
        'source_is_physically_registered':False,
        'torus_geometry':{'major_radius_R0':1.2,'scalar_width':.38,'cochain_envelope_width':.65,'axis_denominator_epsilon':1e-12},
        'seed':20261130,'legacy_fixture_key_meanings':LABELS,
        'thresholds':{'algebra_max_abs_or_relative':1e-13,'cochain_identity_max_abs':1e-11,'exact_sector_period_max_abs':1e-11,'sampled_heat_and_hessian_minimum_strictly_greater_than':0.,'finest_raw_mass_error':1e-8,'finest_chain_rule_relative_hessian_error':1e-5,'independent_determinant_max_absolute_error':1e-12},
        'refinement_scope':'Finite-grid consistency diagnostics; no rigorous continuum-error or global convexity certificate and no output topology extraction.',
        'no_density_renormalization':True,'weighted_coclosure_or_interface_solve':False,
        'submitted_input_hashes':SUBMITTED_HASHES,'runtime':runtime,'runtime_sha256':runtime_sha256,
        'executed_driver_sha256':sha256(Path(__file__).read_bytes()),
    }
    protocol_path=out/(STEM+'_protocol.json');write_json(protocol_path,protocol)
    print('Protocol saved before amended execution.',flush=True)
    algebra=verify_compton_schwarzschild_duality()
    cochains=cochain_control()
    frozen,input_metadata=registered_inputs()
    np.savez_compressed(out/(STEM+'_frozen_inputs.npz'),**frozen)
    metrics_by_grid={};base_fields={};previous_base={};refinement={key:[] for key in frozen}
    for n in args.grids:
        metrics_by_grid[str(n)]={}
        for key,source in frozen.items():
            samples=resample_trigonometric(source,n)
            metrics,density=scalar_readout(samples)
            metrics_by_grid[str(n)][key]=metrics
            at_base=evaluate_on_base(density)
            if n==33:
                base_fields[key]=density.copy()
            else:
                old=previous_base[key]
                refinement[key].append({'from_grid':args.grids[args.grids.index(n)-1],'to_grid':n,'comparison_grid':33,
                    'relative_l2_difference_at_base_points':float(np.linalg.norm(at_base-old)/np.linalg.norm(at_base)),
                    'max_absolute_difference_at_base_points':float(np.max(abs(at_base-old)))})
            previous_base[key]=at_base
            print(f'N={n} {key}: min eig={metrics["min_hessian_eig"]:.9g}; mass error={metrics["mass_err"]:.3g}',flush=True)
    threshold=protocol['thresholds'];checks={}
    checks['algebra_identities']=all(value<=threshold['algebra_max_abs_or_relative'] for key,value in algebra.items() if key.endswith('_err'))
    checks['exact_cochain_bianchi']=cochains['d2_F_bianchi_max_err']<=threshold['cochain_identity_max_abs']
    checks['exact_cochain_gauge_invariance']=cochains['gauge_invariance_max_err']<=threshold['cochain_identity_max_abs']
    checks['exact_sector_periods_vanish']=all(v['max_absolute']<=threshold['exact_sector_period_max_abs'] for v in cochains['exact_sector_two_torus_periods'].values())
    harmonic=cochains['separate_constant_harmonic_T3_control']
    checks['separate_T3_harmonic_closed_coclosed']=harmonic['d2_max_abs']==0. and harmonic['d1_transpose_max_abs']==0.
    checks['separate_T3_harmonic_nonzero_period']=abs(harmonic['periods']['xy']['minimum']-1.)<=1e-12 and abs(harmonic['periods']['xy']['maximum']-1.)<=1e-12
    checks['nonzero_coclosure_recorded_as_unsolved']=cochains['d1_transpose_F_max_abs']>threshold['cochain_identity_max_abs']
    for key in frozen:
        for n in args.grids:
            metric=metrics_by_grid[str(n)][key]
            checks[f'{key}_N{n}_sampled_positivity']=metric['min_psi']>0 and metric['min_hessian_eig']>0 and metric['min_rho']>0
            checks[f'{key}_N{n}_independent_determinant']=metric['independent_determinant_max_absolute_error']<=threshold['independent_determinant_max_absolute_error']
        metric=metrics_by_grid[str(args.grids[-1])][key]
        checks[f'{key}_finest_raw_mass']=metric['mass_err']<=threshold['finest_raw_mass_error']
        checks[f'{key}_finest_chain_rule']=metric['chain_rule_hessian_relative_frobenius_error']<=threshold['finest_chain_rule_relative_hessian_error']
    result={
        'version':'V10.10 amended controls', 'run_completed_utc':datetime.now(timezone.utc).isoformat(),
        'executed_driver_sha256':protocol['executed_driver_sha256'],
        'protocol_sha256':sha256(protocol_path.read_bytes()),'runtime':runtime,'runtime_sha256':runtime_sha256,
        'compton_schwarzschild_duality':algebra,
        'toroidal_S1_em_cochain_verification':cochains,
        'unified_3d_morphology_preflight_N33':metrics_by_grid['33'],
        'legacy_fixture_key_meanings':LABELS,'registered_fixture_samples':input_metadata,
        'frozen_input_file':{'file':STEM+'_frozen_inputs.npz','sha256':sha256((out/(STEM+'_frozen_inputs.npz')).read_bytes())},
        'same_source_refinement':{'grids':args.grids,'metrics':metrics_by_grid,'successive_density_differences':refinement,
                                  'normalization_frozen_at_N33':True,'random_source_regenerated':False,'density_renormalized':False},
        'verification_checks':checks,'verification_checks_passed':sum(checks.values()),'verification_checks_total':len(checks),
        'complete':all(checks.values()),'complete_scope':'Completion of these finite numerical controls only; no physical Gate-0, topology classification, coupled electromagnetic solve, or isolated existence closure.',
        'strict_continuum_convexity_inferred_from_samples':False,'physical_execution_ready':False,'output_topology_measured':False,
    }
    write_json(out/(STEM+'_results.json'),result)
    if not args.skip_figure:
        make_figure(base_fields,out)
    print(f'Passed {sum(checks.values())}/{len(checks)} declared finite-control checks.',flush=True)
    if not all(checks.values()):
        raise SystemExit('One or more declared controls failed; retain and inspect the result record.')


if __name__=='__main__':
    main()
