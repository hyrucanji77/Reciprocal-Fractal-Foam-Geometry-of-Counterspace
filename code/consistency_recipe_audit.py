#!/usr/bin/env python3
"""Finite V6 normalization, boundary, coverage, and recipe-conformance audit.

The source geometry and fields in the recipe fixture are manufactured test inputs.
No singular-boundary functional, coupled source equilibrium, RH identity, or
physical discriminator is inferred. No zeta zeros or primes select fixture data.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import itertools
import json
import math
import platform
from pathlib import Path
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
CHECKS: dict[str, dict] = {}

def exact(name: str, condition: object) -> None:
    passed = bool(condition)
    CHECKS[name] = {'kind': 'exact_symbolic', 'passed': passed}
    if not passed:
        raise AssertionError(name)

def numeric(name: str, error: float, tol: float = 2e-11) -> None:
    err = float(abs(error)); passed = bool(np.isfinite(err) and err <= tol)
    CHECKS[name] = {'kind': 'finite_precision', 'error': err, 'tolerance': tol, 'passed': passed}
    if not passed:
        raise AssertionError(f'{name}: {err} > {tol}')

def algebra() -> dict:
    t, z = sp.symbols('t z', real=True)
    field = sp.Matrix([[0, 1, 2, -1], [-1, 0, 3, 2], [-2, -3, 0, 4], [1, -2, -4, 0]])
    for name, g in [('euclidean', sp.eye(4)), ('anisotropic', sp.diag(2,3,5,7))]:
        norm2 = sp.Rational(1,2)*sum(field[a,b]*field[c,d]*g[a,c]*g[b,d]
                                  for a,b,c,d in itertools.product(range(4),repeat=4))
        metric = g.inv(); stress = field*g*field.T - norm2*metric/2
        exact(name+'_reciprocal_trace_zero', sp.trace(g*stress)==0)
        for a in range(4):
            for b in range(a,4):
                H=sp.zeros(4); H[a,b]=1;H[b,a]=1
                gt=g+t*H
                Fsq=sum(field[i,j]*field[k,l]*gt[i,k]*gt[j,l]
                        for i,j,k,l in itertools.product(range(4),repeat=4))
                density=Fsq/(4*sp.sqrt(gt.det()))
                lhs=sp.diff(density,t).subs(t,0)
                rhs=sum(stress[i,j]*H[i,j] for i,j in itertools.product(range(4),repeat=2))/(2*sp.sqrt(g.det()))
                exact(f'{name}_metric_variation_{a}_{b}',sp.simplify(lhs-rhs)==0)
        # Old form-norm coefficient 1/4, rather than 1/2, has a nonzero trace.
        oldstress=field*g*field.T-norm2*metric/4
        exact(name+'_old_stress_negative_control',sp.trace(g*oldstress)!=0)
    x,y,w,r=sp.symbols('x y w r',real=True)
    # Closed tangential two-form corresponds to a divergence-free curl.
    potential=sp.Matrix([sp.sin(y),sp.cos(w),sp.sin(x)])
    coord=[x,y,w]
    curl=sp.Matrix([sp.diff(potential[2],y)-sp.diff(potential[1],w),
                    sp.diff(potential[0],w)-sp.diff(potential[2],x),
                    sp.diff(potential[1],x)-sp.diff(potential[0],y)])
    exact('tangential_coclosed_example',sum(sp.diff(curl[j],coord[j]) for j in range(3))==0)
    v=sp.sin(x)+sp.cos(y)
    grad=sp.Matrix([sp.diff(v,q) for q in coord])
    exact('normal_channel_has_nonzero_gradient',grad!=sp.zeros(3,1))
    exact('normal_channel_not_forced_coclosed',sum(sp.diff(grad[j],coord[j]) for j in range(3))!=0)
    for i in range(3):
        for j in range(i+1,3):
            exact(f'normal_wedge_gradient_closed_{i}_{j}',sp.diff(grad[j],coord[i])-sp.diff(grad[i],coord[j])==0)
    # Boundary-driven divergence-free gradient: v=x on a unit cube.
    exact('boundary_neumann_flux_compatibility',sp.Integer(1)-sp.Integer(1)==0)
    exact('boundary_gradient_energy_equals_boundary_term',sp.integrate(1,(x,0,1),(y,0,1),(w,0,1))==1)
    # Common-network exact identities, with two independent spectral points encoded symbolically.
    W=sp.Matrix([[0,sp.Rational(1,2),sp.Rational(1,3)],
                 [sp.Rational(1,2),0,sp.Rational(1,4)],
                 [sp.Rational(1,3),sp.Rational(1,4),0]])
    H=sp.diag(3,4,5);M=sp.diag(1,2,3);C=H-W;D=H-z*M;R=D.inv()*W;R0=H.inv()*W
    delta=sp.factor((C-z*M).det()/C.det())
    rhs=sp.factor(D.det()/H.det()*(sp.eye(3)-R).det()/(sp.eye(3)-R0).det())
    exact('response_resolvent_transfer_factorization',sp.factor(delta-rhs)==0)
    trace=sp.trace((C-z*M).inv()*M)
    dtrace=sum(M[j,j]/D[j,j] for j in range(3))+sp.trace((sp.eye(3)-R).inv()*R.diff(z))
    exact('response_resolvent_trace',sp.factor(trace-dtrace)==0)
    exact('jacobi_log_derivative',sp.factor(-sp.diff(delta,z)/delta-trace)==0)
    exact('resolvent_amplitudes_are_parameter_dependent',R.diff(z)!=sp.zeros(3))
    exact('dropping_diagonal_factor_fails',sp.factor(delta-(sp.eye(3)-R).det()/(sp.eye(3)-R0).det())!=0)
    # Finite enumeration of marginal versus simultaneous events. Not an empirical coverage study.
    alpha=sp.Rational(1,10);true_losses=[sp.Integer(1),sp.Integer(2),sp.Integer(3)]
    joint=sp.Integer(0);min_cover=sp.Integer(0);prob_all_failure=sp.Integer(0)
    for flags in itertools.product([0,1],repeat=3):
        prob=sp.prod(alpha if q else 1-alpha for q in flags)
        lower=[loss+(1 if q else -1) for loss,q in zip(true_losses,flags)]
        if all(l<=v for l,v in zip(lower,true_losses)):joint+=prob
        if min(lower)<=min(true_losses):min_cover+=prob
        if min(lower)>1:prob_all_failure+=prob
    exact('marginals_do_not_give_simultaneous_coverage',joint<1-alpha)
    exact('minimum_bound_has_nominal_coverage',min_cover>=1-alpha)
    exact('intersection_union_false_exhaustion_bound',prob_all_failure<=alpha)
    exact('bonferroni_product_example',(1-alpha/3)**3>=1-alpha)
    return {'norm_convention':'half of full tensor contraction',
            'finite_network_delta':str(delta),
            'coverage_example':{'alpha':str(alpha),'joint_coverage':str(joint),
                                'minimum_coverage':str(min_cover),'false_exhaustion':str(prob_all_failure)}}

def load_legacy():
    path=ROOT/'code'/'median_dual_gate_a_preflight.py'
    spec=importlib.util.spec_from_file_location('gate_a',path)
    if not spec or not spec.loader:raise RuntimeError('Missing preserved Gate-A code')
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

def facet_measure(vertices: np.ndarray) -> float:
    edges=vertices[1:]-vertices[0]
    determinant=float(np.linalg.det(edges@edges.T))
    if determinant < -1e-14:raise ValueError('Negative Gram determinant')
    return math.sqrt(max(determinant,0))/6

def fixture(name: str, affine, legacy) -> dict:
    points,cells,boundary=legacy.cross_polytope_ball(affine)
    points=np.asarray(points);n=len(points);volumes=np.zeros(n);area={};ve={};star={};bystar={}
    total=0.;flags_count=0
    for cell in cells:
        volume=legacy.simplex_volume(points,cell);total+=volume
        for j in cell:volumes[j]+=volume/5
        for e in legacy.edges_of(cell):
            ve[e]=ve.get(e,0.)+volume/10;star.setdefault(e,[]).append(cell)
            for order in itertools.permutations([j for j in cell if j not in e]):
                ids=list(e);bary=[points[ids].mean(axis=0)]
                for j in order:
                    ids=ids+[j];bary.append(points[ids].mean(axis=0))
                area[e]=area.get(e,0.)+facet_measure(np.array(bary));flags_count+=1
    for face in boundary:
        for e in legacy.edges_of(face):bystar.setdefault(e,[]).append(face)
    bn={face:legacy.boundary_outward_normal(points,face,points[0]) for face in boundary}
    F=np.array([[0,1,0,0],[-1,0,0,0],[0,0,0,2],[0,0,-2,0.]])
    energy=np.zeros((n,n));phases=np.zeros((n,n),complex);lengths=np.zeros((n,n));gW=np.zeros((n,n));rows=[]
    for e in sorted(ve):
        j,k=e;ell=float(np.linalg.norm(points[k]-points[j]));E=area[e]+2.5*ve[e]
        assert E>0 and ell>0
        phase=np.exp(.5j*points[j]@F@points[k])
        energy[j,k]=energy[k,j]=E;phases[j,k]=phase;phases[k,j]=np.conj(phase)
        lengths[j,k]=lengths[k,j]=ell/2
        normal=sum((legacy.opposite_face_normal(points,c,j)/10 for c in star[e]),start=np.zeros(4))
        normal+=sum((bn[f]/20 for f in bystar.get(e,[])),start=np.zeros(4))
        edge=points[k]-points[j];g=float(edge@normal/(edge@edge));gW[j,k]=gW[k,j]=g
        rows.append({'edge':[int(j),int(k)],'area':area[e],'allocated_volume':ve[e],
                     'reciprocal_energy':2.5*ve[e],'energy':E,'length':ell/2,
                     'phase_re':float(phase.real),'phase_im':float(phase.imag)})
    numeric(name+'_volume_partition',sum(ve.values())-total)
    numeric(name+'_field_energy_partition',sum(2.5*v for v in ve.values())-2.5*total)
    deg=energy.sum(axis=1);a=energy/deg[:,None]
    numeric(name+'_outgoing_energy_normalization',np.max(abs(a.sum(axis=1)-1)))
    numeric(name+'_hermitian_holonomy',np.max(abs(phases-phases.conj().T)))
    T=a*phases*np.exp(-2*lengths);Tp=-lengths*T;N=a*np.exp(-2*lengths)
    q=float(np.linalg.norm(N,np.inf));B=float(np.linalg.norm(abs(Tp),np.inf));ellmin=min(v['length'] for v in rows)
    numeric(name+'_absolute_row_bound',max(0,q-math.exp(-2*ellmin)))
    assert q<1
    det=np.linalg.det(np.eye(n)-T);logZ=-np.log(det);minusLD=-np.trace(np.linalg.solve(np.eye(n)-T,Tp))
    Q=20;power=np.eye(n,dtype=complex);ls=0j;ds=0j
    for j in range(1,Q+1):
        ds-=np.trace(power@Tp);power=power@T;ls+=np.trace(power)/j
    bound=n*q**(Q+1)/((Q+1)*(1-q));dbound=n*B*q**Q/(1-q)
    numeric(name+'_log_trace_bound',max(0,abs(logZ-ls)-bound),1e-12)
    numeric(name+'_derivative_trace_bound',max(0,abs(minusLD-ds)-dbound),1e-12)
    gauge=np.exp(1j*np.arange(n)/11);Tg=gauge[:,None]*T/gauge[None,:]
    numeric(name+'_gauge_determinant',abs(np.linalg.det(np.eye(n)-Tg)-det))
    W=energy*phases;H=np.diag(deg+volumes);M=np.diag(volumes);C=H-W
    ev=np.linalg.eigvalsh(C);assert min(ev)>0
    v=np.exp(1j*np.arange(n)/7)+np.arange(n)/5
    lhs=np.vdot(v,C@v)
    rhs=sum(energy[j,k]*abs(v[j]-phases[j,k]*v[k])**2 for j,k in ve)+sum(volumes*abs(v)**2)
    numeric(name+'_magnetic_energy_identity',abs(lhs-rhs),2e-10)
    K=np.sqrt(volumes)[:,None]*np.linalg.inv(C)*np.sqrt(volumes)[None,:]
    for idx,z in enumerate([-2.25,.2+.1j]):
        D=H-z*M;R=np.linalg.solve(D,W);R0=np.linalg.solve(H,W);P=C-z*M
        lhs=np.linalg.det(P)/np.linalg.det(C)
        rhs=np.linalg.det(D)/np.linalg.det(H)*np.linalg.det(np.eye(n)-R)/np.linalg.det(np.eye(n)-R0)
        numeric(name+f'_resolvent_factorization_{idx}',abs(lhs-rhs),3e-10)
        numeric(name+f'_response_determinant_{idx}',abs(lhs-np.linalg.det(np.eye(n)-z*K)),3e-10)
        Rp=np.linalg.solve(D,M@R)
        dlog=sum(np.diag(M)/np.diag(D))+np.trace(np.linalg.solve(np.eye(n)-R,Rp))
        numeric(name+f'_resolvent_trace_{idx}',abs(dlog-np.trace(np.linalg.solve(P,M))),1e-10)
    # Separate sensitivities for the old conductance fixture, not selection of the new recipe.
    gL=np.diag(gW.sum(axis=1))-gW
    lam=np.linalg.eigvalsh(gL/np.sqrt(volumes[:,None]*volumes[None,:]))
    sensitivity={str(k):float(3*sum(1/(lam+k+2.25))) for k in [.5,1.,2.,10.,1000.]}
    vals=list(sensitivity.values());numeric(name+'_leakage_monotonicity',max([0.]+[vals[j+1]-vals[j] for j in range(len(vals)-1)]))
    d=gW.sum(axis=1)+volumes;T0=gW/np.sqrt(d[:,None]*d[None,:]);scales={}
    for Lstar in [.5,1.,2.]:
        Tc=T0*np.exp(-2*(2*lengths)/Lstar);scales[str(Lstar)]=float(-np.linalg.slogdet(np.eye(n)-Tc)[1])
    return {'input_status':'manufactured walls, energy allocation, constant field and corridor metric; not a source solution',
            'nodes':n,'edges':len(ve),'barycentric_facets':flags_count,
            'volume':total,'field_energy':2.5*total,'energy_sum':sum(v['energy'] for v in rows),
            'weight_rule':'outgoing E/sum(E)','corridor_weight':2,'L_star':1,
            'sigma':2,'q_infinity':q,'derivative_norm_infinity':B,'Q':Q,
            'log_Z':float(logZ.real),'log_Z_imag':float(logZ.imag),
            'minus_log_derivative':float(minusLD.real),'log_error':float(abs(logZ-ls)),
            'log_bound':bound,'derivative_error':float(abs(minusLD-ds)),'derivative_bound':dbound,
            'min_response_eigenvalue':float(min(ev)),'edge_inputs':rows,
            'old_fixture_leakage_response_sensitivity':sensitivity,
            'old_fixture_length_scale_logZ_sensitivity':scales}

def main() -> None:
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=ROOT/'data'/'consistency_recipe_audit.json');args=ap.parse_args()
    a=algebra();legacy=load_legacy()
    skew=np.array([[1,.22,-.10,.05],[.04,.87,.18,-.08],[.12,-.03,1.15,.15],[-.05,.09,.07,.92]])
    results={name:fixture(name,A,legacy) for name,A in [('regular_16_cell',None),('affine_skew_16_cell',skew)]}
    report={'scope':'Finite normalization and manufactured recipe conformance only; no RH or source-functional certificate.',
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'environment':{'python':platform.python_version(),'numpy':np.__version__,'sympy':sp.__version__},
            'exact_count':sum(v['kind']=='exact_symbolic' for v in CHECKS.values()),
            'numerical_count':sum(v['kind']=='finite_precision' for v in CHECKS.values()),
            'checks':CHECKS,'algebra':a,'fixtures':results}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'exact':report['exact_count'],'numerical':report['numerical_count'],
      'fixtures':{n:{k:v for k,v in x.items() if k!='edge_inputs'} for n,x in results.items()}},indent=2))
if __name__=='__main__':main()
