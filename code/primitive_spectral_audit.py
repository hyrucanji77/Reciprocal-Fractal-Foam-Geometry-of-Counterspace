#!/usr/bin/env python3
"""Finite algebra and source-mesh diagnostics for primitive/spectral readouts.

The scalar networks are declared regular-domain test reductions. They do not
supply the singular boundary functional, a continuum limit, or an RH proof.
All exact checks are distinguished from finite-precision numerical checks.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import itertools
import json
import platform
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp

ROOT = Path(__file__).resolve().parent.parent
checks: dict[str, dict[str, object]] = {}

def exact(name: str, value: object) -> None:
    ok = bool(value)
    checks[name] = {"kind": "exact_symbolic", "passed": ok}
    if not ok:
        raise AssertionError(name)

def numerical(name: str, error: float, tolerance: float = 2e-11) -> None:
    ok = bool(np.isfinite(error) and error <= tolerance)
    checks[name] = {"kind": "finite_precision", "passed": ok,
                    "error": float(error), "tolerance": float(tolerance)}
    if not ok:
        raise AssertionError(f"{name}: {error} > {tolerance}")

def primitive_necklaces(n: int, vertices: int = 3):
    """Directed closed vertex words, rotation quotient only; backtracking allowed."""
    for word in itertools.product(range(vertices), repeat=n):
        if any(word[j] == word[(j+1) % n] for j in range(n)):
            continue
        if word != min(word[j:]+word[:j] for j in range(n)):
            continue
        if any(n % k == 0 and word == word[:k]*(n//k) for k in range(1,n)):
            continue
        yield word

def exact_checks() -> dict[str, object]:
    z, s, r = sp.symbols('z s r')
    W = sp.Matrix([[0,sp.Rational(1,2),sp.Rational(1,3)],
                   [sp.Rational(1,2),0,sp.Rational(1,4)],
                   [sp.Rational(1,3),sp.Rational(1,4),0]])
    d = (sp.eye(3)-z*W).det().expand()
    expected = 1-sp.Rational(61,144)*z**2-sp.Rational(1,12)*z**3
    exact('triangle_determinant', sp.expand(d-expected)==0)
    primitive = {}
    for n in range(1,9):
        primitive[n] = []
        for word in primitive_necklaces(n):
            weight = sp.prod(W[word[j],word[(j+1)%n]] for j in range(n))
            primitive[n].append(weight)
        # A primitive word of m letters has m rooted representatives.
        coefficient = sum(sp.Rational(m,n)*sum(w**(n//m) for w in primitive[m])
                          for m in primitive if n%m==0)
        exact(f'primitive_trace_coefficient_{n}', sp.simplify(coefficient-sp.trace(W**n)/n)==0)
    truncated = sum(sp.trace(W**n)*z**n/sp.Integer(n) for n in range(1,9))
    exact('logdet_trace_series_order_8', sp.series(-sp.log(d)-truncated,z,0,9).removeO().expand()==0)
    G = sp.diag(1,sp.I,-1)
    exact('gauge_similarity_determinant', sp.expand((sp.eye(3)-z*G*W*G.inv()).det()-d)==0)
    exact('triangle_holonomy_telescope', sp.simplify(G[0,0]/G[1,1]*G[1,1]/G[2,2]*G[2,2]/G[0,0])==1)
    N = sp.Matrix([[0,2,1],[0,0,3],[0,0,0]])
    exact('acyclic_nilpotence', N**3==sp.zeros(3))
    exact('acyclic_determinant_one', (sp.eye(3)-z*N).det()==1)
    C = sp.Matrix([[3,-1,0],[-1,3,-1],[0,-1,2]])
    M = sp.diag(1,2,1)
    P = C-z*M
    Pii = P[:2,:2]
    Schur = P[2,2]-(P[2,:2]*Pii.inv()*P[:2,2])[0]
    exact('schur_full_pencil', sp.factor(P.det()-Pii.det()*Schur)==0)
    S0 = sp.simplify(Schur.subs(z,0))
    exact('schur_static_not_full', sp.factor(P.det()/C.det()-(1-z/S0))!=0)
    # The rational Schur factor retains the interior determinant denominator.
    exact('schur_cancellation_denominator', sp.degree(sp.denom(sp.cancel(Schur)),z)>0)
    det_norm = sp.factor(P.det()/C.det())
    exact('normalized_pencil_at_zero', det_norm.subs(z,0)==1)
    x = sp.symbols('x', positive=True)
    f = x**sp.Rational(-1,2)*sp.exp(-sp.log(x)**2)
    exact('mellin_half_density_involution', sp.simplify(x**-1*f.subs(x,1/x)-f)==0)
    Gs = sp.sqrt(sp.pi)*sp.exp((s-sp.Rational(1,2))**2/4)
    exact('mellin_gaussian_reflection', sp.simplify(Gs.subs(s,1-s)-Gs)==0)
    for mult in [1,2,3,5]:
        rho = sp.Rational(2,5)+sp.I*sp.Rational(7,3)
        F = (s-rho)**mult*sp.exp(s)
        exact(f'logarithmic_residue_{mult}', sp.simplify(sp.residue(sp.cancel(sp.diff(F,s)/F),s,rho)-mult)==0)
        exact(f'pole_zero_cancellation_{mult}', sp.simplify((s-rho)**mult/(s-rho)**mult)==1)
    # Rational relations between prime logarithms reduce to an integer valuation matrix.
    primes = list(sp.primerange(2,30))
    V = sp.Matrix([[sp.factorint(p).get(q,0) for p in primes] for q in primes])
    exact('prime_valuation_independence', V==sp.eye(len(primes)))
    return {'triangle_determinant':str(d),
            'primitive_necklace_counts_through_8':{str(k):len(v) for k,v in primitive.items()},
            'schur_function':str(sp.factor(Schur)),
            'full_normalized_pencil':str(det_norm),
            'mellin_gaussian':str(Gs)}

def mesh_model(name: str, affine: np.ndarray | None, legacy) -> dict[str, object]:
    points,cells,boundary = legacy.cross_polytope_ball(affine)
    n=len(points)
    masses=np.zeros(n)
    e2c={}; e2b={}
    for cell in cells:
        vol=legacy.simplex_volume(points,cell)
        for j in cell: masses[j]+=vol/5
        for e in legacy.edges_of(cell):e2c.setdefault(e,[]).append(cell)
    for face in boundary:
        for e in legacy.edges_of(face):e2b.setdefault(e,[]).append(face)
    bn={face:legacy.boundary_outward_normal(points,face,points[0]) for face in boundary}
    W=np.zeros((n,n)); lengths=np.zeros((n,n)); incidence=[]; conductances=[]
    for (j,k),star in sorted(e2c.items()):
        normal=sum((legacy.opposite_face_normal(points,c,j)/10 for c in star),start=np.zeros(4))
        normal+=sum((bn[b]/20 for b in e2b.get((j,k),[])),start=np.zeros(4))
        edge=points[k]-points[j]; ell=float(np.linalg.norm(edge))
        conductance=float(edge@normal/(edge@edge))
        if conductance <= 0: raise ValueError('The positive-network test class is not satisfied')
        W[j,k]=W[k,j]=conductance; lengths[j,k]=lengths[k,j]=ell
        row=np.zeros(n);row[j]=-1;row[k]=1;incidence.append(row);conductances.append(conductance)
    B=np.array(incidence); L=B.T@np.diag(conductances)@B
    numerical(name+'_flux_conservation',float(np.max(abs(L@np.ones(n)))))
    diagonal=W.sum(axis=1)+masses # fixed dimensionless leakage coefficient kappa=1
    C=np.diag(diagonal)-W
    numerical(name+'_cochain_stiffness_identity',float(np.max(abs(C-(L+np.diag(masses))))))
    cmin=float(np.linalg.eigvalsh(C)[0]);
    if cmin <=0:raise AssertionError('C is not positive')
    invsqrt=diagonal**-.5
    P0=invsqrt[:,None]*W*invsqrt[None,:]
    T=P0*np.exp(-2*lengths)
    Tp=-lengths*T
    q=float(np.linalg.norm(T,2)); Bnorm=float(np.linalg.norm(Tp,2))
    if q>=1:raise AssertionError('No certified norm convergence disk')
    logdet=-float(np.linalg.slogdet(np.eye(n)-T)[1]); H=float(np.trace(np.linalg.solve(np.eye(n)-T,-Tp)))
    Q=12; power=np.eye(n); logsum=0.; Hsum=0.
    for k in range(1,Q+1):
        Hsum+=float(np.trace(power@(-Tp)));power=power@T;logsum+=float(np.trace(power))/k
    Eb=n*q**(Q+1)/((Q+1)*(1-q)); EH=n*Bnorm*q**Q/(1-q)
    numerical(name+'_logdet_tail_bound',max(0,abs(logdet-logsum)-Eb),2e-13)
    numerical(name+'_derivative_tail_bound',max(0,abs(H-Hsum)-EH),2e-13)
    numerical(name+'_zero_parameter_normalization',abs(np.linalg.det(np.eye(n)-P0)-np.linalg.det(C)/np.prod(diagonal)))
    masssqrt=np.sqrt(masses)
    K=masssqrt[:,None]*np.linalg.inv(C)*masssqrt[None,:]
    eig=np.linalg.eigvalsh(K)
    numerical(name+'_pencil_determinant',abs(np.linalg.det(C+2.25*np.diag(masses))/np.linalg.det(C)-np.linalg.det(np.eye(n)+2.25*K)),1e-9)
    source_trace=float(3*np.sum(eig/(1+2.25*eig)))
    target=mp.mpf(1)/2+1-mp.log(mp.pi)/2+mp.digamma(1)/2+mp.diff(mp.zeta,2)/mp.zeta(2)
    gauge=np.exp(1j*np.arange(n)/7)
    Tg=gauge[:,None]*T/gauge[None,:]
    numerical(name+'_phase_gauge_invariance',abs(np.linalg.det(np.eye(n)-Tg)-np.linalg.det(np.eye(n)-T)))
    return {'vertices':n,'edges':len(e2c),'kappa':1,'sigma':2,'truncation_order':Q,
            'min_conductance':min(conductances),'min_C_eigenvalue':cmin,'norm_T':q,
            'log_Z':logdet,'primitive_log_series':logsum,'log_series_error':abs(logdet-logsum),
            'log_series_bound':Eb,'minus_log_derivative':H,'derivative_error':abs(H-Hsum),'derivative_bound':EH,
            'response_prime_trace_at_s_2':source_trace,'arithmetic_target_at_s_2':float(target),
            'trace_residual':abs(source_trace-float(target))}

def main() -> None:
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=ROOT/'data'/'primitive_spectral_audit.json')
    args=parser.parse_args()
    mp.mp.dps=70
    legacy_path=ROOT/'code'/'median_dual_gate_a_preflight.py'
    spec=importlib.util.spec_from_file_location('legacy_geometry',legacy_path)
    if spec is None or spec.loader is None:raise RuntimeError('Legacy Gate-A module is missing')
    legacy=importlib.util.module_from_spec(spec);spec.loader.exec_module(legacy)
    algebra=exact_checks()
    affine=np.array([[1,.22,-.10,.05],[.04,.87,.18,-.08],[.12,-.03,1.15,.15],[-.05,.09,.07,.92]])
    meshes={name:mesh_model(name,A,legacy) for name,A in [('regular_16_cell',None),('affine_skew_16_cell',affine)]}
    report={'scope':'Finite manufactured identities and regular source-mesh reductions; no continuum or arithmetic-identity certificate.',
            'environment':{'python':platform.python_version(),'numpy':np.__version__,'sympy':sp.__version__,'mpmath':mp.__version__},
            'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'checks':checks,'exact_count':sum(v['kind']=='exact_symbolic' for v in checks.values()),
            'numerical_count':sum(v['kind']=='finite_precision' for v in checks.values()),'algebra':algebra,'meshes':meshes}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'exact':report['exact_count'],'numerical':report['numerical_count'],'meshes':meshes},indent=2))

if __name__=='__main__':
    main()
