"""Independent exact-matrix and rational-algebra checks of V10.10 controls."""
from pathlib import Path
from fractions import Fraction
import importlib.util
import json
import hashlib
import numpy as np
import sympy as sp

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('amended_v1010',HERE/'tcgs_v10_10_duality_morphology_and_torus_em.py')
amended=importlib.util.module_from_spec(spec);spec.loader.exec_module(amended)
n=3;v=n**3
vertex=lambda p: np.ravel_multi_index(tuple(x%n for x in p),(n,n,n))
shift=lambda p,j: tuple(p[k]+int(k==j) for k in range(3))
D0=np.zeros((3*v,v),dtype=np.int64)
D1=np.zeros((3*v,3*v),dtype=np.int64)
D2=np.zeros((v,3*v),dtype=np.int64)
for p in np.ndindex(n,n,n):
 q=vertex(p)
 for axis in range(3):
  D0[axis*v+q,q]-=1;D0[axis*v+q,vertex(shift(p,axis))]+=1
 for plane,(i,j) in enumerate([(0,1),(1,2),(2,0)]):
  row=plane*v+q
  D1[row,i*v+q]+=1;D1[row,j*v+vertex(shift(p,i))]+=1
  D1[row,i*v+vertex(shift(p,j))]-=1;D1[row,j*v+q]-=1
 for plane,axis in [(1,0),(2,1),(0,2)]:
  D2[q,plane*v+vertex(shift(p,axis))]+=1;D2[q,plane*v+q]-=1
ranks=[int(sp.Matrix(matrix.tolist()).rank()) for matrix in (D0,D1,D2)]
betti=[v-ranks[0],3*v-ranks[0]-ranks[1],3*v-ranks[1]-ranks[2],v-ranks[2]]
rng=np.random.default_rng(1910)
a=rng.integers(-9,10,size=(3,n,n,n));f=rng.integers(-9,10,size=(3,n,n,n))
matrix_checks={
 'D1_D0_exact_integer_zero':bool(np.all(D1@D0==0)),
 'D2_D1_exact_integer_zero':bool(np.all(D2@D1==0)),
 'matrix_matches_roll_d1':bool(np.array_equal(D1@a.ravel(),np.asarray(amended.d1(a)).ravel())),
 'matrix_matches_roll_d2':bool(np.array_equal(D2@f.ravel(),amended.d2(f).ravel())),
 'transpose_matches_adjoint':bool(np.array_equal(D1.T@f.ravel(),np.asarray(amended.d1_adjoint(f)).ravel())),
 'ranks_over_Q':ranks,'betti_numbers_of_full_cubical_T3':betti,
 'expected_betti_numbers_match':betti==[1,3,3,1],
 'scope':'An explicit periodic 3-cube complex; no excised S1 or four-dimensional complement is used.',
}
hbar=Fraction('1.054571817e-34');c=Fraction('2.99792458e8');G=Fraction('6.67430e-11')
ms2=hbar*c/(2*G)
masses=[Fraction(x) for x in ['9.1093837015e-31','1.67262192369e-27','1','1.98847e30','1e41']]
dual=lambda m:ms2/m
rS=lambda m:2*G*m/(c*c)
compton=lambda m:hbar/(m*c)
algebra={
 'product_exact_rational':all(rS(m)*compton(m)==2*hbar*G/(c*c*c) for m in masses),
 'involution_exact_rational':all(dual(dual(m))==m for m in masses),
 'first_exchange_exact_rational':all(rS(dual(m))==compton(m) for m in masses),
 'second_exchange_exact_rational':all(compton(dual(m))==rS(m) for m in masses),
 'scope':'Exact arithmetic for entered decimal constants and five rational masses; not a physical-constant uncertainty assessment.',
}
# Check zero-padding and alias-fold evaluation independently on analytic modes.
coords=lambda size:2*np.pi*np.arange(size)/size
x,y,z=np.meshgrid(coords(33),coords(33),coords(33),indexing='ij')
base=np.sin(3*x-5*y+7*z)+.17*np.cos(13*x+8*y-11*z)
xf,yf,zf=np.meshgrid(coords(65),coords(65),coords(65),indexing='ij')
fine=np.sin(3*xf-5*yf+7*zf)+.17*np.cos(13*xf+8*yf-11*zf)
interpolation={
 'frozen_source_upsampling_max_error':float(np.max(abs(amended.resample_trigonometric(base,65)-fine))),
 'fine_interpolant_at_base_max_error':float(np.max(abs(amended.evaluate_on_base(fine)-base))),
}
record={'verification_driver_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
 'amended_driver_sha256':hashlib.sha256((HERE/'tcgs_v10_10_duality_morphology_and_torus_em.py').read_bytes()).hexdigest(),
 'explicit_incidence_matrix_checks':matrix_checks,'rational_algebra_checks':algebra,
 'analytic_fourier_interpolation_checks':interpolation,'sympy_version':sp.__version__,
 'passed':all(x for x in matrix_checks.values() if isinstance(x,bool)) and all(x for x in algebra.values() if isinstance(x,bool)) and max(interpolation.values())<1e-12}
(HERE/'v10_10_independent_verification.json').write_text(json.dumps(record,indent=2)+'\n')
print(json.dumps(record,indent=2))
assert record['passed']
