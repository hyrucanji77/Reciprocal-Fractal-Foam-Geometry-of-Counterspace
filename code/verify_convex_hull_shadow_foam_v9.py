import sys, importlib.util, json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.fft import fft2, ifft2
project_root = Path(__file__).resolve().parent.parent
p = project_root / 'convex_hull_shadow_foam_v9.py'
spec=importlib.util.spec_from_file_location('original_v9',p)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
base=project_root/'data';base.mkdir(exist_ok=True)
N=256;L=2*np.pi;nu=.095
dx,kx,ky,k2=m.build_grid(N,L); phi0=m.generate_multiscale_source_potential()
report={'runtime':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'regimes':{}}
source_max=phi0.max();psi0=np.exp((phi0-source_max)/(2*nu))

def positive_kernel_evaluation(lam):
    t=nu*lam
    xx=np.arange(N)*dx
    D=xx[:,None]-xx[None,:]
    K=[np.zeros((N,N)) for i in range(3)]
    for j in range(-3,4):
        r=D+j*L
        g=dx/np.sqrt(4*np.pi*t)*np.exp(-r*r/(4*t))
        K[0]+=g
        K[1]+=-r/(2*t)*g
        K[2]+=(r*r/(4*t*t)-1/(2*t))*g
    a=K[0]@psi0;psi=a@K[0].T
    sx=a@K[1].T; sy=K[1]@psi0@K[0].T
    sxx=a@K[2].T; syy=K[2]@psi0@K[0].T;sxy=K[1]@psi0@K[1].T
    Hxx=1+2*nu*lam*(sxx/psi-(sx/psi)**2)
    Hyy=1+2*nu*lam*(syy/psi-(sy/psi)**2)
    Hxy=2*nu*lam*(sxy/psi-sx*sy/psi**2)
    rho=Hxx*Hyy-Hxy**2
    mineig=.5*(Hxx+Hyy-np.sqrt((Hxx-Hyy)**2+4*Hxy**2))
    phi=source_max+2*nu*np.log(psi)
    return {'psi':psi,'phi':phi,'rho':rho,'mineig':mineig}

for name,lam in [('micro',.045),('meso',.16),('macro',.45)]:
    r=m.hopf_cole_convex_hull(phi0,lam,nu,kx,ky,k2)
    cov=positive_kernel_evaluation(lam)
    rho=r['rho_shadow'];rr=cov['rho']
    a=m.radial_aqual_check(rho,dx)
    gb=np.array(a['g_bar']);go=np.array(a['g_obs']);radius=np.array(a['r'])
    residual=np.max(np.abs((go/1.2e-10)/np.sqrt(1+(go/1.2e-10)**2)*go-gb)/np.maximum(gb,1e-99))
    theta=np.linspace(-1.5,2.5,37)
    mf=m.compute_minkowski_invariants(np.log1p(rho),dx,theta)
    pp=int(np.argmax(mf['genus'])); genus_peak=mf['genus'][pp]
    rot=m.hopf_cole_convex_hull(np.rot90(phi0),lam,nu,kx,ky,k2)
    trans=m.hopf_cole_convex_hull(np.roll(phi0,5,axis=0),lam,nu,kx,ky,k2)
    report['regimes'][name]={
       'lambda':lam,'min_rho':float(rho.min()),'max_rho':float(rho.max()),'min_eig':r['min_eig'],'mean_rho':r['mean_rho'],
       'positive_kernel':{'min_rho':float(rr.min()),'max_rho':float(rr.max()),'min_eig':float(cov['mineig'].min()),'mean_rho':float(rr.mean()),'max_abs_rho_difference':float(np.max(np.abs(rr-rho))),'rms_rho_difference':float(np.sqrt(np.mean((rr-rho)**2))),'max_abs_phi_difference':float(np.max(np.abs(cov['phi']-r['phi'])))},
       'aqual_surrogate':{'min_gbar_over_astar':float((gb/1.2e-10).min()),'max_gbar_over_astar':float((gb/1.2e-10).max()),'algebraic_relative_residual':float(residual),'outer_log_slope_v':float(np.polyfit(np.log(radius[-5:]),np.log(np.array(a['v_aqual_norm'])[-5:]),1)[0]),'outer_log_slope_v_newton':float(np.polyfit(np.log(radius[-5:]),np.log(np.array(a['v_newton_norm'])[-5:]),1)[0]),'r_first':float(radius[0]),'r_last':float(radius[-1])},
       'topology':{'proxy_genus_peak':float(genus_peak),'peak_threshold':float(theta[pp]),'peak_Euler_integer':int(round(-genus_peak*L*L))},
       'equivariance':{'quarter_rotation_rms_rho':float(np.sqrt(np.mean((rot['rho_shadow']-np.rot90(rho))**2))),'integer_translation_rms_rho':float(np.sqrt(np.mean((trans['rho_shadow']-np.roll(rho,5,axis=0))**2)))}
    }
report['source']={'phi_min':float(phi0.min()),'phi_max':float(phi0.max()),'psi0_min':float(psi0.min()),'psi0_max':float(psi0.max()),'std':float(phi0.std()),'mean':float(phi0.mean()),'spectral_exponent':2.1,'cutoff_max':N/3,'gaussian_cutoff_scale':N/8}
# Foreground induced cubical-complex topology controls.
top={}
for name,field in [('empty',np.zeros((8,8))),('full',np.ones((8,8))),('one',np.eye(8)==-1),('ring',np.zeros((8,8))),('diagonal',np.zeros((8,8))),('wrapping_strip',np.zeros((8,8)))]:
    field=field.astype(float)
    if name=='one':field[3,3]=1
    if name=='ring':field[2:5,2:5]=1;field[3,3]=0
    if name=='diagonal':field[2,2]=field[3,3]=1
    if name=='wrapping_strip':field[2,:]=1
    # Choose threshold below/above standardized uniform field, to get full/empty.
    threshold=-1 if name=='full' else .5
    res=m.compute_minkowski_invariants(field,1,[threshold]);top[name]={'Euler':res['V2'][0]*64,'perimeter':res['V1'][0]*64,'area':res['V0'][0]*64}
report['topology_controls']=top
(base/'independent_verification.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
