import importlib.util,json,platform,time
from pathlib import Path
import numpy as np
from scipy.signal import resample
project_root=Path(__file__).resolve().parent.parent
p=project_root/'convex_hull_shadow_foam_v9.py'
(project_root/'data').mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('v9',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
phi256=m.generate_multiscale_source_potential();L=2*np.pi;nu=.095
report={'protocol':'All N sample the same N256 Fourier source. N128 is direct every-other-site sampling (underresolved source bandwidth85.3>64); N512 uses zero-padded Fourier interpolation, no re-normalization or RNG re-generation. Positive kernel values use periodized Gaussian quadrature and analytic kernel derivatives.','grids':{}}
reference={}
for N in [128,256,512]:
    if N==128: phi=phi256[::2,::2]
    elif N==256:phi=phi256.copy()
    else:phi=resample(resample(phi256,N,axis=0),N,axis=1)
    dx,kx,ky,k2=m.build_grid(N,L);xx=np.arange(N)*dx;D=xx[:,None]-xx[None,:]
    psi0=np.exp((phi-phi.max())/(2*nu));report['grids'][str(N)]={}
    for name,lam in [('micro',.045),('meso',.16),('macro',.45)]:
        try:
            r=m.hopf_cole_convex_hull(phi,lam,nu,kx,ky,k2)
        except AssertionError as exc:
            r=None;fft_error=str(exc)
        t=nu*lam;K=[np.zeros((N,N)) for i in range(3)]
        for j in range(-3,4):
            rr=D+j*L;g=dx/np.sqrt(4*np.pi*t)*np.exp(-rr*rr/(4*t))
            K[0]+=g;K[1]+=-rr/(2*t)*g;K[2]+=(rr*rr/(4*t*t)-1/(2*t))*g
        a=K[0]@psi0;psi=a@K[0].T;sx=a@K[1].T;sy=K[1]@psi0@K[0].T
        sxx=a@K[2].T;syy=K[2]@psi0@K[0].T;sxy=K[1]@psi0@K[1].T
        Hxx=1+2*nu*lam*(sxx/psi-(sx/psi)**2);Hyy=1+2*nu*lam*(syy/psi-(sy/psi)**2);Hxy=2*nu*lam*(sxy/psi-sx*sy/psi**2)
        rr=Hxx*Hyy-Hxy**2;mi=.5*(Hxx+Hyy-np.sqrt((Hxx-Hyy)**2+4*Hxy**2))
        res={'fft': {'error':fft_error} if r is None else {'mean_rho':r['mean_rho'],'min_rho':float(r['rho_shadow'].min()),'max_rho':r['max_rho'],'min_eig':r['min_eig'],'min_psi':r['min_psi']},'positive_kernel':{'mean_rho':float(rr.mean()),'min_rho':float(rr.min()),'max_rho':float(rr.max()),'min_eig':float(mi.min())}}
        if r is not None:res['fft_vs_kernel']={'max_abs':float(abs(rr-r['rho_shadow']).max()),'rms':float(np.sqrt(np.mean((rr-r['rho_shadow'])**2)))}
        if N==256:reference[name]=rr.copy()
        if N==512:res['kernel_vs_N256_same_points']={'max_abs':float(abs(rr[::2,::2]-reference[name]).max()),'rms':float(np.sqrt(np.mean((rr[::2,::2]-reference[name])**2)))}
        if N==256:
            phat=np.fft.fft2(r['phi']);phat[N//2,:]=0;phat[:,N//2]=0
            xx2=np.fft.ifft2(-kx*kx*phat).real;yy2=np.fft.ifft2(-ky*ky*phat).real;xy2=np.fft.ifft2(-kx*ky*phat).real
            rho2=(1+lam*xx2)*(1+lam*yy2)-(lam*xy2)**2
            res['Nyquist_removed_diagnostic_only']={'mean_rho':float(rho2.mean()),'rms_change':float(np.sqrt(np.mean((rho2-r['rho_shadow'])**2))),'max_change':float(abs(rho2-r['rho_shadow']).max())}
        report['grids'][str(N)][name]=res
        print(N,name,json.dumps(res),flush=True)
(project_root/'data/refinement_v9.json').write_text(json.dumps(report,indent=2))
