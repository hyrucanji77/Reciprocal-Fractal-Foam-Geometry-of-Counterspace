"""Solved advection–diffusion refinements and forcing examples. Run as a script."""

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse.linalg import splu

from fv_system import mode_matrix, physical_balance, time_weights

HERE = Path(__file__).resolve().parent
EPS = np.finfo(float).eps


def write_table(name, rows):
    filename = HERE / "data" / (name + ".csv")
    with filename.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def solve_batch(initial, forcing, h, dt, a, diffusion, scheme):
    """One factorization per spatial frequency for all independent cases.

    Inputs have dimensions (M, cases) and (N+1,M,cases). No restriction
    in time is made in the solves. The spatial FFT block-diagonalizes
    a periodic Cartesian assemblage and is inverted before observation.
    """
    N, M = forcing.shape[0]-1, forcing.shape[1]
    weighted = time_weights(N, dt)[:, None, None] * np.fft.rfft(forcing, axis=1)
    weighted[0] += np.fft.rfft(initial, axis=0)
    modes = np.empty_like(weighted)
    for j in range(M//2+1):
        mat = mode_matrix(2*np.pi*j/M, N, h, dt, a, diffusion, scheme)
        modes[:, j] = splu(mat).solve(weighted[:, j])
    return np.fft.irfft(modes, n=M, axis=1)


def integrated(array, h, weights):
    return float(h * np.sum(weights[:, None] * array))


def bump(argument):
    """C-infinity compact bump on |argument|<1."""
    result = np.zeros_like(argument, dtype=float)
    inside = np.abs(argument) < 1
    result[inside] = np.exp(-1/(1-argument[inside]**2))
    return result


def sources(x, t, cfg):
    h, dt = x[1]-x[0], t[1]-t[0]
    n, m = len(t)-1, len(x)
    weights = time_weights(n, dt)
    cases = {}
    target = cfg["integrated_load"]
    for label, event in (("terminal", t[-1]), ("interior", cfg["interior_event"])):
        i = round(event/dt)
        assert np.isclose(t[i], event)
        f = np.zeros((n+1, m))
        f[i, :] = 1
        cases[label+"_uniform_density1"] = (event, f)
        cases[label+"_uniform_impulse"] = (event, f * (target/integrated(f,h,weights)))
        cell = np.zeros_like(f)
        cell[i,m//2] = target/(h*weights[i])
        cases[label+"_cell_impulse"] = (event, cell)

        # Fixed spatial width. Only the integration normalization varies with mesh.
        spatial = bump((x-cfg["bump_space_center"])/cfg["bump_space_radius"])
        width = cfg["bump_time_width"]
        start = event-width
        if label == "terminal":
            temporal = bump((t-event)/width)  # smooth up to the outflow boundary
        else:
            temporal = bump((t-(start+event)/2)/(width/2))
        density = temporal[:,None]*spatial[None,:]
        density *= target/integrated(density,h,weights)
        cases[label+"_smooth_bump"] = (start, density)
    return cases


def diagnostics(u, initial, forcing, h, dt, a, diffusion, scheme):
    w = time_weights(len(u)-1, dt)
    residual = physical_balance(u, initial, forcing, h, dt, a, diffusion, scheme)
    load = integrated(forcing, h, w)
    return {
        "cell_balance_max":float(np.max(abs(residual))),
        "initial_cell_balance_max":float(np.max(abs(residual[0]))),
        "terminal_cell_balance_max":float(np.max(abs(residual[-1]))),
        "global_mass_defect":float(abs(h*np.sum(u[-1]-initial)-load)),
    }


def record_accuracy(u, forcing, x, t, a, diffusion, prefix, k):
    N, M = len(t)-1,len(x)
    h, dt = x[1]-x[0],t[1]-t[0]
    analytic = np.exp(-diffusion*k*k*t[:,None])*np.sin(k*(x[None,:]-a*t[:,None]))
    error = u-analytic
    l2 = np.sqrt(h * np.sum(error**2,axis=1))
    exact_residual = physical_balance(analytic, analytic[0], forcing, h, dt, a, diffusion)
    peak_index = int(np.argmax(analytic[0]))
    initial_defect = float(exact_residual[0, peak_index])
    return {**prefix, "a":a,"D":diffusion, "Co":a*dt/h,"Fo":diffusion*dt/(h*h),
            "final_L2x":float(l2[-1]),"max_time_L2x":float(np.max(l2)),
            "space_time_L2":np.sqrt(integrated(error**2,h,time_weights(N,dt))),
            "initial_nodal_error_L2x":float(l2[0]),
            "initial_exact_halfcell_residual_at_sine_peak":initial_defect,
            "initial_exact_halfcell_residual_over_theta2":initial_defect / (k*h)**2,
            "observed_order_final":"", "observed_order_spacetime":"",
            **diagnostics(u,analytic[0],forcing,h,dt,a,diffusion,"upwind")}


def exact_uniform(N, Q, scheme):
    """Analytic comparison only. Returned values never generate solved data."""
    n = np.arange(N+1)
    if scheme == "upwind":
        p = math.sqrt(5)-2
        b = -(2+math.sqrt(5))
        g = -(1+b)/(1+p)
        return Q*(b**(n-N) + g*b**(-N)*p**n)/(1+g*b**(-N)*p**N)
    r = 3-2*math.sqrt(2)
    k = N-n
    return 0.5*Q*((-1.0)**k + (r**k + (-1)**N*r**n)/(1+(-1)**N*r**N))


def uniform_checks():
    rows=[]
    for N in [3,4,5,8,15,16,40,41,64]:
        h,dt=1/8,1/N
        f=np.zeros((N+1,8,1))
        f[-1,:,0]=2/dt
        for scheme in ("upwind","central"):
            u=solve_batch(np.zeros((8,1)),f,h,dt,1,0.01,scheme)[:,0,0]
            exact=exact_uniform(N,1,scheme)
            k=np.arange(N,-1,-1)
            if scheme=="upwind":
                terminal_only=(-(math.sqrt(5)-2))**k
            else:
                terminal_only=0.5*((-1.0)**k + (3-2*math.sqrt(2))**k)
            rows.append({"N":N,"scheme":scheme,
                     "uniform_initial_nodal_value":u[0],"uniform_terminal_nodal_value":u[-1],
                     "max_discrepancy_exact":max(abs(u-exact)),
                     "max_discrepancy_terminal_leading":max(abs(u-terminal_only)),
                     "initial_discrepancy_terminal_leading":u[0]-terminal_only[0],
                     "midpoint_discrepancy_terminal_leading":u[N//2]-terminal_only[N//2]})
    return rows


def source_figure_reproduction():
    rows=[]
    N=M=40
    dt=h=1/40
    forcing=np.zeros((N+1,M,2))
    forcing[-1,:,0]=1
    forcing[-1,M//2,1]=1
    for Co,Fo in [(0.5,0),(2,0.5)]:
        for scheme in ("upwind","central"):
            u=solve_batch(np.zeros((M,2)),forcing,h,dt,Co*h/dt,Fo*h*h/dt,scheme)
            for k in range(N+1):
                rows.append({"M":M,"N":N,"Co":Co,"Fo":Fo,"scheme":scheme,"k":k,
                             "uniform_signed":u[N-k,0,0],"single_node_Linf":np.max(abs(u[N-k,:,1])),
                             "uniform_abs_over_dt":abs(u[N-k,0,0])/dt,
                             "single_node_Linf_over_dt":np.max(abs(u[N-k,:,1]))/dt})
    return rows


def run_refinements(cfg):
    accuracy, responses = [],[]
    a,D=cfg["advection"],cfg["diffusion"]
    k=2*np.pi*cfg["wave_number_index"]/cfg["length"]
    for path in ("linear","quadratic"):
        for M in cfg["spatial_nodes"]:
            N=(M*cfg["linear_steps_per_node"] if path=="linear"
               else M*M//cfg["quadratic_steps_divisor"])
            h,dt=cfg["length"]/M,cfg["time"]/N
            x,t=h*np.arange(M),dt*np.arange(N+1)
            w=time_weights(N,dt)
            cases=sources(x,t,cfg)
            labels=list(cases)+["accuracy"]
            forcing=np.stack([case[1] for case in cases.values()]+[np.zeros((N+1,M))],axis=-1)
            initial=np.zeros((M,len(labels)))
            initial[:,-1]=np.sin(k*x)
            grid={"path":path,"M":M,"N":N,"h":h,"dt":dt}
            for scheme in ("upwind","central"):
                U=solve_batch(initial,forcing,h,dt,a,D,scheme)
                if scheme=="upwind":
                    acc=record_accuracy(U[:,:,-1],forcing[:,:,-1],x,t,a,D,
                                        {"pde":"advection_diffusion",**grid},k)
                    accuracy.append(acc)
                for j,label in enumerate(cases):
                    event,f=cases[label]
                    u=U[:,:,j]
                    obs=event-cfg["gap"]
                    io=round(obs/dt)
                    assert np.isclose(t[io],obs)
                    obs_norm=np.sqrt(h*np.sum(u[io]**2))
                    peak=float(np.max(abs(u)))
                    # A conservative reporting threshold, not a proven error bound.
                    floor=cfg["roundoff_multiplier"]*EPS*(N+1)*max(1,peak)
                    responses.append({**grid,"a":a,"D":D,"Co":a*dt/h,"Fo":D*dt/h**2,
                        "scheme":scheme,"source":label,"input_start":event,"tau_observe":obs,
                        "gap":cfg["gap"],"first_nonzero_density_time":t[np.flatnonzero(np.any(f!=0,axis=1))[0]],
                        "integrated_load":integrated(f,h,w),"L2_forcing":np.sqrt(integrated(f*f,h,w)),
                        "L1_measure":integrated(abs(f),h,w),"node_source_max_density":np.max(abs(f)),
                        "earlier_L2x":obs_norm,"earlier_Linfx":np.max(abs(u[io])),
                        "earlier_signed_mean":h*np.sum(u[io]),"peak_abs_solution":peak,
                        "reporting_floor":floor,"below_reporting_floor":int(obs_norm<=floor),
                        **diagnostics(u,initial[:,j],f,h,dt,a,D,scheme)})
            # Diffusion-only branch checks the complete boundary system's order.
            pure=solve_batch(initial[:,-1:],forcing[:,:,-1:],h,dt,0,D,"upwind")
            accuracy.append(record_accuracy(pure[:,:,0],forcing[:,:,-1],x,t,0,D,
                                            {"pde":"pure_diffusion",**grid},k))
    for row in accuracy:
        previous=next((q for q in accuracy if q["pde"]==row["pde"] and q["path"]==row["path"]
                       and q["M"]*2==row["M"]),None)
        if previous:
            for key,out in [("final_L2x","observed_order_final"),("space_time_L2","observed_order_spacetime")]:
                row[out]=math.log(previous[key]/row[key],2)
    return accuracy,responses


def plot(accuracy,responses):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,
                         "pdf.fonttype":42,"axes.spines.top":False,"axes.spines.right":False})
    fig,(a,b)=plt.subplots(1,2,figsize=(7.0,2.8),layout="constrained")
    for path,marker,label in [("linear","o",r"$\Delta\tau=h/2$"),("quadratic","s",r"$\Delta\tau=16h^2$")]:
        rows=[r for r in accuracy if r["path"]==path and r["pde"]=="advection_diffusion"]
        a.loglog([r["M"] for r in rows],[r["final_L2x"] for r in rows],marker=marker,label=label)
    a.set(xlabel="Spatial nodes",ylabel=r"Final-time $L^2_x$ error",title="Smooth periodic solution")
    a.set_xticks([16,32,64,128],labels=["16","32","64","128"])
    a.minorticks_off()
    a.grid(alpha=.22)
    a.legend(frameon=False,fontsize=8)
    # Use only observations above the documented resolution threshold.
    for scheme,marker,label in [("upwind","o","Upwind"),("central","s","Central")]:
        for source,style,source_label in [("terminal_uniform_impulse","-","fixed Q"),
                                         ("terminal_uniform_density1","--","fixed density")]:
            rows=[r for r in responses if r["source"]==source and r["scheme"]==scheme
                  and r["path"]=="quadratic" and not r["below_reporting_floor"]]
            color="#086875" if scheme=="upwind" else "#ac4421"
            b.semilogy([r["gap"]/r["dt"] for r in rows],[r["earlier_L2x"] for r in rows],
                       linestyle=style,marker=marker,color=color,label=scheme+", "+source_label)
    b.set_xscale("log",base=2)
    b.set_xticks([2,8,32,128],labels=["2","8","32","128"])
    b.set(xlabel=r"Levels in fixed gap $1/8$",ylabel=r"Earlier $L^2_x$ response",
          title="Uniform terminal perturbation")
    b.grid(alpha=.22)
    b.legend(frameon=False,fontsize=7)
    fig.savefig(HERE/"figures"/"refinement_response.pdf",
                metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


def main():
    cfg=json.loads((HERE/"examples_config.json").read_text())
    (HERE/"data").mkdir(exist_ok=True)
    (HERE/"figures").mkdir(exist_ok=True)
    accuracy,responses=run_refinements(cfg)
    uniform=uniform_checks()
    write_table("fv_accuracy",accuracy)
    write_table("fv_sources",responses)
    write_table("fv_uniform_coefficients",uniform)
    write_table("fv_figure3",source_figure_reproduction())
    plot(accuracy,responses)
    if max(r["max_discrepancy_exact"] for r in uniform)>2e-13:
        raise RuntimeError("finite-interval uniform solution disagrees with analytic control")
    if max(r["global_mass_defect"] for r in responses)>2e-11:
        raise RuntimeError("mass balance tolerance exceeded")
    if max(r["cell_balance_max"] for r in responses)>2e-10:
        raise RuntimeError("direct finite-volume residual tolerance exceeded")
    print(f"{len(accuracy)} accuracy rows; {len(responses)} load cases; {len(uniform)} finite-interval checks")


if __name__=="__main__":
    main()
