"""Reproducible two-dimensional Hopf--Cole readout benchmark (V9-B).

The baseline numerical operations, source seed, selectors, function names,
and output filenames are retained. This revision corrects interpretation
and figure labels, records raw fields, and provides complete diagnostic
arrays. The computational graph here is 2D; a graph lift would be 3D.
No Counterspace equilibrium, three-dimensional foam, reciprocal-field
coupling, power tessellation or full AQUAL boundary-value problem is solved.
The exact continuum mass theorem is distinct from sampled-grid residuals.

Run with Python + NumPy + Matplotlib in the desired output directory.
"""

import json
import platform
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def build_grid(N=256, L=2.0 * np.pi):
    dx = L / N
    k1d = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    kx, ky = np.meshgrid(k1d, k1d, indexing="xy")
    k2 = kx**2 + ky**2
    return dx, kx, ky, k2


def generate_multiscale_source_potential(N=256, L=2.0 * np.pi, ns=2.1, seed=20261128):
    """Generate a single multi-scale power-law Gaussian source potential Phi_0."""
    dx, kx, ky, k2 = build_grid(N, L)
    rng = np.random.default_rng(seed)
    white = rng.normal(0.0, 1.0, size=(N, N))
    w_hat = np.fft.fft2(white)
    kmag = np.sqrt(k2)
    amp = np.zeros_like(kmag)
    mask = (kmag >= 1.0) & (kmag <= N / 3.0)
    amp[mask] = (kmag[mask] ** (-ns / 2.0)) * np.exp(-0.5 * (kmag[mask] / (N / 8.0)) ** 2)
    phi0 = np.fft.ifft2(w_hat * amp).real
    phi0 = (phi0 - np.mean(phi0)) / (np.std(phi0) + 1e-30)
    return phi0


def hopf_cole_convex_hull(phi0, lam, nu, kx, ky, k2):
    """
    Fourier collocation approximation to a periodic Hopf--Cole potential.
    The returned determinant uses spectral derivatives of sampled log(psi).
    Continuum positivity/conservation do not by themselves certify this grid.
    """
    phi0_max = float(np.max(phi0))
    psi0 = np.exp((phi0 - phi0_max) / (2.0 * nu))
    psi_hat = np.fft.fft2(psi0) * np.exp(-nu * lam * k2)
    psi = np.fft.ifft2(psi_hat).real
    min_psi = float(np.min(psi))
    assert min_psi > 0.0, f"Nonpositive sampled heat field: min_psi={min_psi}"
    phi = phi0_max + 2.0 * nu * np.log(psi)

    phi_hat = np.fft.fft2(phi)
    phixx = np.fft.ifft2(-(kx**2) * phi_hat).real
    phiyy = np.fft.ifft2(-(ky**2) * phi_hat).real
    phixy = np.fft.ifft2(-(kx * ky) * phi_hat).real

    Hxx = 1.0 + lam * phixx
    Hyy = 1.0 + lam * phiyy
    Hxy = lam * phixy

    rho_shadow = Hxx * Hyy - Hxy**2
    min_eig = 0.5 * ((Hxx + Hyy) - np.sqrt(np.maximum((Hxx - Hyy) ** 2 + 4.0 * Hxy**2, 0.0)))

    return {
        "phi": phi,
        "psi": psi,
        "Hxx": Hxx, "Hyy": Hyy, "Hxy": Hxy,
        "rho_shadow": rho_shadow,
        "min_psi": min_psi,
        "max_psi": float(np.max(psi)),
        "min_rho": float(np.min(rho_shadow)),
        "min_eig": float(np.min(min_eig)),
        "mean_rho": float(np.mean(rho_shadow)),
        "max_rho": float(np.max(rho_shadow)),
        "void_fraction": float(np.mean(rho_shadow < 0.35)),
        "knot_fraction": float(np.mean(rho_shadow > 5.0)),
    }


def compute_minkowski_invariants(field, dx, thresholds):
    """Periodic grid excursion diagnostics.

    V0: occupied area fraction; V1: grid-edge perimeter/area;
    V2: Euler characteristic/area of the occupied-vertex induced cubical
    complex (4-connected foreground). Legacy genus key means -V2; it is
    an Euler-density proxy, not a proof of genus or foliation invariance.
    """
    f = (field - np.mean(field)) / (np.std(field) + 1e-30)
    ny, nx = f.shape
    A = float(nx * ny * dx * dx)
    V0, V1, V2 = [], [], []
    for th in thresholds:
        m = (f > th).astype(np.int8)
        v0 = float(m.mean())
        eh = np.abs(np.roll(m, -1, axis=1) - m).sum()
        ev = np.abs(np.roll(m, -1, axis=0) - m).sum()
        v1 = float((eh + ev) * dx / A)
        n1 = int(m.sum())
        n2 = int((m & np.roll(m, -1, axis=1)).sum() + (m & np.roll(m, -1, axis=0)).sum())
        n3 = int((m & np.roll(m, -1, axis=1) & np.roll(m, -1, axis=0) & np.roll(np.roll(m, -1, axis=1), -1, axis=0)).sum())
        v2 = float((n1 - n2 + n3) / A)
        V0.append(v0)
        V1.append(v1)
        V2.append(v2)
    return {
        "thresholds": [float(t) for t in thresholds],
        "V0": V0,
        "V1": V1,
        "V2": V2,
        "genus": [-v for v in V2],
    }


def radial_aqual_check(rho_macro, dx, a_star=1.2e-10):
    """
    Construct an explicitly imposed spherical algebraic radial surrogate.
    A 2D enclosed-density sum is divided by r**2 and normalized so the
    first g_bar sample is 40*a_star. The MOND/AQUAL spherical relation
    mu(g_obs/a_star)*g_obs=g_bar is then inverted algebraically. This is
    neither a 2D or 3D AQUAL PDE solve nor a calibrated galaxy prediction.
    """
    N = rho_macro.shape[0]
    iy, ix = np.unravel_index(int(np.argmax(rho_macro)), rho_macro.shape)
    y_idx = (np.arange(N) - iy + N // 2) % N - N // 2
    x_idx = (np.arange(N) - ix + N // 2) % N - N // 2
    X, Y = np.meshgrid(x_idx * dx, y_idx * dx, indexing="xy")
    R = np.sqrt(X**2 + Y**2)

    r_edges = np.geomspace(1.5 * dx, 0.40 * np.pi, 22)
    r_centers = np.sqrt(r_edges[:-1] * r_edges[1:])

    M_enc = np.array([float(np.sum(np.maximum(rho_macro[R <= rc], 0.0)) * dx**2) for rc in r_centers])
    g_raw = M_enc / (r_centers**2)
    scale_factor = (40.0 * a_star) / (g_raw[0] + 1e-30)
    g_bar = g_raw * scale_factor

    x = g_bar / a_star
    y = np.sqrt(0.5 * (x**2 + np.sqrt(x**4 + 4.0 * x**2)))
    g_obs = y * a_star
    v_newton = np.sqrt(r_centers * g_bar)
    v_aqual = np.sqrt(r_centers * g_obs)

    return {
        "knot_xy": [int(ix), int(iy)],
        "r": [float(v) for v in r_centers],
        "g_bar": [float(v) for v in g_bar],
        "g_obs": [float(v) for v in g_obs],
        "v_newton_norm": [float(v / v_aqual[-1]) for v in v_newton],
        "v_aqual_norm": [float(v / v_aqual[-1]) for v in v_aqual],
    }


def main():
    N = 256
    L = 2.0 * np.pi
    dx, kx, ky, k2 = build_grid(N, L)
    phi0 = generate_multiscale_source_potential(N=N, L=L, ns=2.1, seed=20261128)
    regimes = [("micro_foam", 0.045, 0.095),
               ("meso_web", 0.160, 0.095),
               ("macro_galactic", 0.450, 0.095)]
    outputs, summary_regimes, arrays = {}, {}, {"phi0": phi0}
    for name, lam, nu in regimes:
        res = hopf_cole_convex_hull(phi0, lam=lam, nu=nu, kx=kx, ky=ky, k2=k2)
        outputs[name] = res
        summary_regimes[name] = {
            "lambda": lam, "nu": nu, "min_psi": res["min_psi"],
            "mean_rho": res["mean_rho"],
            "mass_conservation_err": abs(res["mean_rho"] - 1.0),
            "max_rho": res["max_rho"], "min_hessian_eig": res["min_eig"],
            "void_fraction": res["void_fraction"],
            "knot_fraction": res["knot_fraction"],
            "min_rho_raw": res["min_rho"], "max_psi": res["max_psi"],
            "psi_dynamic_range": res["max_psi"] / res["min_psi"],
        }
        for field in ["phi", "psi", "rho_shadow", "Hxx", "Hyy", "Hxy"]:
            arrays[f"{name}_{field}"] = res[field]
    # Raw densities are positive in this run: no clipping or mass renormalization.
    rho_micro = outputs["micro_foam"]["rho_shadow"]
    rho_macro = outputs["macro_galactic"]["rho_shadow"]
    assert min(float(rho_micro.min()), float(rho_macro.min())) > 0
    rho_nested = 0.65 * np.log1p(rho_macro) + 0.35 * np.log1p(rho_micro)
    arrays["weighted_log_display"] = rho_nested
    thresholds = np.linspace(-1.5, 2.5, 37)
    mf = {name: compute_minkowski_invariants(np.log1p(res["rho_shadow"]), dx, thresholds)
          for name, res in outputs.items()}
    aqual_res = radial_aqual_check(rho_macro, dx, a_star=1.2e-10)
    gb = np.asarray(aqual_res["g_bar"])
    go = np.asarray(aqual_res["g_obs"])
    rr = np.asarray(aqual_res["r"])
    vn = np.asarray(aqual_res["v_newton_norm"])
    va = np.asarray(aqual_res["v_aqual_norm"])
    a_star = 1.2e-10
    residual = go / np.sqrt(1 + (a_star / go)**2) - gb
    summary = {
        "grid": {"N": N, "L": L, "ns": 2.1, "seed": 20261128},
        "regimes": summary_regimes,
        "aqual_dominant_knot": {
            "knot_xy": aqual_res["knot_xy"],
            "g_bar_range": [float(gb[-1]), float(gb[0])],
            "g_obs_range": [float(go[-1]), float(go[0])],
            "legacy_range_fields_mean": "outer, first endpoint pair; not global extrema",
            "g_bar_true_range": [float(gb.min()), float(gb.max())],
            "g_obs_true_range": [float(go.min()), float(go.max())],
            "g_bar_over_astar_true_range": [float(gb.min()/a_star), float(gb.max()/a_star)],
            "outer_v_ratio_aqual_over_newton": float(va[-1]/vn[-1]),
            "outer_five_bin_log_slope_v_surrogate": float(np.polyfit(np.log(rr[-5:]), np.log(va[-5:]), 1)[0]),
            "outer_five_bin_log_slope_v_newton": float(np.polyfit(np.log(rr[-5:]), np.log(vn[-5:]), 1)[0]),
            "max_relative_algebraic_residual": float(np.max(np.abs(residual)/gb)),
            "interpretation": "Imposed spherical algebraic radial surrogate from a normalized 2D enclosed-density profile; no AQUAL PDE solve or deep-regime sample.",
        },
        "minkowski_genus_peak": {
            "micro_max_genus": float(max(mf["micro_foam"]["genus"])),
            "macro_max_genus": float(max(mf["macro_galactic"]["genus"])),
        },
        "topology_diagnostics": mf,
        "radial_surrogate_arrays": aqual_res,
        "interpretation": {
            "implemented_dimension": 2,
            "source": "One fixed pseudorandomly generated, spectrally filtered source; no ontological randomness is assumed.",
            "spectrum": "Filter variance proportional to k**(-2.1)*exp(-(k/32)**2), with 1<=k<=256/3, then unit sample variance.",
            "selectors": "Three readouts of one fixed source, not a physical time trajectory or one combined conservative density.",
            "weighted_log_display": "0.65*log1p(rho_macro)+0.35*log1p(rho_micro); display only, not a density or solved nested equilibrium.",
            "topology": "Legacy genus key is -chi/area for the occupied-vertex periodic cubical complex, sampled at 37 separately standardized log-density thresholds; not foliation-invariant.",
            "continuum_vs_grid": "Exact continuum convexity and mass identity are proved separately; grid values and finite residuals are diagnostics, not interval certificates.",
        },
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "matplotlib": matplotlib.__version__},
    }
    Path("convex_hull_shadow_foam_v9_results.json").write_text(json.dumps(summary, indent=2))
    np.savez_compressed("convex_hull_shadow_foam_v9_fields.npz", **arrays)

    # One-page figure with explicit dimensions, definitions, and surrogate status.
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.8})
    fig, ax = plt.subplots(3, 2, figsize=(7.6, 9.6), constrained_layout=True)
    vmax = max(float(np.log1p(rho_micro).max()), float(np.log1p(rho_macro).max()))
    for panel, rho, title in [(ax[0,0], rho_micro, r"(a) Small selector: $\lambda=0.045$"),
                              (ax[0,1], rho_macro, r"(b) Large selector: $\lambda=0.450$")]:
        im = panel.imshow(np.log1p(rho), origin="lower", extent=[0,L,0,L], cmap="viridis", vmin=0, vmax=vmax)
        panel.set_title(title)
        panel.set_xlabel(r"$x$ (code units)")
        panel.set_ylabel(r"$y$ (code units)")
        panel.set_xticks([0,np.pi,2*np.pi], ["0",r"$\pi$",r"$2\pi$"])
        panel.set_yticks([0,np.pi,2*np.pi], ["0",r"$\pi$",r"$2\pi$"])
        fig.colorbar(im, ax=panel, fraction=.045, pad=.025, label=r"$\log(1+\rho)$")
    kx_pt, ky_pt = aqual_res["knot_xy"]
    ax[0,1].plot(kx_pt*dx,ky_pt*dx,"o",mfc="none",mec="crimson",ms=6,mew=1.0)
    im=ax[1,0].imshow(rho_nested,origin="lower",extent=[0,L,0,L],cmap="viridis")
    ax[1,0].set_title("(c) Weighted log-display composite")
    ax[1,0].set_xlabel(r"$x$ (code units)");ax[1,0].set_ylabel(r"$y$ (code units)")
    ax[1,0].set_xticks([0,np.pi,2*np.pi],["0",r"$\pi$",r"$2\pi$"])
    ax[1,0].set_yticks([0,np.pi,2*np.pi],["0",r"$\pi$",r"$2\pi$"])
    fig.colorbar(im,ax=ax[1,0],fraction=.045,pad=.025,label="Display value")
    colors=["#007f85","#a27d28","#5c3d8e"]
    for (name,lam,nu),color in zip(regimes,colors):
        ax[1,1].plot(mf[name]["thresholds"],mf[name]["genus"],color=color,lw=1.5,label=fr"$\lambda={lam:g}$")
    ax[1,1].axhline(0,color="gray",lw=.7)
    ax[1,1].set_title("(d) Periodic-grid excursion topology")
    ax[1,1].set_xlabel("Standardized log-density threshold")
    ax[1,1].set_ylabel(r"Euler-density proxy $-\chi/A$")
    ax[1,1].legend();ax[1,1].grid(alpha=.2)
    ax[2,0].loglog(gb/a_star,go/a_star,"o-",color="#2466aa",ms=3,lw=1.2,label="Imposed radial surrogate")
    limits=np.geomspace(.8,60,120)
    ax[2,0].loglog(limits,limits,"--",color="gray",lw=1,label="Newtonian relation")
    ax[2,0].loglog(limits,np.sqrt(limits),":",color="#bf4840",lw=1.2,label="Deep-limit reference")
    ax[2,0].axvline(1,color="black",ls="-.",lw=.7)
    ax[2,0].set_title("(e) Algebraic acceleration surrogate")
    ax[2,0].set_xlabel(r"$g_{\mathrm{bar}}/a_*$ (chosen calibration)")
    ax[2,0].set_ylabel(r"$g_{\mathrm{obs}}/a_*$")
    ax[2,0].legend(loc="upper left");ax[2,0].grid(which="both",alpha=.2)
    ax[2,1].plot(rr,va,"o-",color="#2466aa",lw=1.2,ms=3,label="Algebraic surrogate")
    ax[2,1].plot(rr,vn,"--",color="gray",lw=1.2,label="Newtonian surrogate")
    ax[2,1].set_title("(f) Conditional radial speed profiles")
    ax[2,1].set_xlabel("Radius from density maximum (code units)")
    ax[2,1].set_ylabel(r"$v(r)/v_{\mathrm{surrogate,out}}$")
    ax[2,1].legend();ax[2,1].grid(alpha=.2)
    fig.suptitle("One fixed source, three two-dimensional readouts", fontsize=11)
    fig.savefig("convex_hull_shadow_foam_v9.png", dpi=300)
    fig.savefig("convex_hull_shadow_foam_v9_figure.pdf")
    plt.close(fig)
    print(json.dumps({"regimes":summary_regimes,"aqual_dominant_knot":summary["aqual_dominant_knot"]},indent=2))


if __name__ == "__main__":
    main()
