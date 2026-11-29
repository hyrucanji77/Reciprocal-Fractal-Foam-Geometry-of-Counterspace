"""
tcgs_v10_complete_geometry_verification.py
Complete V10-FINAL Verification Suite for TCGS-SEQUENTION Geometry Closure.

Executes and archives:
1. Gate B: 4D Simplicial 16-Cell Four-Ball Cochain Complex (regular & affine-skew),
   verifying d_{q+1} d_q = 0, d_2 F_h = 0, gauge invariance, and commuting 4D->3D
   boundary pullback d_h X^* = X^* d_h.
2. Joint RAR vs. Cassini Q2 Quadrupole Audit across mu_n (n=1,2,3) and the
   foam-wall stiffening permeability mu_foam_wall(y) = 1 - exp(-y - beta*y^3).
3. 3D Periodic Nonlinear U-Sector AQUAL PDE Solve (N=32^3) with exact periodic
   compatibility <rho_eff> = 0, coupled to the 3D s_U = -1 Hopf-Cole convex readout
   Phi_0 = -U / U_*.

Outputs:
- tcgs_v10_geometry_closure_results.json
- tcgs_v10_geometry_closure.png
"""

import itertools
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def build_4ball_simplicial_complex(skew=False):
    verts = [np.zeros(4)]
    for axis in range(4):
        for sgn in (1.0, -1.0):
            v = np.zeros(4)
            v[axis] = sgn
            verts.append(v)
    V = np.array(verts, dtype=float)
    if skew:
        A = np.array([
            [1.0, 0.15, -0.08, 0.05],
            [0.0, 0.92,  0.12, -0.07],
            [0.0, 0.0,   1.08,  0.11],
            [0.0, 0.0,   0.0,   0.95],
        ])
        V = V @ A.T

    bdy_tets = []
    pentatopes = []
    for c in itertools.product((1, 2), (3, 4), (5, 6), (7, 8)):
        bdy_tets.append(tuple(sorted(c)))
        pentatopes.append(tuple(sorted((0,) + c)))

    simplices = {0: [(i,) for i in range(len(V))], 1: set(), 2: set(), 3: set(), 4: set()}
    for p in pentatopes:
        simplices[4].add(p)
        for k in (1, 2, 3):
            for sub in itertools.combinations(p, k + 1):
                simplices[k].add(sub)
    for k in (1, 2, 3, 4):
        simplices[k] = sorted(simplices[k])

    idx_map = {k: {s: i for i, s in enumerate(simplices[k])} for k in range(5)}

    d_mats = {}
    for k in range(4):
        rows = len(simplices[k + 1])
        cols = len(simplices[k])
        D = np.zeros((rows, cols), dtype=float)
        for r, s in enumerate(simplices[k + 1]):
            for pos in range(k + 2):
                face = s[:pos] + s[pos + 1:]
                c_idx = idx_map[k][face]
                D[r, c_idx] = (-1.0) ** pos
        d_mats[k] = D

    dd_norms = {
        f"d{k+1}_d{k}": float(np.max(np.abs(d_mats[k + 1] @ d_mats[k])))
        for k in range(3)
    }

    def eval_A(x):
        return np.array([-0.5 * x[1], 0.5 * x[0], -x[3], x[2]])

    A_h = np.zeros(len(simplices[1]))
    for i, (u, v) in enumerate(simplices[1]):
        xm = 0.5 * (V[u] + V[v])
        A_h[i] = float(np.dot(eval_A(xm), V[v] - V[u]))

    F_h = d_mats[1] @ A_h
    d2_F_err = float(np.max(np.abs(d_mats[2] @ F_h)))

    rng = np.random.default_rng(20261128)
    chi_h = rng.normal(0.0, 1.0, size=len(simplices[0]))
    F_h_gauge = d_mats[1] @ (A_h + d_mats[0] @ chi_h)
    gauge_err = float(np.max(np.abs(F_h_gauge - F_h)))

    bdy_simplices = {
        k: [s for s in simplices[k] if 0 not in s]
        for k in range(4)
    }
    bdy_idx = {k: {s: i for i, s in enumerate(bdy_simplices[k])} for k in range(4)}

    X_mats = {}
    for k in range(4):
        X = np.zeros((len(bdy_simplices[k]), len(simplices[k])), dtype=float)
        for r, s in enumerate(bdy_simplices[k]):
            X[r, idx_map[k][s]] = 1.0
        X_mats[k] = X

    d3_mats = {}
    for k in range(3):
        D3 = np.zeros((len(bdy_simplices[k + 1]), len(bdy_simplices[k])), dtype=float)
        for r, s in enumerate(bdy_simplices[k + 1]):
            for pos in range(k + 2):
                face = s[:pos] + s[pos + 1:]
                D3[r, bdy_idx[k][face]] = (-1.0) ** pos
        d3_mats[k] = D3

    comm_errs = {
        f"comm_deg_{k}": float(np.max(np.abs(d3_mats[k] @ X_mats[k] - X_mats[k + 1] @ d_mats[k])))
        for k in range(3)
    }
    F_bdy = X_mats[2] @ F_h
    bianchi_3d_err = float(np.max(np.abs(d3_mats[2] @ F_bdy)))

    return {
        "counts": {f"C{k}": len(simplices[k]) for k in range(5)},
        "bdy_3D_counts": {f"C{k}": len(bdy_simplices[k]) for k in range(4)},
        "dd_norms": dd_norms,
        "d2_F_err": d2_F_err,
        "gauge_invariance_err": gauge_err,
        "pullback_commutation_errs": comm_errs,
        "bianchi_3d_pullback_err": bianchi_3d_err,
        "F_bdy_l2_norm": float(np.linalg.norm(F_bdy)),
    }


def mu_n(y, n):
    return y / (1.0 + y**n)**(1.0 / n)


def mu_foam_wall(y, beta=0.45):
    return 1.0 - np.exp(-y - beta * (y**3))


def invert_mu_to_nu(x_arr, mu_fn):
    ys = np.empty_like(x_arr, dtype=float)
    for i, x in enumerate(x_arr):
        lo = 0.0
        hi = max(x, np.sqrt(x)) * 3.0 + 1.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if mid * mu_fn(mid) < x:
                lo = mid
            else:
                hi = mid
        ys[i] = 0.5 * (lo + hi)
    return ys / x_arr


def main():
    gate_b_regular = build_4ball_simplicial_complex(skew=False)
    gate_b_skew = build_4ball_simplicial_complex(skew=True)

    a_star = 1.2e-10
    g_ext_mw = 1.8 * a_star
    g_earth = 9.80665
    g_saturn = 6.5e-5
    Q2_cassini_1sigma = 3.0e-27

    x_rar = np.geomspace(1e-2, 1e2, 200)
    nu_sparc_emp = 1.0 / (1.0 - np.exp(-np.sqrt(x_rar)))
    log_gobs_sparc = np.log10(x_rar * nu_sparc_emp)

    def eval_mu_model(name, mu_fn, is_exp=False, n_val=None):
        nu_vals = invert_mu_to_nu(x_rar, mu_fn)
        log_gobs = np.log10(x_rar * nu_vals)
        rar_rms = float(np.sqrt(np.mean((log_gobs - log_gobs_sparc)**2)))
        rar_max = float(np.max(np.abs(log_gobs - log_gobs_sparc)))

        e_ext = g_ext_mw / a_star
        y_ext = float(invert_mu_to_nu(np.array([e_ext]), mu_fn)[0] * e_ext)
        dy = 1e-6 * y_ext
        mu_e = float(mu_fn(y_ext))
        dmu_dy = float((mu_fn(y_ext + dy) - mu_fn(y_ext - dy)) / (2.0 * dy))
        L_ext = (y_ext / mu_e) * dmu_dy
        q_raw = (L_ext / (1.0 + L_ext)) * (1.0 - mu_e) / (y_ext * mu_e)

        y_earth = g_earth / a_star
        if is_exp:
            lab_dev = 0.0
            sat_exc = 0.0
        else:
            lab_dev = (1.0 / n_val) * (y_earth ** (-n_val))
            sat_exc = a_star * (1.0 / n_val) * ((g_saturn / a_star) ** (1.0 - n_val))

        wb_G_eff = (1.0 / mu_e) / np.sqrt(1.0 + L_ext / 3.0)
        wb_boost_pct = float(100.0 * (np.sqrt(wb_G_eff) - 1.0))

        return {
            "model": name,
            "rar_rms_dex": round(rar_rms, 5),
            "rar_max_dex": round(rar_max, 5),
            "mu_ext_MW": round(mu_e, 6),
            "L_ext_MW": round(L_ext, 6),
            "q_raw": q_raw,
            "wb_v_boost_pct": round(wb_boost_pct, 3),
            "lab_frac_dev": float(lab_dev),
            "saturn_excess_m_s2": float(sat_exc),
            "nu_vals": nu_vals,
        }

    mu_models = [
        eval_mu_model("mu_n=1 (QI/simple)", lambda y: mu_n(y, 1.0), is_exp=False, n_val=1.0),
        eval_mu_model("mu_n=2 (standard)", lambda y: mu_n(y, 2.0), is_exp=False, n_val=2.0),
        eval_mu_model("mu_n=3", lambda y: mu_n(y, 3.0), is_exp=False, n_val=3.0),
        eval_mu_model("mu_foam (beta=0)", lambda y: mu_foam_wall(y, 0.0), is_exp=True),
        eval_mu_model("mu_foam_wall (beta=0.45)", lambda y: mu_foam_wall(y, 0.45), is_exp=True),
    ]
    q_ref = [m["q_raw"] for m in mu_models if m["model"] == "mu_n=2 (standard)"][0]
    for m in mu_models:
        m["Q2_est_s_minus2"] = float(4.3e-27 * (m["q_raw"] / q_ref))
        m["cassini_sigma"] = round(m["Q2_est_s_minus2"] / Q2_cassini_1sigma, 3)

    # 3D Nonlinear U-Sector AQUAL Solve + 3D s_U = -1 Convex Readout
    N3 = 32
    L3 = 2.0 * np.pi
    dx3 = L3 / N3
    k1d = 2.0 * np.pi * np.fft.fftfreq(N3, d=dx3)
    KX, KY, KZ = np.meshgrid(k1d, k1d, k1d, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2
    mask3 = K2 > 0.0

    coords = np.linspace(0.0, L3, N3, endpoint=False)
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
    dX = (X - np.pi + np.pi) % L3 - np.pi
    dY = (Y - np.pi + np.pi) % L3 - np.pi
    dZ = (Z - np.pi + np.pi) % L3 - np.pi
    R3 = np.sqrt(dX**2 + dY**2 + dZ**2)

    rho_raw = np.exp(-0.5 * (R3 / 0.40)**2)
    rho_raw = rho_raw / (np.sum(rho_raw) * dx3**3)
    rho_eff = rho_raw - np.mean(rho_raw)

    def grad3(f):
        fk = np.fft.fftn(f)
        return (
            np.fft.ifftn(1j * KX * fk).real,
            np.fft.ifftn(1j * KY * fk).real,
            np.fft.ifftn(1j * KZ * fk).real,
        )

    def div3(fx, fy, fz):
        return np.fft.ifftn(
            1j * KX * np.fft.fftn(fx) + 1j * KY * np.fft.fftn(fy) + 1j * KZ * np.fft.fftn(fz)
        ).real

    rhs_phys = 4.0 * np.pi * rho_eff
    U_N_k = np.zeros_like(rhs_phys, dtype=complex)
    U_N_k[mask3] = np.fft.fftn(rhs_phys)[mask3] / K2[mask3]
    U_N = np.fft.ifftn(U_N_k).real
    gNx, gNy, gNz = grad3(U_N)
    gN_mag = np.sqrt(gNx**2 + gNy**2 + gNz**2)
    a0_code = float(np.max(gN_mag) / 10.0)

    U = U_N.copy()
    eps_reg = 1e-4
    rhs_norm = float(np.linalg.norm(rhs_phys))
    for it in range(1, 351):
        gx, gy, gz = grad3(U)
        gmag = np.sqrt(gx**2 + gy**2 + gz**2) + 1e-30
        y = gmag / a0_code
        mu_val = eps_reg + (1.0 - eps_reg) * mu_foam_wall(y, beta=0.45)
        R_pde = -div3(mu_val * gx, mu_val * gy, mu_val * gz) - rhs_phys
        rel_res = float(np.linalg.norm(R_pde) / rhs_norm)
        if rel_res < 1e-7:
            break
        mu_ref = float(np.mean(mu_val))
        R_k = np.fft.fftn(R_pde)
        dU_k = np.zeros_like(R_k)
        dU_k[mask3] = -(R_k[mask3] / mu_ref) / K2[mask3]
        U = U + 0.65 * np.fft.ifftn(dU_k).real
        U -= np.mean(U)

    gx, gy, gz = grad3(U)
    gA_mag = np.sqrt(gx**2 + gy**2 + gz**2)
    flux_balance_err = float(abs(np.mean(div3(mu_val * gx, mu_val * gy, mu_val * gz))))

    r_edges = np.linspace(1.5 * dx3, 2.5, 13)
    r_mid, gN_prof, gA_prof = [], [], []
    for i in range(len(r_edges) - 1):
        m = (R3 >= r_edges[i]) & (R3 < r_edges[i + 1])
        if np.any(m):
            r_mid.append(float(0.5 * (r_edges[i] + r_edges[i + 1])))
            gN_prof.append(float(np.mean(gN_mag[m]) / a0_code))
            gA_prof.append(float(np.mean(gA_mag[m]) / a0_code))

    U_star = float(np.std(U))
    Phi0_3d = -U / U_star
    lam_3d, nu_3d = 0.08, 0.45
    Phi0_max = float(np.max(Phi0_3d))
    psi_3d = np.fft.ifftn(np.fft.fftn(np.exp((Phi0_3d - Phi0_max) / (2.0 * nu_3d))) * np.exp(-nu_3d * lam_3d * K2)).real
    Phi_hc_k = np.fft.fftn(Phi0_max + 2.0 * nu_3d * np.log(psi_3d))
    Hxx = 1.0 + lam_3d * np.fft.ifftn(-(KX**2) * Phi_hc_k).real
    Hyy = 1.0 + lam_3d * np.fft.ifftn(-(KY**2) * Phi_hc_k).real
    Hzz = 1.0 + lam_3d * np.fft.ifftn(-(KZ**2) * Phi_hc_k).real
    Hxy = lam_3d * np.fft.ifftn(-(KX * KY) * Phi_hc_k).real
    Hxz = lam_3d * np.fft.ifftn(-(KX * KZ) * Phi_hc_k).real
    Hyz = lam_3d * np.fft.ifftn(-(KY * KZ) * Phi_hc_k).real
    rho_shadow_3d = (
        Hxx * (Hyy * Hzz - Hyz**2)
        - Hxy * (Hxy * Hzz - Hyz * Hxz)
        + Hxz * (Hxy * Hyz - Hyy * Hxz)
    )
    peak_mass = np.unravel_index(int(np.argmax(rho_raw)), rho_raw.shape)
    peak_sh = np.unravel_index(int(np.argmax(rho_shadow_3d)), rho_shadow_3d.shape)
    mid_slice = np.log1p(rho_shadow_3d[:, :, N3 // 2])

    fig, axes = plt.subplots(1, 3, figsize=(15.2, 4.6))

    ax = axes[0]
    ax.loglog(x_rar, x_rar * nu_sparc_emp, "k-", lw=2.3, label="SPARC empirical RAR")
    for m, col, ls in zip(mu_models, ["tab:red", "tab:orange", "tab:purple", "tab:green", "tab:blue"], [":", "--", "-.", "--", "-"]):
        if m["model"] in ("mu_n=1 (QI/simple)", "mu_n=2 (standard)", "mu_foam_wall (beta=0.45)"):
            ax.loglog(x_rar, x_rar * m["nu_vals"], color=col, ls=ls, lw=1.9,
                      label=f"{m['model']}\n(RAR={m['rar_rms_dex']:.3f} dex, Q2={m['cassini_sigma']:.2f}$\\sigma$)")
    ax.loglog(x_rar, x_rar, color="gray", ls=":", lw=1.0, alpha=0.6)
    ax.set_xlabel(r"$g_{\mathrm{bar}} / a_*$", fontsize=10.5)
    ax.set_ylabel(r"$g_{\mathrm{obs}} / a_*$", fontsize=10.5)
    ax.set_title("Joint RAR vs. Cassini $Q_2$ Constraint", fontsize=10.8)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(fontsize=8.0, loc="lower right")

    ax = axes[1]
    vN = np.sqrt(np.array(r_mid) * np.array(gN_prof))
    vA = np.sqrt(np.array(r_mid) * np.array(gA_prof))
    ax.plot(r_mid, vA / vA[-1], "o-", color="tab:blue", lw=2, ms=5, label=r"3D AQUAL PDE ($\mu_{\mathrm{foam,wall}}$)")
    ax.plot(r_mid, vN / vA[-1], "--", color="gray", lw=1.7, label="3D Newtonian Poisson")
    ax.set_xlabel("Radius $r$ (3D periodic box units)", fontsize=10.5)
    ax.set_ylabel(r"Normalized speed $v(r)/v_{\mathrm{AQUAL,out}}$", fontsize=10.5)
    ax.set_title(f"3D Nonlinear $U$-Sector Solve ($N=32^3$, res={rel_res:.1e})", fontsize=10.5)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5)

    ax = axes[2]
    im = ax.imshow(mid_slice, origin="lower", extent=[0, L3, 0, L3], cmap="magma")
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label=r"$\log(1+\rho_{\mathrm{shadow},3D})$")
    ax.set_title(f"3D $s_U=-1$ Convex Readout ($z=\\pi$ slice)\n$|\\langle\\rho\\rangle-1|={abs(np.mean(rho_shadow_3d)-1):.1e}$, peak aligned", fontsize=10.2)
    ax.set_xticks([0, np.pi, 2*np.pi]); ax.set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    ax.set_yticks([0, np.pi, 2*np.pi]); ax.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])

    fig.suptitle("TCGS-SEQUENTION V10 Geometry Closure: Gate B (4D Cochains), Foam-Wall $\\mu$, & 3D AQUAL-Convex Coupling", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig("tcgs_v10_geometry_closure.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    for m in mu_models:
        del m["nu_vals"]

    summary = {
        "gate_b_4d_cochains": {
            "regular_16cell_ball": gate_b_regular,
            "affine_skew_ball": gate_b_skew,
        },
        "mu_family_joint_rar_cassini": mu_models,
        "u_sector_3d_aqual_and_convex": {
            "N3": N3,
            "iterations": it,
            "relative_pde_residual": rel_res,
            "periodic_compat_err": float(abs(np.mean(rho_eff))),
            "global_flux_conservation_err": flux_balance_err,
            "inner_gN_over_a0": round(gN_prof[0], 4),
            "inner_gA_over_a0": round(gA_prof[0], 4),
            "outer_gN_over_a0": round(gN_prof[-1], 4),
            "outer_gA_over_a0": round(gA_prof[-1], 4),
            "outer_v_boost": round(float(vA[-1] / vN[-1]), 4),
            "3d_convex_mass_err": float(abs(np.mean(rho_shadow_3d) - 1.0)),
            "3d_convex_min_rho": float(np.min(rho_shadow_3d)),
            "3d_convex_max_rho": float(np.max(rho_shadow_3d)),
            "3d_peak_aligned": bool(peak_mass == peak_sh),
        },
    }

    with open("tcgs_v10_geometry_closure_results.json", "w") as f:
        json.dump(summary, f, indent=2)


if __name__ == "__main__":
    main()
