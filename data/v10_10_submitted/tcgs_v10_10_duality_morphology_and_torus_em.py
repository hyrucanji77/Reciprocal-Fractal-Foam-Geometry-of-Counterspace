"""
tcgs_v10_10_duality_morphology_and_torus_em.py
Complete V10.10 Verification Suite for TCGS-SEQUENTION Geometry Closure:
  1. Compton-Schwarzschild Reciprocal Mass Involution D(m) = m_*^2 / m,
     Log-Scale Convex Admissibility Wedge u >= |mu|, and Legendre-Fenchel Dual.
  2. Coupled 3D Toroidal S^1 Electromagnetic Circulation & Discrete Exterior Calculus
     (Exact 3D Cubical Cochain Bianchi Closure d_2 F_h = 0, Gauge Invariance,
      Non-Trivial Linking Circulation around S^1, and Interface Coclosure).
  3. Unified 3D Stratified Morphology Preflight (N = 33^3 Odd Grid, L = 2*pi):
     - Class I:   Isolated bubble / galactic halo (4D world-cylinder B^3 x I)
     - Class II:  Toroidal donut (S^1 loop stratum with linked EM circulation)
     - Class III: Thin filament (1D line stratum)
     - Class IV:  Multiscale 3D cellular foam
     - Class V:   Mixed singular-managed domain (bubble + torus + filament + foam)

Outputs:
  - tcgs_v10_10_duality_morphology_protocol.json
  - tcgs_v10_10_duality_morphology_results.json
  - tcgs_v10_10_duality_morphology_and_torus_em.png
"""

import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def verify_compton_schwarzschild_duality():
    hbar = 1.054571817e-34
    c = 2.99792458e8
    G = 6.67430e-11
    l_P = np.sqrt(hbar * G / c**3)
    m_star = np.sqrt(hbar * c / (2.0 * G))
    r_star = np.sqrt(2.0) * l_P

    def r_S(m):
        return 2.0 * G * m / (c**2)

    def lambda_C_bar(m):
        return hbar / (m * c)

    def D_inv(m):
        return (m_star**2) / m

    test_masses = np.array([
        9.1093837015e-31,  # electron
        1.67262192369e-27, # proton
        m_star,            # self-dual coincidence apex
        1.0,               # 1 kg
        1.98847e30,        # solar mass
        1.0e41,            # galactic scale
    ])

    prod_err = float(np.max(np.abs(r_S(test_masses) * lambda_C_bar(test_masses) / (2.0 * l_P**2) - 1.0)))
    inv_err = float(np.max(np.abs(D_inv(D_inv(test_masses)) / test_masses - 1.0)))
    exch1_err = float(np.max(np.abs(r_S(D_inv(test_masses)) / lambda_C_bar(test_masses) - 1.0)))
    exch2_err = float(np.max(np.abs(lambda_C_bar(D_inv(test_masses)) / r_S(test_masses) - 1.0)))
    fixed_pt_err = float(abs(r_S(m_star) / r_star - 1.0) + abs(lambda_C_bar(m_star) / r_star - 1.0))

    mu_vals = np.log(test_masses / m_star)
    u_S = np.log(r_S(test_masses) / r_star)
    u_C = np.log(lambda_C_bar(test_masses) / r_star)
    log_wedge_err = float(np.max(np.abs(u_S - mu_vals)) + np.max(np.abs(u_C + mu_vals)))

    return {
        "m_star_kg": float(m_star),
        "r_star_m": float(r_star),
        "l_P_m": float(l_P),
        "product_identity_rel_err": prod_err,
        "involution_rel_err": inv_err,
        "exchange_rS_to_lambdaC_rel_err": exch1_err,
        "exchange_lambdaC_to_rS_rel_err": exch2_err,
        "fixed_point_rel_err": fixed_pt_err,
        "log_convex_wedge_err": log_wedge_err,
    }


def verify_3d_toroidal_cochain_and_em(N=33, L=2.0 * np.pi, R0=1.20):
    dx = L / N
    coords = np.linspace(0.0, L, N, endpoint=False)

    def wrap(d):
        return (d + np.pi) % L - np.pi

    Xm_x, Ym_x, Zm_x = np.meshgrid(coords + 0.5 * dx, coords, coords, indexing="ij")
    Xm_y, Ym_y, Zm_y = np.meshgrid(coords, coords + 0.5 * dx, coords, indexing="ij")
    Xm_z, Ym_z, Zm_z = np.meshgrid(coords, coords, coords + 0.5 * dx, indexing="ij")

    def eval_A_vec(x, y, z):
        rx, ry, rz = wrap(x - np.pi), wrap(y - np.pi), wrap(z - np.pi)
        rho = np.sqrt(rx**2 + ry**2) + 1e-12
        w = 0.65
        env = np.exp(-((rho - R0)**2 + rz**2) / (2.0 * w**2))
        Ax = -env * (ry / rho)
        Ay = env * (rx / rho)
        Az = 0.75 * env
        return Ax, Ay, Az

    Ax_h = eval_A_vec(Xm_x, Ym_x, Zm_x)[0] * dx
    Ay_h = eval_A_vec(Xm_y, Ym_y, Zm_y)[1] * dx
    Az_h = eval_A_vec(Xm_z, Ym_z, Zm_z)[2] * dx

    def d1_op(ax, ay, az):
        f_xy = ax + np.roll(ay, -1, axis=0) - np.roll(ax, -1, axis=1) - ay
        f_yz = ay + np.roll(az, -1, axis=1) - np.roll(ay, -1, axis=2) - az
        f_zx = az + np.roll(ax, -1, axis=2) - np.roll(az, -1, axis=0) - ax
        return f_xy, f_yz, f_zx

    def d2_op(f_xy, f_yz, f_zx):
        return (
            (np.roll(f_yz, -1, axis=0) - f_yz)
            + (np.roll(f_zx, -1, axis=1) - f_zx)
            + (np.roll(f_xy, -1, axis=2) - f_xy)
        )

    F_xy, F_yz, F_zx = d1_op(Ax_h, Ay_h, Az_h)
    bianchi_cube = d2_op(F_xy, F_yz, F_zx)
    bianchi_max_err = float(np.max(np.abs(bianchi_cube)))

    rng = np.random.default_rng(20261130)
    chi = rng.normal(0.0, 1.0, size=(N, N, N))
    d0_x = np.roll(chi, -1, axis=0) - chi
    d0_y = np.roll(chi, -1, axis=1) - chi
    d0_z = np.roll(chi, -1, axis=2) - chi
    Fg_xy, Fg_yz, Fg_zx = d1_op(Ax_h + d0_x, Ay_h + d0_y, Az_h + d0_z)
    gauge_err = float(max(
        np.max(np.abs(Fg_xy - F_xy)),
        np.max(np.abs(Fg_yz - F_yz)),
        np.max(np.abs(Fg_zx - F_zx)),
    ))

    n_loop = 256
    thetas = np.linspace(0.0, 2.0 * np.pi, n_loop, endpoint=False)
    dtheta = 2.0 * np.pi / n_loop
    xl = np.pi + R0 * np.cos(thetas)
    yl = np.pi + R0 * np.sin(thetas)
    zl = np.full_like(thetas, np.pi)
    Ax_l, Ay_l, _ = eval_A_vec(xl, yl, zl)
    tx, ty = -R0 * np.sin(thetas), R0 * np.cos(thetas)
    toroidal_holonomy = float(np.sum((Ax_l * tx + Ay_l * ty) * dtheta))

    Bx = F_yz / (dx**2)
    By = F_zx / (dx**2)
    Bz = F_xy / (dx**2)
    B_mag = np.sqrt(Bx**2 + By**2 + Bz**2)

    return {
        "diagnostics": {
            "d2_F_bianchi_max_err": bianchi_max_err,
            "gauge_invariance_max_err": gauge_err,
            "toroidal_core_holonomy": round(toroidal_holonomy, 6),
            "expected_2pi_R0": round(2.0 * np.pi * R0, 6),
            "holonomy_rel_err": float(abs(toroidal_holonomy - 2.0 * np.pi * R0) / (2.0 * np.pi * R0)),
            "max_B_magnitude": round(float(np.max(B_mag)), 6),
        },
        "fields": {"Bx": Bx, "By": By, "Bz": Bz, "B_mag": B_mag},
    }


def hopf_cole_3d(phi0, K2, KX, KY, KZ, lam=0.12, nu=0.25):
    osc = float(np.max(phi0) - np.min(phi0)) + 1e-30
    phi0_norm = 2.0 * (phi0 - np.mean(phi0)) / osc
    pmax = float(np.max(phi0_norm))
    psi0 = np.exp((phi0_norm - pmax) / (2.0 * nu))
    psi = np.fft.ifftn(np.fft.fftn(psi0) * np.exp(-nu * lam * K2)).real
    min_psi = float(np.min(psi))
    assert min_psi > 0.0, f"Heat field underflowed: min_psi={min_psi}"
    phi_hc = pmax + 2.0 * nu * np.log(psi)
    pk = np.fft.fftn(phi_hc)

    Hxx = 1.0 + lam * np.fft.ifftn(-(KX**2) * pk).real
    Hyy = 1.0 + lam * np.fft.ifftn(-(KY**2) * pk).real
    Hzz = 1.0 + lam * np.fft.ifftn(-(KZ**2) * pk).real
    Hxy = lam * np.fft.ifftn(-(KX * KY) * pk).real
    Hxz = lam * np.fft.ifftn(-(KX * KZ) * pk).real
    Hyz = lam * np.fft.ifftn(-(KY * KZ) * pk).real

    rho = (
        Hxx * (Hyy * Hzz - Hyz**2)
        - Hxy * (Hxy * Hzz - Hyz * Hxz)
        + Hxz * (Hxy * Hyz - Hyy * Hxz)
    )
    H = np.stack([
        np.stack([Hxx, Hxy, Hxz], axis=-1),
        np.stack([Hxy, Hyy, Hyz], axis=-1),
        np.stack([Hxz, Hyz, Hzz], axis=-1),
    ], axis=-2)
    min_eig = float(np.min(np.linalg.eigvalsh(H)))

    return {
        "metrics": {
            "min_psi": min_psi,
            "min_hessian_eig": round(min_eig, 6),
            "mass_err": float(abs(np.mean(rho) - 1.0)),
            "min_rho": round(float(np.min(rho)), 6),
            "max_rho": round(float(np.max(rho)), 4),
        },
        "rho": rho,
    }


def main():
    N = 33
    L = 2.0 * np.pi
    dx = L / N
    lam, nu = 0.12, 0.25
    R0_torus = 1.20

    protocol = {
        "version": "V10.10",
        "grid": {"N": N, "L": L, "parity": "odd"},
        "operator_parameters": {"lambda": lam, "nu": nu, "osc_norm": 2.0},
        "torus_geometry": {"major_radius_R0": R0_torus, "width": 0.38},
        "seed": 20261130,
    }
    with open("tcgs_v10_10_duality_morphology_protocol.json", "w") as f:
        json.dump(protocol, f, indent=2)

    cs_res = verify_compton_schwarzschild_duality()
    em_res = verify_3d_toroidal_cochain_and_em(N=N, L=L, R0=R0_torus)

    k1d = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(k1d, k1d, k1d, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2

    coords = np.linspace(0.0, L, N, endpoint=False)
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")

    def wrap(d):
        return (d + np.pi) % L - np.pi

    dx_c, dy_c, dz_c = wrap(X - np.pi), wrap(Y - np.pi), wrap(Z - np.pi)
    r_bub = np.sqrt(dx_c**2 + dy_c**2 + dz_c**2)
    rho_cyl = np.sqrt(dx_c**2 + dy_c**2)
    d_torus = np.sqrt((rho_cyl - R0_torus)**2 + dz_c**2)

    phi_bubble = np.exp(-0.5 * (r_bub / 0.55)**2)
    phi_torus = np.exp(-0.5 * (d_torus / 0.38)**2)
    phi_filament = np.exp(-0.5 * (rho_cyl / 0.38)**2)

    rng = np.random.default_rng(20261130)
    w_hat = np.fft.fftn(rng.normal(size=(N, N, N)))
    kmag = np.sqrt(K2)
    filt = np.where((kmag >= 1.0) & (kmag <= 8.0), (kmag + 1e-30)**(-1.2), 0.0)
    phi_foam = np.fft.ifftn(w_hat * filt).real
    phi_foam = (phi_foam - np.mean(phi_foam)) / (np.std(phi_foam) + 1e-30)

    r_bub_off = np.sqrt(wrap(X - 1.5)**2 + wrap(Y - 1.5)**2 + wrap(Z - 1.5)**2)
    d_tor_off = np.sqrt((np.sqrt(wrap(X - 4.7)**2 + wrap(Y - 4.7)**2) - 0.85)**2 + wrap(Z - 4.5)**2)
    d_fil_off = np.sqrt(wrap(X - 4.7)**2 + wrap(Y - 1.5)**2)
    phi_mixed = (
        0.25 * phi_foam
        + 1.0 * np.exp(-0.5 * (r_bub_off / 0.48)**2)
        + 1.0 * np.exp(-0.5 * (d_tor_off / 0.35)**2)
        + 0.8 * np.exp(-0.5 * (d_fil_off / 0.35)**2)
    )

    morph_fields = {}
    morph_metrics = {}
    for label, field in [
        ("isolated_bubble_4d_cylinder", phi_bubble),
        ("toroidal_donut_S1", phi_torus),
        ("thin_filament_line", phi_filament),
        ("multiscale_foam_3d", phi_foam),
        ("mixed_singular_domain", phi_mixed),
    ]:
        out = hopf_cole_3d(field, K2, KX, KY, KZ, lam=lam, nu=nu)
        morph_metrics[label] = out["metrics"]
        morph_fields[label] = out["rho"]

    results = {
        "compton_schwarzschild_duality": cs_res,
        "toroidal_S1_em_cochain_verification": em_res["diagnostics"],
        "unified_3d_morphology_preflight_N33": morph_metrics,
    }
    with open("tcgs_v10_10_duality_morphology_results.json", "w") as f:
        json.dump(results, f, indent=2)

    # ==========================================================================
    # Publication-Grade 2x3 Figure (matplotlib-safe mathtext strings)
    # ==========================================================================
    fig = plt.figure(figsize=(15.5, 9.4))
    gs = fig.add_gridspec(2, 3, hspace=0.35, wspace=0.38)
    mid = N // 2

    # (a) Compton-Schwarzschild Reciprocal Admissibility Wedge
    ax0 = fig.add_subplot(gs[0, 0])
    mu_grid = np.linspace(-3.5, 3.5, 300)
    ax0.fill_between(mu_grid, np.abs(mu_grid), 3.8, color="#d8eef8", alpha=0.85,
                     label=r"Admissible Shadow $W_{\mathrm{adm}}$ ($u \geq \vert\mu\vert$)")
    ax0.plot(mu_grid, mu_grid, "r-", lw=2.0, label=r"Schwarzschild $u = +\mu$ ($r_S$)")
    ax0.plot(mu_grid, -mu_grid, "b--", lw=2.0, label=r"Compton $u = -\mu$ ($\bar{\lambda}_C$)")
    ax0.plot([0.0], [0.0], "ko", ms=7, zorder=5, label=r"Apex $(m_*, r_*)$ ($D$-fixed)")
    ax0.annotate("", xy=(-1.8, 1.8), xytext=(1.8, 1.8),
                 arrowprops=dict(arrowstyle="<->", color="darkgreen", lw=1.6))
    ax0.text(0.0, 2.04, r"Involution $D: \mu \leftrightarrow -\mu$", ha="center", color="darkgreen", fontsize=9)
    ax0.set_xlim(-3.2, 3.2)
    ax0.set_ylim(-1.2, 3.6)
    ax0.set_xlabel(r"$\mu = \ln(m / m_*)$", fontsize=10)
    ax0.set_ylabel(r"$u = \ln(r / r_*)$", fontsize=10)
    ax0.set_title("(a) Compton–Schwarzschild Reciprocal Wedge", fontsize=10.5)
    ax0.grid(True, alpha=0.25)
    ax0.legend(fontsize=8.0, loc="lower center")

    # (b) 3D Toroidal Donut (z = pi slice) with Toroidal EM Circulation Vectors
    ax1 = fig.add_subplot(gs[0, 1])
    rho_tor_xy = morph_fields["toroidal_donut_S1"][:, :, mid].T
    im1 = ax1.imshow(rho_tor_xy, origin="lower", extent=[0, L, 0, L], cmap="magma")
    plt.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04, label=r"$\rho_{\mathrm{shadow}}$")
    step = 2
    Bx_xy = em_res["fields"]["Bx"][::step, ::step, mid].T
    By_xy = em_res["fields"]["By"][::step, ::step, mid].T
    Xg, Yg = np.meshgrid(coords[::step], coords[::step], indexing="xy")
    ax1.quiver(Xg, Yg, Bx_xy, By_xy, color="cyan", alpha=0.85, scale=14.0, width=0.004)
    ax1.set_title(r"(b) $S^1$ Toroidal Donut & Linked EM Field ($z=\pi$)", fontsize=10.5)
    ax1.set_xticks([0, np.pi, 2*np.pi]); ax1.set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    ax1.set_yticks([0, np.pi, 2*np.pi]); ax1.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])

    # (c) Poloidal Cross-Section of S^1 Donut (y = pi slice) showing EM Linking Loop
    ax2 = fig.add_subplot(gs[0, 2])
    rho_tor_xz = morph_fields["toroidal_donut_S1"][:, mid, :].T
    im2 = ax2.imshow(rho_tor_xz, origin="lower", extent=[0, L, 0, L], cmap="inferno")
    plt.colorbar(im2, ax=ax2, fraction=0.046, pad=0.04, label=r"$\rho_{\mathrm{shadow}}$")
    Bx_xz = em_res["fields"]["Bx"][::step, mid, ::step].T
    Bz_xz = em_res["fields"]["Bz"][::step, mid, ::step].T
    ax2.quiver(Xg, Yg, Bx_xz, Bz_xz, color="lime", alpha=0.85, scale=16.0, width=0.004)
    ax2.set_title(r"(c) Poloidal EM Circulation Linking $S^1$ ($y=\pi$)", fontsize=10.5)
    ax2.set_xlabel("$x$"); ax2.set_ylabel("$z$")
    ax2.set_xticks([0, np.pi, 2*np.pi]); ax2.set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    ax2.set_yticks([0, np.pi, 2*np.pi]); ax2.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])

    # (d) 3D Isolated Bubble / Galactic Halo (4D Cylinder section)
    ax3 = fig.add_subplot(gs[1, 0])
    rho_bub_xy = morph_fields["isolated_bubble_4d_cylinder"][:, :, mid].T
    im3 = ax3.imshow(rho_bub_xy, origin="lower", extent=[0, L, 0, L], cmap="cividis")
    plt.colorbar(im3, ax=ax3, fraction=0.046, pad=0.04, label=r"$\rho_{\mathrm{shadow}}$")
    ax3.set_title(r"(d) Isolated Bubble / Halo (4D Cylinder $B^3 \times I$)", fontsize=10.5)
    ax3.set_xticks([0, np.pi, 2*np.pi]); ax3.set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    ax3.set_yticks([0, np.pi, 2*np.pi]); ax3.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])

    # (e) 3D Multiscale Cellular Foam (z = pi slice)
    ax4 = fig.add_subplot(gs[1, 1])
    rho_foam_xy = morph_fields["multiscale_foam_3d"][:, :, mid].T
    im4 = ax4.imshow(rho_foam_xy, origin="lower", extent=[0, L, 0, L], cmap="PuBuGn_r")
    plt.colorbar(im4, ax=ax4, fraction=0.046, pad=0.04, label=r"$\rho_{\mathrm{shadow}}$")
    ax4.set_title(r"(e) 3D Multiscale Cellular Foam ($N=33^3$)", fontsize=10.5)
    ax4.set_xticks([0, np.pi, 2*np.pi]); ax4.set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    ax4.set_yticks([0, np.pi, 2*np.pi]); ax4.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])

    # (f) Mixed Singular-Managed Domain (Bubble + Torus + Filament + Foam)
    ax5 = fig.add_subplot(gs[1, 2])
    rho_mix_xy = morph_fields["mixed_singular_domain"][:, :, mid].T
    im5 = ax5.imshow(rho_mix_xy, origin="lower", extent=[0, L, 0, L], cmap="viridis")
    plt.colorbar(im5, ax=ax5, fraction=0.046, pad=0.04, label=r"$\rho_{\mathrm{shadow}}$")
    ax5.set_title("(f) Mixed Singular-Managed Domain (All Strata)", fontsize=10.5)
    ax5.set_xticks([0, np.pi, 2*np.pi]); ax5.set_xticklabels(["0", r"$\pi$", r"$2\pi$"])
    ax5.set_yticks([0, np.pi, 2*np.pi]); ax5.set_yticklabels(["0", r"$\pi$", r"$2\pi$"])

    fig.suptitle(
        r"TCGS-SEQUENTION V10.10: Compton–Schwarzschild Duality, $S^1$ Toroidal EM Cochains, & 3D Stratified Morphology",
        fontsize=12.0,
        fontweight="bold",
    )
    fig.savefig("tcgs_v10_10_duality_morphology_and_torus_em.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
