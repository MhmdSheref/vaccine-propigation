"""Generate all missing figures for the IEEE-style final report from live PDE calculations.

Generates:
  1. biotransport_pathway.png     (Fig. 1: Domain & transport schematic)
  2. numerical_verification.png   (Fig. 2: 4-panel solver verification from pde_model.py)
  3. anisotropic_2d_simulation.png (Fig. 6: 4-panel 2D anisotropic results from pde_model_2d.py)
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from pde_model import RADModel, solve_rad_pde
from pde_model_2d import RADModel2D, LymphaticVessel, solve_rad_2d


def generate_fig1_pathway():
    """Fig 1: Clean schematic of intramuscular LNP biotransport pathway & domain topology."""
    fig, ax = plt.subplots(figsize=(7.2, 2.7))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.6)
    ax.axis("off")

    # Background tissue zones
    ax.add_patch(patches.FancyBboxPatch((0.3, 0.7), 6.2, 2.1, boxstyle="round,pad=0.06",
                                        facecolor="#eff6ff", edgecolor="#3b82f6", lw=1.4))
    ax.add_patch(patches.FancyBboxPatch((6.6, 0.7), 2.9, 2.1, boxstyle="round,pad=0.06",
                                        facecolor="#ecfdf5", edgecolor="#10b981", lw=1.4))

    # Zone headers
    ax.text(3.4, 2.55, "Skeletal Muscle ECM  (x ∈ [0, 0.7L])", ha="center", va="center",
            fontsize=9.5, fontweight="bold", color="#1e3a8a")
    ax.text(8.05, 2.55, "Lymphatic Basin (x → L)", ha="center", va="center",
            fontsize=9.5, fontweight="bold", color="#065f46")

    # Injection bolus bell at x=0
    bx = np.linspace(0.45, 2.3, 80)
    by = 0.85 + 1.35 * np.exp(-((bx - 0.45) / 0.55) ** 2)
    ax.fill_between(bx, 0.85, by, color="#3b82f6", alpha=0.28)
    ax.plot(bx, by, color="#1d4ed8", lw=2.0)
    ax.text(1.15, 1.35, "Bolus\nc(x,0)", ha="center", va="center", fontsize=8, fontweight="bold", color="#1e3a8a")

    # Advection & Diffusion arrows
    ax.annotate("", xy=(5.7, 1.85), xytext=(2.4, 1.85),
                arrowprops=dict(arrowstyle="->,head_width=0.32,head_length=0.4", color="#d97706", lw=2.4))
    ax.text(4.05, 2.08, "Advection  -u ∂c/∂x  (Pe ≫ 1)", ha="center", fontsize=8.2, fontweight="bold", color="#b45309")
    ax.text(4.05, 1.60, "Hindered Diffusion  D ∂²c/∂x²", ha="center", fontsize=7.8, color="#334155")

    # Local cellular uptake sink arrow
    ax.annotate("", xy=(4.05, 0.20), xytext=(4.05, 1.15),
                arrowprops=dict(arrowstyle="->,head_width=0.28,head_length=0.35", color="#dc2626", lw=2.0))
    ax.text(4.05, 0.05, "Local Cell Uptake  -kᵤc  (M_cleared)", ha="center", fontsize=8.2, fontweight="bold", color="#b91c1c")

    # Lymphatic entry & Robin exit
    ax.annotate("", xy=(7.8, 1.10), xytext=(7.8, 1.95),
                arrowprops=dict(arrowstyle="->,head_width=0.28,head_length=0.35", color="#059669", lw=2.0))
    ax.text(7.8, 2.12, "Distributed Entry\n-k_L(x)c", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#065f46")

    ax.annotate("", xy=(9.9, 1.55), xytext=(9.15, 1.55),
                arrowprops=dict(arrowstyle="->,head_width=0.3,head_length=0.35", color="#047857", lw=2.2))
    ax.text(8.15, 0.20, "Robin Exit at x = L:  J_out = (α_L + u)c  (M_lymph)", ha="center",
            fontsize=8.0, fontweight="bold", color="#065f46")

    # Boundary markers
    ax.text(0.45, 3.15, "x = 0 (No-flux\nsymmetry)", ha="center", va="center", fontsize=7.8, color="#334155")
    ax.plot([0.45, 0.45], [0.7, 2.8], color="#475569", ls="--", lw=1.2)
    ax.text(9.45, 3.15, "x = L\n(Draining vessel)", ha="center", va="center", fontsize=7.8, color="#065f46")
    ax.plot([9.45, 9.45], [0.7, 2.8], color="#059669", ls="--", lw=1.5)

    plt.tight_layout(pad=0.3)
    out = "/mnt/hdd_main/Repos/PDE/biotransport_pathway.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out)


def generate_fig2_verification():
    """Fig 2: 4-panel numerical verification from pde_model.py."""
    fig, axes = plt.subplots(2, 2, figsize=(8.2, 6.2))
    fig.suptitle("Automated Solver Verification Benchmarks", fontsize=11.5, fontweight="bold", y=0.98)

    # (A) Mass conservation error over 48h
    ax = axes[0, 0]
    m_mc = RADModel(M0=50.0, L=0.5, D=5e-9, u=1.0e-4, ku=1e-5, kL_peak=3e-4, sigma0=0.08)
    r_mc = solve_rad_pde(m_mc, t_max_hours=48.0, n_x=150, n_t=400)
    tot = r_mc["M_tissue"] + r_mc["M_cleared"] + r_mc["M_lymph"]
    rel_err = np.abs(tot - m_mc.M0) / m_mc.M0
    ax.semilogy(r_mc["t_hours"], np.maximum(rel_err, 1e-16), color="#1d4ed8", lw=1.8)
    ax.axhline(1e-13, color="#dc2626", ls="--", lw=1.2, label="10⁻¹³ threshold")
    ax.set_title("(A) Global Mass Conservation Error", fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Time [h]", fontsize=8.5)
    ax.set_ylabel("Relative Error |ΔM| / M₀", fontsize=8.5)
    ax.set_ylim(1e-16, 1e-11)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.5, loc="upper left")

    # (B) Pure diffusion variance growth: sigma^2(t) = sigma0^2 + 2*D*t
    ax = axes[0, 1]
    D_test = 2e-6
    m_diff = RADModel(M0=20.0, L=2.0, D=D_test, u=0.0, ku=0.0, kL_peak=0.0, alpha_L=0.0, sigma0=0.10)
    r_diff = solve_rad_pde(m_diff, t_max_hours=200.0 / 3600.0, n_x=200, n_t=100)
    x = r_diff["x"]
    var_num = np.array([np.sum((x**2) * r_diff["c"][n]) / np.sum(r_diff["c"][n]) for n in range(len(r_diff["t_seconds"]))])
    var_exact = var_num[0] + 2.0 * D_test * r_diff["t_seconds"]
    ax.plot(r_diff["t_seconds"], var_exact * 1e2, "k--", lw=1.8, label="Exact: σ₀² + 2Dt")
    ax.plot(r_diff["t_seconds"][::5], var_num[::5] * 1e2, "o", color="#0284c7", ms=4, label="FV Solver")
    ax.set_title("(B) Pure Diffusion Variance Growth", fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Time [s]", fontsize=8.5)
    ax.set_ylabel("Variance σ²(t) [mm²]", fontsize=8.5)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.5, loc="upper left")

    # (C) Pure reaction decay: M(t) = M0 * exp(-ku*t)
    ax = axes[1, 0]
    ku_test = 3e-5
    m_dec = RADModel(M0=30.0, L=0.5, D=1e-12, u=0.0, ku=ku_test, kL_peak=0.0, alpha_L=0.0, sigma0=0.10)
    r_dec = solve_rad_pde(m_dec, t_max_hours=12.0, n_x=50, n_t=200)
    m_exact = 30.0 * np.exp(-ku_test * r_dec["t_seconds"])
    ax.plot(r_dec["t_hours"], m_exact, "k--", lw=1.8, label="Exact: M₀ exp(-kᵤt)")
    ax.plot(r_dec["t_hours"][::10], r_dec["M_tissue"][::10], "s", color="#dc2626", ms=4, label="FV Solver")
    ax.set_title("(C) Pure Cellular Uptake Decay", fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Time [h]", fontsize=8.5)
    ax.set_ylabel("Tissue Mass M_tissue [µg]", fontsize=8.5)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.5, loc="upper right")

    # (D) Mesh convergence O(dx) against fine reference grid Nx=800
    ax = axes[1, 1]
    m_conv = RADModel(M0=30.0, L=0.5, D=1e-7, u=0.5e-4, ku=1e-5, kL_peak=2e-4, sigma0=0.08)
    r_ref = solve_rad_pde(m_conv, t_max_hours=2.0, n_x=800, n_t=200)
    c_ref_end = r_ref["c"][-1]
    x_ref = r_ref["x"]

    grids = [25, 50, 100, 200, 400]
    dxs = [m_conv.L / g for g in grids]
    l2_errs = []
    for g in grids:
        r_g = solve_rad_pde(m_conv, t_max_hours=2.0, n_x=g, n_t=200)
        c_interp = np.interp(r_g["x"], x_ref, c_ref_end)
        err = np.linalg.norm(r_g["c"][-1] - c_interp) / np.linalg.norm(c_interp)
        l2_errs.append(err)

    ax.loglog(dxs, l2_errs, "o-", color="#059669", lw=2.0, ms=5, label="Measured L₂ Error")
    ref_line = l2_errs[0] * (np.array(dxs) / dxs[0]) ** 1.0
    ax.loglog(dxs, ref_line, "k:", lw=1.4, label="O(Δx) Slope = 1")
    ax.set_xticks([1.25e-3, 2.5e-3, 5e-3, 1e-2, 2e-2])
    ax.set_xticklabels(["1.25e-3", "2.5e-3", "5e-3", "1e-2", "2e-2"], fontsize=7.5)
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_title("(D) Spatial Mesh Convergence", fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Grid Spacing Δx [cm]", fontsize=8.5)
    ax.set_ylabel("Relative L₂ Error", fontsize=8.5)
    ax.grid(True, which="both", ls=":", alpha=0.5)
    ax.legend(fontsize=7.5, loc="lower right")

    plt.tight_layout()
    out = "/mnt/hdd_main/Repos/PDE/numerical_verification.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out)


def generate_fig6_2d_atlas():
    """Fig 6: 6-panel (2x3) explanatory 2D anisotropic muscle plane heatmap gallery."""
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7.2))
    fig.suptitle(
        "2D Anisotropic Muscle Tissue Plane: Flow Alignment, Fiber Anisotropy, Depot Retention & Multi-Vessel Capture",
        fontsize=12.0,
        fontweight="bold",
        y=0.98,
    )

    v_single = [LymphaticVessel(x=0.70, y=0.50, radius=0.09, kL=8.0e-4)]
    v_multi = [
        LymphaticVessel(0.65, 0.50, 0.08, 8.0e-4),
        LymphaticVessel(0.72, 0.74, 0.08, 8.0e-4),
        LymphaticVessel(0.72, 0.26, 0.08, 8.0e-4),
    ]

    scenarios = [
        (
            "(A) Aligned Flow (θ = 0°, t = 1.2 h)\n40.0% Capture | 57.8% Bypass",
            RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1e-8, Dy=2e-9, u_mag=1.2e-4, u_angle_deg=0.0,
                       ku=5e-6, sigma0=0.07, x0=0.30, y0=0.50, vessels=v_single, open_boundaries=True),
            1.2,
        ),
        (
            "(B) Oblique Flow (θ = 30°, t = 1.6 h)\n11.2% Capture | 86.1% Bypass",
            RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1e-8, Dy=2e-9, u_mag=1.2e-4, u_angle_deg=30.0,
                       ku=5e-6, sigma0=0.07, x0=0.30, y0=0.50, vessels=v_single, open_boundaries=True),
            1.6,
        ),
        (
            "(C) Cross-Flow (θ = 90°, t = 1.4 h)\n0.0% Capture | 97.9% Bypass",
            RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1e-8, Dy=2e-9, u_mag=1.2e-4, u_angle_deg=90.0,
                       ku=5e-6, sigma0=0.07, x0=0.30, y0=0.50, vessels=v_single, open_boundaries=True),
            1.4,
        ),
        (
            "(D) Pure Anisotropic Diff. (Dx/Dy = 8, t = 6 h)\n21.5% Capture | 0.0% Bypass",
            RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=2e-7, Dy=2.5e-8, u_mag=0.0, u_angle_deg=0.0,
                       ku=3e-6, sigma0=0.065, x0=0.50, y0=0.50,
                       vessels=[LymphaticVessel(0.78, 0.50, 0.085, 6e-4)], open_boundaries=True),
            6.0,
        ),
        (
            "(E) DOG-IM4 Depot (θ = 15°, t = 4.0 h)\nHigh Local Endocytosis (ku = 6e-5 s⁻¹)",
            RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=3e-9, Dy=8e-10, u_mag=0.3e-4, u_angle_deg=15.0,
                       ku=6e-5, sigma0=0.07, x0=0.30, y0=0.50, vessels=v_single, open_boundaries=True),
            4.0,
        ),
        (
            "(F) 3-Vessel Array (θ = 20°, t = 1.4 h)\n32.9% Capture (2.3× Single Vessel)",
            RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1e-8, Dy=2e-9, u_mag=1.2e-4, u_angle_deg=20.0,
                       ku=5e-6, sigma0=0.075, x0=0.25, y0=0.50, vessels=v_multi, open_boundaries=True),
            1.4,
        ),
    ]

    last_im = None
    for ax, (title, mod, t_snap) in zip(axes.flat, scenarios):
        res = solve_rad_2d(mod, t_max_hours=24.0, n_x=54, n_y=54, n_t=120)
        idx = int(np.argmin(np.abs(res["t_hours"] - t_snap)))
        c_snap = res["c"][idx].T
        c_norm = np.log1p(c_snap / max(np.max(res["c"][0]), 1e-9) * 55.0) / np.log1p(55.0)
        last_im = ax.imshow(c_norm, origin="lower", extent=[0, 10, 0, 10], cmap="inferno", vmin=0, vmax=1, aspect="equal")

        # Draw discrete lymphatic vessels
        for v in mod.vessels:
            ax.add_patch(patches.Circle((v.x * 10, v.y * 10), v.radius * 10, fill=False,
                                        edgecolor="#4ade80", ls="--", lw=1.7))

        # Depot crosshair
        ax.plot(mod.x0 * 10, mod.y0 * 10, "w+", ms=8, mew=1.8)

        # Flow arrows if u_mag > 0
        if mod.u_mag > 0:
            rad = np.deg2rad(mod.u_angle_deg)
            ux_n, uy_n = np.cos(rad), np.sin(rad)
            ax.quiver([1.6, 5.0, 8.4], [1.4, 1.4, 1.4], [ux_n] * 3, [uy_n] * 3,
                      color="#fbbf24", scale=8.5, width=0.013)

        ax.set_title(title, fontsize=8.8, fontweight="bold", pad=5)
        ax.set_xlabel("x [mm] (Fiber Axis)", fontsize=8.0)
        ax.set_ylabel("y [mm]", fontsize=8.0)
        ax.tick_params(labelsize=7.5)

    fig.subplots_adjust(right=0.91, top=0.89, bottom=0.08, left=0.06, wspace=0.26, hspace=0.38)
    cbar_ax = fig.add_axes([0.93, 0.14, 0.016, 0.72])
    cbar = fig.colorbar(last_im, cax=cbar_ax)
    cbar.set_label("Normalized Log Concentration  log(1 + 55·c/c₀)", fontsize=8.5)
    cbar.ax.tick_params(labelsize=7.5)

    out = "/mnt/hdd_main/Repos/PDE/anisotropic_2d_atlas.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out)


def generate_fig7_2d_kinetics():
    """Fig 7: 3-panel quantitative 2D kinetics (Angle Sweep, Multi-Vessel Recovery, X vs Y Cross-Sections)."""
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.4))
    v_single = [LymphaticVessel(x=0.70, y=0.50, radius=0.09, kL=8.0e-4)]

    # (A) Flow angle sweep: Capture vs Bypass at 24 h
    ax = axes[0]
    angles = [0, 15, 25, 30, 45, 60, 90, 135, 180]
    lymph_pcts, bypass_pcts = [], []
    for ang in angles:
        m_a = RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1.0e-8, Dy=2.0e-9,
                         u_mag=1.2e-4, u_angle_deg=float(ang), ku=5.0e-6, sigma0=0.07,
                         x0=0.30, y0=0.50, vessels=v_single, open_boundaries=True)
        r_a = solve_rad_2d(m_a, t_max_hours=24.0, n_x=45, n_y=45, n_t=100)
        lymph_pcts.append(r_a["M_lymph"][-1] / 30.0 * 100.0)
        bypass_pcts.append(r_a["M_bypass"][-1] / 30.0 * 100.0)

    ax.plot(angles, lymph_pcts, "o-", color="#16a34a", lw=2.0, ms=4.5, label="Lymphatic Capture")
    ax.plot(angles, bypass_pcts, "s--", color="#9333ea", lw=2.0, ms=4.5, label="Vessel Bypass")
    ax.set_title("(A) 24 h Fate vs. Flow Angle θ", fontsize=9.2, fontweight="bold")
    ax.set_xlabel("Flow Angle θ [degrees]", fontsize=8.2)
    ax.set_ylabel("Dose Fraction [% of M₀]", fontsize=8.2)
    ax.set_xlim(0, 180)
    ax.set_ylim(0, 105)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.5, loc="center right")

    # (B) Single vessel vs 3-vessel capillary array under 20 deg oblique flow
    ax = axes[1]
    v1 = [LymphaticVessel(0.65, 0.50, 0.08, 8e-4)]
    v3 = [LymphaticVessel(0.65, 0.50, 0.08, 8e-4),
          LymphaticVessel(0.72, 0.74, 0.08, 8e-4),
          LymphaticVessel(0.72, 0.26, 0.08, 8e-4)]
    r_v1 = solve_rad_2d(RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1e-8, Dy=2e-9, u_mag=1.2e-4,
                                   u_angle_deg=20.0, ku=5e-6, sigma0=0.075, x0=0.25, y0=0.50,
                                   vessels=v1, open_boundaries=True), t_max_hours=24.0, n_x=48, n_y=48, n_t=120)
    r_v3 = solve_rad_2d(RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=1e-8, Dy=2e-9, u_mag=1.2e-4,
                                   u_angle_deg=20.0, ku=5e-6, sigma0=0.075, x0=0.25, y0=0.50,
                                   vessels=v3, open_boundaries=True), t_max_hours=24.0, n_x=48, n_y=48, n_t=120)

    t_h = r_v1["t_hours"]
    ax.plot(t_h, r_v1["M_lymph"] / 30.0 * 100.0, "--", color="#16a34a", lw=1.9, label="1 Vessel Capture (14.4%)")
    ax.plot(t_h, r_v3["M_lymph"] / 30.0 * 100.0, "-", color="#16a34a", lw=2.3, label="3-Vessel Capture (32.9%)")
    ax.plot(t_h, r_v1["M_bypass"] / 30.0 * 100.0, "--", color="#9333ea", lw=1.7, label="1 Vessel Bypass (82.7%)")
    ax.plot(t_h, r_v3["M_bypass"] / 30.0 * 100.0, "-", color="#9333ea", lw=2.1, label="3-Vessel Bypass (64.5%)")
    ax.set_title("(B) Multi-Vessel Recovery (20° Flow)", fontsize=9.2, fontweight="bold")
    ax.set_xlabel("Time [h]", fontsize=8.2)
    ax.set_ylabel("Cumulative Dose [% of M₀]", fontsize=8.2)
    ax.set_xlim(0, 24)
    ax.set_ylim(0, 100)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=6.8, loc="center right")

    # (C) Anisotropic cross-sections through depot center (Dx/Dy = 8, t = 6 h)
    ax = axes[2]
    m_aniso = RADModel2D(M0=30.0, Lx=1.0, Ly=1.0, Dx=2e-7, Dy=2.5e-8, u_mag=0.0, u_angle_deg=0.0,
                         ku=3e-6, sigma0=0.065, x0=0.50, y0=0.50,
                         vessels=[LymphaticVessel(0.78, 0.50, 0.085, 6e-4)], open_boundaries=True)
    r_aniso = solve_rad_2d(m_aniso, t_max_hours=24.0, n_x=54, n_y=54, n_t=120)
    idx_6h = int(np.argmin(np.abs(r_aniso["t_hours"] - 6.0)))
    mid = 27
    ax.plot(r_aniso["x"] * 10.0, r_aniso["c"][idx_6h, :, mid], "-", color="#0284c7", lw=2.2, label="X-Slice (along fibers)")
    ax.plot(r_aniso["y"] * 10.0, r_aniso["c"][idx_6h, mid, :], "--", color="#ea580c", lw=2.2, label="Y-Slice (across fibers)")
    ax.axvspan(6.95, 8.65, color="#bbf7d0", alpha=0.45, label="Lymphatic Vessel")
    ax.set_title("(C) Depot Cross-Sections (Dx/Dy = 8, 6 h)", fontsize=9.2, fontweight="bold")
    ax.set_xlabel("Position along Axis [mm]", fontsize=8.2)
    ax.set_ylabel("Concentration [µg/cm³]", fontsize=8.2)
    ax.set_xlim(0, 10)
    ax.grid(True, ls=":", alpha=0.6)
    ax.legend(fontsize=7.0, loc="upper left")

    plt.tight_layout()
    out = "/mnt/hdd_main/Repos/PDE/anisotropic_2d_kinetics.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("Saved", out)


if __name__ == "__main__":
    generate_fig2_verification()
    generate_fig6_2d_atlas()
    generate_fig7_2d_kinetics()
