"""Generate visual comparison between Diffusion-Dominated and Advection-Dominated transport.

Shows:
1. Spatial profiles at t = 0 h and t = 6 h (early dynamics).
2. Spatial profiles at t = 24 h (late transit & boundary absorption).
3. Mass delivery kinetics M_lymph(t) to draining lymphatics.
4. Summary comparison of physical timescales and Pe numbers.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pde_model import RADModel, solve_rad_pde, calculate_dimensionless_numbers


def run_comparison():
    L = 0.5  # 5 mm
    M0 = 30.0  # ug
    sigma0 = 0.08  # 0.8 mm

    # Case A: Diffusion-Dominated (Pe << 1)
    # Minimal interstitial drift (u = 0.02 um/s = 2e-6 cm/s), higher diffusivity (D = 1e-8 cm^2/s)
    # Pe = (2e-6 * 0.5) / 1e-8 = 0.1
    diff_model = RADModel(
        M0=M0,
        L=L,
        D=1.0e-8,
        u=0.002e-4,  # 0.02 um/s
        ku=1.0e-5,
        kL_peak=3.0e-4,
        alpha_L=1.0e-4,
        sigma0=sigma0,
    )
    diff_res = solve_rad_pde(diff_model, t_max_hours=48.0, n_x=150, n_t=400)
    pe_diff = (diff_model.u * diff_model.L) / diff_model.D

    # Case B: Advection-Dominated (Pe >> 1)
    # Physiological convective drift (u = 1.2 um/s = 1.2e-4 cm/s), hindered diffusivity (D = 3e-9 cm^2/s)
    # Pe = (1.2e-4 * 0.5) / 3e-9 = 2000
    adv_model = RADModel(
        M0=M0,
        L=L,
        D=3.0e-9,
        u=1.2e-4,  # 1.2 um/s
        ku=1.0e-5,
        kL_peak=3.0e-4,
        alpha_L=1.0e-4,
        sigma0=sigma0,
    )
    adv_res = solve_rad_pde(adv_model, t_max_hours=48.0, n_x=150, n_t=400)
    pe_adv = (adv_model.u * adv_model.L) / adv_model.D

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(
        "Transport Mechanism Contrast: Diffusion-Dominated (Pe ≪ 1) vs Advection-Dominated (Pe ≫ 1)\n"
        "Impact on Intramuscular mRNA-LNP Spreading and Lymphatic Delivery",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )

    x_mm = diff_res["x"] * 10.0
    t_h = diff_res["t_hours"]

    # For spatial visualization, capture early transit during wave propagation
    t_early = 1.0  # 1.0 hour (when advection wave is mid-transit across tissue)
    t_late = 6.0   # 6.0 hours (when advection has drained, but diffusion is still trapped)

    idx_0 = 0
    idx_early = int(np.argmin(np.abs(t_h - t_early)))
    idx_late = int(np.argmin(np.abs(t_h - t_late)))
    idx_24 = int(np.argmin(np.abs(t_h - 24.0)))

    # --- Panel 1: Spatial Profiles at t = 0 h and t = 1.0 h ---
    ax = axes[0, 0]
    ax.plot(x_mm, diff_res["c"][idx_0, :], "k--", linewidth=2.0, label="Initial Bolus (t = 0 h, Both)")
    ax.plot(
        x_mm,
        diff_res["c"][idx_early, :],
        color="#e53935",
        linewidth=2.2,
        label=f"Diffusion-Dominated (t = {t_early:.0f} h, Pe = {pe_diff:.2f})",
    )
    ax.plot(
        x_mm,
        adv_res["c"][idx_early, :],
        color="#1e88e5",
        linewidth=2.2,
        label=f"Advection-Dominated (t = {t_early:.0f} h, Pe = {pe_adv:.0f})",
    )
    ax.axvspan(3.5, 5.0, color="#c8e6c9", alpha=0.35, label="Lymphatic Basin (x → L)")
    ax.set_title(f"Early Dynamics: Bolus at t = 0 h vs Wave Transit at t = {t_early:.0f} h", fontweight="bold", fontsize=11)
    ax.set_xlabel("Tissue Coordinate x [mm] (Depot Core = 0 mm → Capillary Bed = 5 mm)")
    ax.set_ylabel("LNP Concentration [µg/cm³]")
    ax.set_xlim(0, 5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="upper right")

    # --- Panel 2: Spatial Profiles at t = 6.0 h ---
    ax = axes[0, 1]
    ax.plot(x_mm, diff_res["c"][idx_0, :], "k--", linewidth=1.5, alpha=0.5, label="Initial Bolus (t = 0 h)")
    ax.plot(
        x_mm,
        diff_res["c"][idx_late, :],
        color="#e53935",
        linewidth=2.2,
        label=f"Diffusion-Dominated (t = {t_late:.0f} h, Pe = {pe_diff:.2f})",
    )
    ax.plot(
        x_mm,
        adv_res["c"][idx_late, :],
        color="#1e88e5",
        linewidth=2.2,
        label=f"Advection-Dominated (t = {t_late:.0f} h, Pe = {pe_adv:.0f})",
    )
    ax.axvspan(3.5, 5.0, color="#c8e6c9", alpha=0.35, label="Lymphatic Basin (x → L)")
    ax.set_title(f"Intermediate Fate: Concentration Profile at t = {t_late:.0f} h", fontweight="bold", fontsize=11)
    ax.set_xlabel("Tissue Coordinate x [mm]")
    ax.set_ylabel("LNP Concentration [µg/cm³]")
    ax.set_xlim(0, 5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="upper right")

    # --- Panel 3: Lymphatic Delivery Kinetics M_lymph(t) ---
    ax = axes[1, 0]
    ax.plot(
        t_h,
        adv_res["M_lymph"],
        color="#1e88e5",
        linewidth=2.4,
        label=f"Advection-Dominated (u = 1.2 µm/s, Pe = {pe_adv:.0f})",
    )
    ax.plot(
        t_h,
        diff_res["M_lymph"],
        color="#e53935",
        linewidth=2.4,
        linestyle="-.",
        label=f"Diffusion-Dominated (u = 0.02 µm/s, Pe = {pe_diff:.2f})",
    )
    ax.axhline(M0, color="gray", linestyle=":", label="Total Injected Dose (M₀ = 30 µg)")

    # Highlight 24h milestone
    adv_24 = adv_res["M_lymph"][idx_24]
    diff_24 = diff_res["M_lymph"][idx_24]
    ax.scatter([24.0, 24.0], [adv_24, diff_24], color=["#1e88e5", "#e53935"], s=70, zorder=5)
    ax.annotate(
        f"{adv_24/M0*100:.1f}% delivered",
        xy=(24.0, adv_24),
        xytext=(26.0, adv_24 - 1.5),
        fontweight="bold",
        color="#1e88e5",
        fontsize=9,
    )
    ax.annotate(
        f"{diff_24/M0*100:.1f}% delivered",
        xy=(24.0, diff_24),
        xytext=(26.0, diff_24 + 1.5),
        fontweight="bold",
        color="#e53935",
        fontsize=9,
    )

    ax.set_title("Cumulative Lymphatic Delivery Kinetics M_lymph(t)", fontweight="bold", fontsize=11)
    ax.set_xlabel("Time Post-Injection [hours]")
    ax.set_ylabel("Mass in Draining Lymphatics [µg]")
    ax.set_xlim(0, 48)
    ax.set_ylim(0, 33)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8.5, loc="center left")

    # --- Panel 4: Physical Insights & Dimensionless Regime Card ---
    ax = axes[1, 1]
    ax.axis("off")

    insights_box = (
        "TRANSPORT REGIME GOVERNING PRINCIPLES\n"
        "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n"
        "1. Péclet Number Definition:\n"
        "   Pe = (u * L) / D = Convective Transport / Diffusive Transport\n\n"
        "2. Diffusion-Dominated Regime (Pe << 1):\n"
        f"   • Effective Diffusivity:  D = 1.0 × 10⁻⁸ cm²/s\n"
        f"   • Fluid Velocity:          u = 0.02 µm/s (resting stagnation)\n"
        f"   • Péclet Number:          Pe = {pe_diff:.2f} << 1\n"
        "   • Characteristic Transit:  τ_diff ≈ L² / (2D) ≈ 34.7 days\n"
        "   • Behavior: Symmetrical broadening centered at x=0.\n"
        "     Because transit is so slow, local cellular uptake (ku)\n"
        "     consumes the nanoparticles before they reach the vessels.\n"
        f"   • 24h Lymphatic Delivery:  Only {diff_24/M0*100:.1f}% of injected dose!\n\n"
        "3. Advection-Dominated Regime (Pe >> 1):\n"
        f"   • Effective Diffusivity:  D = 3.0 × 10⁻⁹ cm²/s\n"
        f"   • Fluid Velocity:          u = 1.20 µm/s (convective drift)\n"
        f"   • Péclet Number:          Pe = {pe_adv:.0f} >> 1\n"
        "   • Characteristic Transit:  τ_adv = L / u ≈ 1.16 hours\n"
        "   • Behavior: Directional wavefront translates forward to L.\n"
        "     Particles reach draining initial lymphatics rapidly,\n"
        "     outrunning local cellular endocytic entrapment.\n"
        f"   • 24h Lymphatic Delivery:  {adv_24/M0*100:.1f}% of injected dose!\n"
        "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
    )

    ax.text(
        0.04,
        0.96,
        insights_box,
        transform=ax.transAxes,
        fontsize=8.5,
        verticalalignment="top",
        fontfamily="monospace",
        bbox=dict(boxstyle="round,pad=0.6", fc="#f8fafc", ec="#94a3b8"),
    )

    plt.tight_layout()
    output_path = "/mnt/hdd_main/Repos/PDE/diffusion_vs_advection_comparison.png"
    fig.savefig(output_path, dpi=250)
    plt.close(fig)
    print(f"Generated: {output_path}")


if __name__ == "__main__":
    run_comparison()
