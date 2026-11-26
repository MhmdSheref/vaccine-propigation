"""Generate high-resolution publication-quality visuals and insights for the mRNA-LNP model.

Generates:
1. mc3_vs_dog_im4_comparison.png: Side-by-side comparison of benchmark fast-draining MC3 vs depot-retaining DOG-IM4.
2. spatiotemporal_heatmaps.png: 2D space-time contour plots showing the transport wave dynamics.
3. parameter_sensitivity_map.png: Sensitivity map of lymphatic delivery across Pe and Dau space.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pde_model import RADModel, solve_rad_pde, calculate_dimensionless_numbers, summarize_metrics


def generate_mc3_vs_dog_comparison():
    """Generate side-by-side spatial profiles and mass kinetics for MC3 vs DOG-IM4."""
    # MC3 formulation
    mc3_model = RADModel(
        M0=30.0,
        L=0.5,
        D=5.0e-9,
        u=1.2e-4,  # 1.2 um/s
        ku=2.0e-6,  # low local uptake
        kL_peak=5.0e-4,  # high lymphatic permeability
        sigma0=0.08,
    )
    mc3_res = solve_rad_pde(mc3_model, t_max_hours=72.0, n_x=150, n_t=400)
    mc3_metrics = summarize_metrics(mc3_res)

    # DOG-IM4 formulation
    dog_model = RADModel(
        M0=30.0,
        L=0.5,
        D=2.5e-9,
        u=0.3e-4,  # 0.3 um/s
        ku=6.0e-5,  # high local uptake
        kL_peak=8.0e-5,  # low lymphatic permeability
        sigma0=0.08,
    )
    dog_res = solve_rad_pde(dog_model, t_max_hours=72.0, n_x=150, n_t=400)
    dog_metrics = summarize_metrics(dog_res)

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle(
        "Formulation Dynamics: Fast-Draining (MC3) vs Depot-Retained (DOG-IM4) LNPs\n"
        "(Reproducing In Vivo Imaging Trends from Lemdani et al., npj Vaccines 2024)",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )

    x_mm = mc3_res["x"] * 10.0
    t_h = mc3_res["t_hours"]
    time_snapshots = [0.0, 6.0, 24.0, 72.0]
    colors = ["#90a4ae", "#1e88e5", "#8e24aa", "#2e7d32"]

    # 1. MC3 Spatial Profiles
    ax = axes[0, 0]
    for t_target, col in zip(time_snapshots, colors):
        idx = int(np.argmin(np.abs(t_h - t_target)))
        ax.plot(
            x_mm,
            mc3_res["c"][idx, :],
            label=f"t = {t_h[idx]:.0f} h",
            color=col,
            linewidth=2.0,
        )
    ax.axvspan(3.5, 5.0, color="#c8e6c9", alpha=0.4, label="Lymphatic Basin (x→L)")
    ax.set_title("MC3 LNPs: Spatial Concentration c(x, t)", fontweight="bold", fontsize=11)
    ax.set_xlabel("Tissue Depth x [mm]")
    ax.set_ylabel("Concentration [µg/cm³]")
    ax.set_xlim(0, 5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="upper right")

    # 2. DOG-IM4 Spatial Profiles
    ax = axes[0, 1]
    for t_target, col in zip(time_snapshots, colors):
        idx = int(np.argmin(np.abs(t_h - t_target)))
        ax.plot(
            x_mm,
            dog_res["c"][idx, :],
            label=f"t = {t_h[idx]:.0f} h",
            color=col,
            linewidth=2.0,
        )
    ax.axvspan(3.5, 5.0, color="#c8e6c9", alpha=0.4, label="Lymphatic Basin (x→L)")
    ax.set_title("DOG-IM4 LNPs: Spatial Concentration c(x, t)", fontweight="bold", fontsize=11)
    ax.set_xlabel("Tissue Depth x [mm]")
    ax.set_ylabel("Concentration [µg/cm³]")
    ax.set_xlim(0, 5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="upper right")

    # 3. MC3 Mass Balance
    ax = axes[1, 0]
    ax.plot(t_h, mc3_res["M_tissue"], color="#1976d2", linewidth=2.2, label="Mtissue: Muscle Depot")
    ax.plot(t_h, mc3_res["M_cleared"], color="#e53935", linewidth=2.0, label="Mcleared: Local Uptake")
    ax.plot(t_h, mc3_res["M_lymph"], color="#388e3c", linewidth=2.4, label="Mlymph: Draining Lymph")
    ax.plot(
        t_h,
        mc3_res["M_tissue"] + mc3_res["M_cleared"] + mc3_res["M_lymph"],
        "k:",
        linewidth=1.5,
        label="Total Dose (M₀ = 30 µg)",
    )
    ax.set_title(
        f"MC3 Mass Kinetics: {mc3_metrics['final_lymph_pct']:.1f}% Lymphatic Delivery at 72h",
        fontweight="bold",
        fontsize=11,
    )
    ax.set_xlabel("Time Elapsed [hours]")
    ax.set_ylabel("Mass [µg]")
    ax.set_xlim(0, 72)
    ax.set_ylim(0, 33)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="center right")

    # 4. DOG-IM4 Mass Balance
    ax = axes[1, 1]
    ax.plot(t_h, dog_res["M_tissue"], color="#1976d2", linewidth=2.2, label="Mtissue: Muscle Depot")
    ax.plot(t_h, dog_res["M_cleared"], color="#e53935", linewidth=2.0, label="Mcleared: Local Uptake")
    ax.plot(t_h, dog_res["M_lymph"], color="#388e3c", linewidth=2.4, label="Mlymph: Draining Lymph")
    ax.plot(
        t_h,
        dog_res["M_tissue"] + dog_res["M_cleared"] + dog_res["M_lymph"],
        "k:",
        linewidth=1.5,
        label="Total Dose (M₀ = 30 µg)",
    )
    ax.set_title(
        f"DOG-IM4 Mass Kinetics: Prolonged Muscle Retention & {dog_metrics['final_cleared_pct']:.1f}% Local Clearance",
        fontweight="bold",
        fontsize=11,
    )
    ax.set_xlabel("Time Elapsed [hours]")
    ax.set_ylabel("Mass [µg]")
    ax.set_xlim(0, 72)
    ax.set_ylim(0, 33)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="center right")

    plt.tight_layout()
    fig.savefig("/mnt/hdd_main/Repos/PDE/mc3_vs_dog_im4_comparison.png", dpi=250)
    plt.close(fig)
    print("Saved mc3_vs_dog_im4_comparison.png")


def generate_spatiotemporal_heatmaps():
    """Generate 2D (x, t) concentration heatmaps."""
    mc3_model = RADModel(M0=30.0, L=0.5, D=5.0e-9, u=1.2e-4, ku=2.0e-6, kL_peak=5.0e-4)
    dog_model = RADModel(M0=30.0, L=0.5, D=2.5e-9, u=0.3e-4, ku=6.0e-5, kL_peak=8.0e-5)

    mc3_res = solve_rad_pde(mc3_model, t_max_hours=48.0, n_x=120, n_t=250)
    dog_res = solve_rad_pde(dog_model, t_max_hours=48.0, n_x=120, n_t=250)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    fig.suptitle(
        "Spatiotemporal Transport Heatmaps: c(x, t) Over 48 Hours Post-Injection",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )

    extent = [0, 5, 48, 0]  # [x_min, x_max, t_max, t_min] in mm and hours

    im1 = ax1.imshow(
        mc3_res["c"],
        aspect="auto",
        extent=extent,
        cmap="magma",
        interpolation="bilinear",
    )
    ax1.set_title("MC3: Rapid Wavefront Propagation to Lymphatics (x = 5 mm)", fontweight="bold")
    ax1.set_xlabel("Tissue Depth x [mm]")
    ax1.set_ylabel("Time Post-Injection [hours]")
    fig.colorbar(im1, ax=ax1, label="LNP Concentration [µg/cm³]")

    im2 = ax2.imshow(
        dog_res["c"],
        aspect="auto",
        extent=extent,
        cmap="magma",
        interpolation="bilinear",
    )
    ax2.set_title("DOG-IM4: Local Bolus Retention at Injection Site (x ≈ 0-1 mm)", fontweight="bold")
    ax2.set_xlabel("Tissue Depth x [mm]")
    ax2.set_ylabel("Time Post-Injection [hours]")
    fig.colorbar(im2, ax=ax2, label="LNP Concentration [µg/cm³]")

    plt.tight_layout()
    fig.savefig("/mnt/hdd_main/Repos/PDE/spatiotemporal_heatmaps.png", dpi=250)
    plt.close(fig)
    print("Saved spatiotemporal_heatmaps.png")


def generate_regime_sensitivity_map():
    """Map lymphatic delivery efficiency over 2D Pe vs Dau parameter space."""
    pe_vals = np.logspace(0, 3, 12)  # Pe from 1 to 1000
    dau_vals = np.logspace(-1, 2, 12)  # Dau from 0.1 to 100

    delivery_pct = np.zeros((len(dau_vals), len(pe_vals)))

    L = 0.5  # cm
    D_base = 5e-9  # cm^2/s
    kL_base = 3e-4  # 1/s

    for i, dau in enumerate(dau_vals):
        for j, pe in enumerate(pe_vals):
            u = (pe * D_base) / L
            ku = (dau * D_base) / (L**2)

            mod = RADModel(
                M0=30.0,
                L=L,
                D=D_base,
                u=u,
                ku=ku,
                kL_peak=kL_base,
                sigma0=0.08,
            )
            res = solve_rad_pde(mod, t_max_hours=48.0, n_x=60, n_t=120)
            delivery_pct[i, j] = res["M_lymph"][-1] / mod.M0 * 100.0

    fig, ax = plt.subplots(figsize=(8, 6.5))
    X, Y = np.meshgrid(pe_vals, dau_vals)
    cs = ax.contourf(X, Y, delivery_pct, levels=14, cmap="viridis")
    cbar = fig.colorbar(cs, ax=ax, label="Lymphatic Delivery at 48h (% of injected dose)")

    # Overlay benchmark formulations
    ax.scatter([120.0], [0.1], color="red", s=90, zorder=5, label="MC3 (Benchmark Rapid Drain)")
    ax.text(125.0, 0.11, "MC3", color="red", fontweight="bold", fontsize=10)

    ax.scatter([60.0], [3.0], color="orange", s=90, zorder=5, label="DOG-IM4 (Depot Retention)")
    ax.text(65.0, 3.2, "DOG-IM4", color="orange", fontweight="bold", fontsize=10)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Péclet Number (Pe = uL / D)  [Convection / Diffusion]", fontweight="bold")
    ax.set_ylabel("Uptake Damköhler Number (Daᵤ = kᵤL² / D)  [Cell Uptake / Diffusion]", fontweight="bold")
    ax.set_title("Regime Map: 48h Lymphatic Delivery Efficiency vs Controlling Numbers", fontweight="bold")
    ax.grid(True, which="both", linestyle=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=9)

    plt.tight_layout()
    fig.savefig("/mnt/hdd_main/Repos/PDE/parameter_sensitivity_map.png", dpi=250)
    plt.close(fig)
    print("Saved parameter_sensitivity_map.png")


if __name__ == "__main__":
    generate_mc3_vs_dog_comparison()
    generate_spatiotemporal_heatmaps()
    generate_regime_sensitivity_map()
