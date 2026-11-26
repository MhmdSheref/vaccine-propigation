"""Generate diagnostic graphics comparing 1D Spherical (Radial) vs 1D Cartesian transport.

Produces: spherical_vs_cartesian_comparison.png
  Panel 1: Interstitial velocity profile u(r) showing 1/r^2 radial convective decay.
  Panel 2: Spherical concentration dilution c(r, t) vs radial shell mass density 4*pi*r^2*c(r, t).
  Panel 3: Lymphatic delivery kinetics M_lymph(t) for MC3 and DOG-IM4 (Cartesian vs Spherical).
  Panel 4: Nonlinear saturating uptake (Km = 500 ug/cm^3) dose-response in Cartesian vs Spherical.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pde_model import RADModel, solve_rad_pde


def generate_spherical_comparison():
    L = 0.5  # 5 mm
    sigma0 = 0.08  # 0.8 mm
    M0 = 30.0  # ug

    # MC3 benchmark parameters
    mc3_cart = RADModel(M0=M0, L=L, D=5e-9, u=1.2e-4, ku=2e-6, kL_peak=5e-4, sigma0=sigma0, geometry="cartesian")
    mc3_sph = RADModel(M0=M0, L=L, D=5e-9, u=1.2e-4, ku=2e-6, kL_peak=5e-4, sigma0=sigma0, geometry="spherical")

    res_mc3_cart = solve_rad_pde(mc3_cart, t_max_hours=48.0, n_x=150, n_t=400)
    res_mc3_sph = solve_rad_pde(mc3_sph, t_max_hours=48.0, n_x=150, n_t=400)

    # DOG-IM4 parameters
    dog_cart = RADModel(M0=M0, L=L, D=2.5e-9, u=0.3e-4, ku=6e-5, kL_peak=8e-5, sigma0=sigma0, geometry="cartesian")
    dog_sph = RADModel(M0=M0, L=L, D=2.5e-9, u=0.3e-4, ku=6e-5, kL_peak=8e-5, sigma0=sigma0, geometry="spherical")

    res_dog_cart = solve_rad_pde(dog_cart, t_max_hours=48.0, n_x=150, n_t=400)
    res_dog_sph = solve_rad_pde(dog_sph, t_max_hours=48.0, n_x=150, n_t=400)

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10))
    fig.suptitle(
        "1D Spherical (Radial) vs. 1D Cartesian Coordinates: Geometric Dilution & 1/r² Flow Decay",
        fontsize=13.5,
        fontweight="bold",
        y=0.98,
    )

    # --- Panel 1: Interstitial Velocity Profile u(r) ---
    ax = axes[0, 0]
    r_faces_mm = res_mc3_sph["r_faces"] * 10.0
    u_cart_um = res_mc3_cart["u_faces"] * 1e4
    u_sph_um = res_mc3_sph["u_faces"] * 1e4

    ax.plot(r_faces_mm, u_cart_um, "k--", linewidth=2.0, label="Cartesian 1D: Constant u = 1.20 µm/s")
    ax.plot(r_faces_mm, u_sph_um, color="#f59e0b", linewidth=2.6, label="Spherical 1D: Radial Decay u(r) ∝ 1/r²")
    ax.fill_between(r_faces_mm, 0, u_sph_um, color="#f59e0b", alpha=0.15)
    ax.axvline(sigma0 * 10.0, color="#64748b", linestyle=":", linewidth=1.4, label="Depot Core Radius (σ₀ = 0.8 mm)")

    ax.annotate(
        f"Outer boundary u(L) = {u_sph_um[-1]:.3f} µm/s\n(39× slower than core!)",
        xy=(5.0, u_sph_um[-1]),
        xytext=(2.5, 0.45),
        arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.4),
        fontsize=9,
        fontweight="bold",
        color="#b45309",
    )

    ax.set_title("1. Interstitial Convective Velocity Profile u(r)", fontweight="bold", fontsize=11)
    ax.set_xlabel("Radial Distance r [mm]")
    ax.set_ylabel("Fluid Velocity u [µm/s]")
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 1.45)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8.5, loc="upper right")

    # --- Panel 2: Spherical Shell Mass Density 4*pi*r^2*c(r, t) ---
    ax = axes[0, 1]
    r_mm = res_mc3_sph["x"] * 10.0
    t_h = res_mc3_sph["t_hours"]
    V = res_mc3_sph["cell_volumes"]
    dr_mm = res_mc3_sph["dx"] * 10.0

    snapshots = [(0.0, "#64748b", "--"), (1.0, "#1e88e5", "-"), (4.0, "#8e24aa", "-"), (12.0, "#2e7d32", "-")]
    for t_target, col, ls in snapshots:
        idx = int(np.argmin(np.abs(t_h - t_target)))
        shell_mass_density = (res_mc3_sph["c"][idx, :] * V) / dr_mm  # ug / mm
        ax.plot(
            r_mm,
            shell_mass_density,
            color=col,
            linestyle=ls,
            linewidth=2.2,
            label=f"t = {t_h[idx]:.0f} h (peak c = {np.max(res_mc3_sph['c'][idx, :]):.0f} µg/cm³)",
        )

    ax.axvspan(3.5, 5.0, color="#c8e6c9", alpha=0.35, label="Lymphatic Basin (r → L)")
    ax.set_title("2. Spherical Shell Mass Wave: 4πr²·c(r, t) [µg/mm]", fontweight="bold", fontsize=11)
    ax.set_xlabel("Radial Distance r [mm]")
    ax.set_ylabel("Radial Mass Density [µg/mm]")
    ax.set_xlim(0, 5)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8, loc="upper right")

    # --- Panel 3: Lymphatic Delivery Kinetics M_lymph(t) ---
    ax = axes[1, 0]
    ax.plot(t_h, res_mc3_cart["M_lymph"] / M0 * 100.0, color="#1976d2", linestyle="--", linewidth=2.0, label="MC3 — Cartesian 1D (flat pipe)")
    ax.plot(t_h, res_mc3_sph["M_lymph"] / M0 * 100.0, color="#1976d2", linewidth=2.6, label="MC3 — Spherical 1D (1/r² flow)")
    ax.plot(t_h, res_dog_cart["M_lymph"] / M0 * 100.0, color="#e53935", linestyle="--", linewidth=2.0, label="DOG-IM4 — Cartesian 1D")
    ax.plot(t_h, res_dog_sph["M_lymph"] / M0 * 100.0, color="#e53935", linewidth=2.6, label="DOG-IM4 — Spherical 1D (1/r² flow)")

    ax.set_title("3. Lymphatic Delivery Kinetics: Cartesian vs. Spherical", fontweight="bold", fontsize=11)
    ax.set_xlabel("Elapsed Time [hours]")
    ax.set_ylabel("Cumulative Lymphatic Delivery [% of M₀]")
    ax.set_xlim(0, 48)
    ax.set_ylim(0, 105)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8.5, loc="center right")

    # --- Panel 4: Dose-Saturation Effect (Km = 500 ug/cm^3) ---
    ax = axes[1, 1]
    doses = np.array([10.0, 25.0, 50.0, 75.0, 100.0])
    km_val = 500.0  # ug/cm^3
    cart_deliv = []
    sph_deliv = []

    for d in doses:
        mc = RADModel(M0=d, L=L, D=5e-9, u=0.6e-4, ku=5e-5, kL_peak=3e-4, sigma0=sigma0, km_uptake=km_val, geometry="cartesian")
        ms = RADModel(M0=d, L=L, D=5e-9, u=0.6e-4, ku=5e-5, kL_peak=3e-4, sigma0=sigma0, km_uptake=km_val, geometry="spherical")
        rc = solve_rad_pde(mc, t_max_hours=24.0, n_x=100, n_t=200)
        rs = solve_rad_pde(ms, t_max_hours=24.0, n_x=100, n_t=200)
        cart_deliv.append(rc["M_lymph"][-1] / d * 100.0)
        sph_deliv.append(rs["M_lymph"][-1] / d * 100.0)

    ax.plot(doses, cart_deliv, "o--", color="#475569", linewidth=2.0, markersize=6, label="Cartesian 1D (Km = 500 µg/cm³)")
    ax.plot(doses, sph_deliv, "s-", color="#0d9488", linewidth=2.6, markersize=7, label="Spherical 1D (Km = 500 µg/cm³)")

    ax.set_title("4. Nonlinear Dose Effect Under Saturating Uptake (24h)", fontweight="bold", fontsize=11)
    ax.set_xlabel("Injected Dose M₀ [µg]")
    ax.set_ylabel("24h Lymphatic Delivery [% of Dose]")
    ax.set_xlim(5, 105)
    ax.set_ylim(0, 105)
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(fontsize=8.5, loc="lower right")

    plt.tight_layout()
    out_path = "/mnt/hdd_main/Repos/PDE/spherical_vs_cartesian_comparison.png"
    fig.savefig(out_path, dpi=250)
    plt.close(fig)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    generate_spherical_comparison()
