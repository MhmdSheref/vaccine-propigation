"""Tests for the 1D Reaction-Advection-Diffusion (RAD) biotransport model.

Following the engineering constitution:
1. Write the test first.
2. Run it and observe failure.
3. Implement model until tests pass.
"""

import numpy as np
import pytest
from pde_model import RADModel, solve_rad_pde, calculate_dimensionless_numbers


def test_dimensionless_numbers():
    """Verify Pe, Dau, and DaL calculations match formulas in Section 5."""
    L = 0.5  # cm
    D = 1e-8  # cm^2/s
    u = 1.0e-4  # cm/s (1 um/s)
    ku = 1e-5  # 1/s
    kL = 1e-4  # 1/s

    dim_nums = calculate_dimensionless_numbers(D=D, u=u, ku=ku, kL=kL, L=L)
    expected_pe = (u * L) / D  # 1e-4 * 0.5 / 1e-8 = 5000
    expected_dau = (ku * (L**2)) / D  # 1e-5 * 0.25 / 1e-8 = 250
    expected_dal = (kL * (L**2)) / D  # 1e-4 * 0.25 / 1e-8 = 2500

    assert np.isclose(dim_nums["Pe"], expected_pe)
    assert np.isclose(dim_nums["Dau"], expected_dau)
    assert np.isclose(dim_nums["DaL"], expected_dal)


def test_mass_conservation():
    """Verify strict global mass conservation (Eq 5): Mtissue + Mcleared + Mlymph == M0."""
    M0 = 50.0  # ug
    model = RADModel(
        M0=M0,
        L=0.5,  # 0.5 cm = 5 mm
        D=5e-9,  # cm^2/s
        u=0.5e-4,  # cm/s (0.5 um/s)
        ku=1e-5,  # 1/s
        kL_peak=5e-4,  # 1/s
        sigma0=0.1,  # cm (1 mm)
        alpha_L=1e-4,  # cm/s
    )

    result = solve_rad_pde(model, t_max_hours=48.0, n_x=101, n_t=400)

    # Initial condition mass must match M0
    assert np.isclose(result["M_tissue"][0], M0, rtol=1e-3)
    assert np.isclose(result["M_cleared"][0], 0.0)
    assert np.isclose(result["M_lymph"][0], 0.0)

    # At all time points, total mass must equal M0 within 1% relative tolerance
    total_mass = result["M_tissue"] + result["M_cleared"] + result["M_lymph"]
    max_mass_error = np.max(np.abs(total_mass - M0) / M0)
    assert max_mass_error < 1e-10, f"Max mass conservation error {max_mass_error:.2e} exceeds tolerance"


def test_pure_diffusion_spreading():
    """In pure diffusion (u=0, ku=0, kL=0, alpha_L=0), variance of bolus increases linearly as 2*D*t."""
    D = 1e-6  # faster diffusion for short test
    model = RADModel(
        M0=20.0,
        L=2.0,  # wide domain so boundary doesn't affect early variance
        D=D,
        u=0.0,
        ku=0.0,
        kL_peak=0.0,
        alpha_L=0.0,
        sigma0=0.1,  # initial std = 0.1 cm
    )
    # 100 seconds
    res = solve_rad_pde(model, t_max_hours=100.0 / 3600.0, n_x=201, n_t=100)
    x = res["x"]
    c0 = res["c"][0, :]
    c_end = res["c"][-1, :]

    # Variance in half-space [0, L]
    var_0 = np.sum((x**2) * c0) / np.sum(c0)
    var_end = np.sum((x**2) * c_end) / np.sum(c_end)

    # In 1D infinite domain: Var(t) = Var(0) + 2*D*t
    expected_delta_var = 2.0 * D * 100.0
    actual_delta_var = var_end - var_0
    assert np.isclose(actual_delta_var, expected_delta_var, rtol=0.10)


def test_pure_decay_limit():
    """In the limit of D=0, u=0, kL=0, concentration decays as c(t) = c0 * exp(-ku * t)."""
    ku = 2e-5  # 1/s
    t_end = 3600.0 * 10  # 10 hours
    model = RADModel(
        M0=10.0,
        L=0.5,
        D=1e-12,  # negligible diffusion
        u=0.0,  # no flow
        ku=ku,
        kL_peak=0.0,
        sigma0=0.1,
        alpha_L=0.0,
    )

    result = solve_rad_pde(model, t_max_hours=10.0, n_x=51, n_t=200)
    analytic_decay = np.exp(-ku * result["t_seconds"])
    simulated_decay = result["M_tissue"] / result["M_tissue"][0]

    assert np.allclose(simulated_decay, analytic_decay, rtol=0.05)


def test_mc3_vs_dog_im4_differentiation():
    """Verify the model captures Lemdani et al. 2024: MC3 drains rapidly, DOG-IM4 has prolonged retention."""
    # Fast draining formulation (MC3: lower local uptake ku, high lymphatic entry kL)
    mc3_model = RADModel(
        M0=30.0,
        L=0.5,
        D=5e-9,
        u=1.0e-4,
        ku=1e-6,  # low uptake
        kL_peak=1e-3,  # high lymphatic absorption
        sigma0=0.08,
    )
    mc3_res = solve_rad_pde(mc3_model, t_max_hours=24.0, n_x=101, n_t=300)

    # Prolonged depot retention formulation (DOG-IM4: high local cell uptake ku, lower kL)
    dog_model = RADModel(
        M0=30.0,
        L=0.5,
        D=2e-9,
        u=0.2e-4,
        ku=8e-5,  # high local uptake
        kL_peak=1e-4,
        sigma0=0.08,
    )
    dog_res = solve_rad_pde(dog_model, t_max_hours=24.0, n_x=101, n_t=300)

    # At 24h, MC3 should deliver significantly more mass to lymphatics than DOG-IM4
    assert mc3_res["M_lymph"][-1] > dog_res["M_lymph"][-1]
    # At 24h, DOG-IM4 should have more dose cleared locally by muscle tissue
    assert dog_res["M_cleared"][-1] > mc3_res["M_cleared"][-1]


def test_opposing_fluid_velocity():
    """Verify that opposing fluid velocity (u < 0) pushes particles toward x=0 and hinders lymphatic drainage."""
    # Forward velocity model
    fwd_model = RADModel(M0=30.0, L=0.5, D=5e-9, u=1.0e-4, ku=1e-5, kL_peak=3e-4)
    fwd_res = solve_rad_pde(fwd_model, t_max_hours=24.0, n_x=80, n_t=200)

    # Opposing velocity model (u < 0, flowing away from lymphatics)
    rev_model = RADModel(M0=30.0, L=0.5, D=5e-9, u=-1.0e-4, ku=1e-5, kL_peak=3e-4)
    rev_res = solve_rad_pde(rev_model, t_max_hours=24.0, n_x=80, n_t=200)

    # Mass conservation must still hold strictly even with u < 0
    tot_rev = rev_res["M_tissue"] + rev_res["M_cleared"] + rev_res["M_lymph"]
    assert np.allclose(tot_rev, 30.0, rtol=1e-10)

    # Lymphatic delivery with opposing flow must be drastically lower than forward flow
    assert rev_res["M_lymph"][-1] < 0.1 * fwd_res["M_lymph"][-1]


def test_dose_linearity_vs_saturation():
    """Verify that in linear model, fractional delivery is dose-invariant, whereas saturated uptake increases delivery."""
    # Linear model: Dose 10 ug vs Dose 100 ug
    mod_10 = RADModel(M0=10.0, L=0.5, D=5e-9, u=1.0e-4, ku=5e-5, kL_peak=3e-4)
    mod_100 = RADModel(M0=100.0, L=0.5, D=5e-9, u=1.0e-4, ku=5e-5, kL_peak=3e-4)

    res_10 = solve_rad_pde(mod_10, t_max_hours=24.0, n_x=80, n_t=200)
    res_100 = solve_rad_pde(mod_100, t_max_hours=24.0, n_x=80, n_t=200)

    # In linear model, fractions must be identical
    frac_10 = res_10["M_lymph"][-1] / 10.0
    frac_100 = res_100["M_lymph"][-1] / 100.0
    assert np.isclose(frac_10, frac_100, rtol=1e-4)

    # Saturated model: High dose saturates uptake receptors, allowing more fraction to escape
    mod_sat_10 = RADModel(M0=10.0, L=0.5, D=5e-9, u=1.0e-4, ku=5e-5, kL_peak=3e-4, km_uptake=50.0)
    mod_sat_100 = RADModel(M0=100.0, L=0.5, D=5e-9, u=1.0e-4, ku=5e-5, kL_peak=3e-4, km_uptake=50.0)

    res_sat_10 = solve_rad_pde(mod_sat_10, t_max_hours=24.0, n_x=80, n_t=200)
    res_sat_100 = solve_rad_pde(mod_sat_100, t_max_hours=24.0, n_x=80, n_t=200)

    frac_sat_10 = res_sat_10["M_lymph"][-1] / 10.0
    frac_sat_100 = res_sat_100["M_lymph"][-1] / 100.0
    assert frac_sat_100 > frac_sat_10, "Saturated uptake should permit higher fractional escape at high dose"


def test_spherical_mass_conservation():
    """Verify strict global mass conservation in 1D spherical coordinates with 1/r^2 radial flow."""
    M0 = 50.0  # ug
    model = RADModel(
        M0=M0,
        L=0.5,
        D=5e-9,
        u=1.0e-4,  # 1.0 um/s peak at r = sigma0
        ku=1e-5,
        kL_peak=5e-4,
        sigma0=0.1,
        alpha_L=1e-4,
        geometry="spherical",
        velocity_profile="radial_decay",
    )

    result = solve_rad_pde(model, t_max_hours=48.0, n_x=100, n_t=300)

    assert np.isclose(result["M_tissue"][0], M0, rtol=1e-10)
    assert np.isclose(result["M_cleared"][0], 0.0)
    assert np.isclose(result["M_lymph"][0], 0.0)

    total_mass = result["M_tissue"] + result["M_cleared"] + result["M_lymph"]
    max_mass_error = np.max(np.abs(total_mass - M0) / M0)
    assert max_mass_error < 1e-10, f"Spherical max mass error {max_mass_error:.2e} exceeds tolerance"


def test_spherical_pure_diffusion_analytical():
    """In 3D spherical pure diffusion, <r^2(t)> = <r^2(0)> + 6*D*t and c(r,t) matches 3D Gaussian."""
    D = 1e-6  # cm^2/s (fast enough for noticeable spreading in 200 s)
    sigma0 = 0.1  # cm
    M0 = 20.0
    t_sec = 200.0

    model = RADModel(
        M0=M0,
        L=1.5,  # wide sphere so outer boundary is negligible
        D=D,
        u=0.0,
        ku=0.0,
        kL_peak=0.0,
        alpha_L=0.0,
        sigma0=sigma0,
        geometry="spherical",
    )

    res = solve_rad_pde(model, t_max_hours=t_sec / 3600.0, n_x=150, n_t=200)
    r = res["x"]
    V = res["cell_volumes"]
    c0 = res["c"][0, :]
    c_end = res["c"][-1, :]

    # 3D mean-squared radius: <r^2> = sum(r^2 * c * V) / sum(c * V)
    r2_0 = np.sum((r**2) * c0 * V) / np.sum(c0 * V)
    r2_end = np.sum((r**2) * c_end * V) / np.sum(c_end * V)

    expected_delta_r2 = 6.0 * D * t_sec
    actual_delta_r2 = r2_end - r2_0
    assert np.isclose(actual_delta_r2, expected_delta_r2, rtol=0.05)

    # Compare concentration profile directly to 3D Gaussian analytic solution
    var_t = sigma0**2 + 2.0 * D * t_sec
    c_analytic = (M0 / ((2.0 * np.pi * var_t) ** 1.5)) * np.exp(-(r**2) / (2.0 * var_t))
    # Check relative L2 error across the profile
    rel_l2 = np.linalg.norm(c_end - c_analytic) / np.linalg.norm(c_analytic)
    assert rel_l2 < 0.03, f"3D spherical analytical L2 error {rel_l2:.4f} too high"


def test_spherical_radial_velocity_decay():
    """Verify radial_decay velocity profile goes to 0 at r=0, peaks at r=sigma0, and decays as 1/r^2."""
    sigma0 = 0.1
    u_peak = 2.0e-4
    model = RADModel(
        M0=30.0,
        L=0.5,
        D=5e-9,
        u=u_peak,
        sigma0=sigma0,
        geometry="spherical",
        velocity_profile="radial_decay",
    )
    res = solve_rad_pde(model, t_max_hours=1.0, n_x=100, n_t=10)
    u_faces = res["u_faces"]
    r_faces = res["r_faces"]

    # At r = 0, radial velocity must be 0
    assert np.isclose(u_faces[0], 0.0)
    # At r = sigma0 (index 20 since dr = 0.005, 20 * 0.005 = 0.1), u == u_peak
    idx_sigma = int(np.argmin(np.abs(r_faces - sigma0)))
    assert np.isclose(u_faces[idx_sigma], u_peak, rtol=1e-6)
    # At r = 2*sigma0 = 0.2, u == u_peak / 4
    idx_2sigma = int(np.argmin(np.abs(r_faces - 2.0 * sigma0)))
    assert np.isclose(u_faces[idx_2sigma], u_peak / 4.0, rtol=1e-6)
    # At r = L = 0.5 (5 * sigma0), u == u_peak / 25
    assert np.isclose(u_faces[-1], u_peak / 25.0, rtol=1e-6)


def test_spherical_opposing_velocity():
    """Verify opposing radial velocity (u < 0) in spherical coordinates conserves mass and suppresses drainage."""
    fwd = RADModel(M0=30.0, L=0.5, D=5e-9, u=1.0e-4, ku=1e-5, kL_peak=3e-4, geometry="spherical")
    rev = RADModel(M0=30.0, L=0.5, D=5e-9, u=-1.0e-4, ku=1e-5, kL_peak=3e-4, geometry="spherical")

    res_fwd = solve_rad_pde(fwd, t_max_hours=24.0, n_x=80, n_t=200)
    res_rev = solve_rad_pde(rev, t_max_hours=24.0, n_x=80, n_t=200)

    tot_rev = res_rev["M_tissue"] + res_rev["M_cleared"] + res_rev["M_lymph"]
    assert np.allclose(tot_rev, 30.0, rtol=1e-10)
    assert res_rev["M_lymph"][-1] < res_fwd["M_lymph"][-1]
