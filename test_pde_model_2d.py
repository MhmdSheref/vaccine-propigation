"""Tests for the 2D Non-Symmetric Anisotropic Reaction-Advection-Diffusion (RAD) model.

Tests verify:
1. Strict 4-pool mass conservation: Mtissue + Mcleared + Mlymph + Mbypass == M0.
2. Exact 2D anisotropic Gaussian diffusion: dVar_x / dVar_y == Dx / Dy.
3. Directional flow alignment vs. cross-flow and opposing flow (vessel capture vs. bypass).
4. Anisotropy effect (easier travel along x vs. y) on off-axis lymphatic delivery.
5. Pure local decay limit.
"""

import numpy as np
import pytest
from pde_model_2d import RADModel2D, LymphaticVessel, solve_rad_2d


def test_2d_mass_conservation():
    """Verify strict 4-pool mass conservation with oblique flow and an off-axis lymphatic vessel."""
    M0 = 30.0  # ug
    model = RADModel2D(
        M0=M0,
        Lx=1.0,  # 10 mm
        Ly=1.0,  # 10 mm
        Dx=1.0e-8,  # easier travel along x (muscle fibers)
        Dy=2.0e-9,  # 5x harder transverse across fibers
        u_mag=1.0e-4,  # 1.0 um/s
        u_angle_deg=25.0,  # oblique background flow
        ku=1.0e-5,
        sigma0=0.08,
        x0=0.30,
        y0=0.50,
        vessels=[LymphaticVessel(x=0.70, y=0.60, radius=0.08, kL=5.0e-4)],
        open_boundaries=True,
    )

    res = solve_rad_2d(model, t_max_hours=24.0, n_x=50, n_y=50, n_t=120)

    assert np.isclose(res["M_tissue"][0], M0, rtol=1e-10)
    assert np.isclose(res["M_cleared"][0], 0.0)
    assert np.isclose(res["M_lymph"][0], 0.0)
    assert np.isclose(res["M_bypass"][0], 0.0)

    total = res["M_tissue"] + res["M_cleared"] + res["M_lymph"] + res["M_bypass"]
    max_err = np.max(np.abs(total - M0) / M0)
    assert max_err < 1e-10, f"2D max relative mass error {max_err:.2e} exceeds tolerance"


def test_2d_anisotropic_diffusion_analytical():
    """Pure anisotropic diffusion (Dx = 5*Dy) turns a circular bolus into an ellipse with dVar_x/dVar_y == 5."""
    Dx = 2.0e-6  # cm^2/s
    Dy = 0.4e-6  # cm^2/s (5x slower along y)
    t_sec = 200.0

    model = RADModel2D(
        M0=20.0,
        Lx=2.0,
        Ly=2.0,
        Dx=Dx,
        Dy=Dy,
        u_mag=0.0,
        u_angle_deg=0.0,
        ku=0.0,
        sigma0=0.12,
        x0=1.0,
        y0=1.0,
        vessels=[],
        open_boundaries=False,
    )

    res = solve_rad_2d(model, t_max_hours=t_sec / 3600.0, n_x=81, n_y=81, n_t=100)
    X, Y = np.meshgrid(res["x"], res["y"], indexing="ij")
    c0 = res["c"][0]
    c_end = res["c"][-1]

    var_x0 = np.sum(((X - 1.0) ** 2) * c0) / np.sum(c0)
    var_y0 = np.sum(((Y - 1.0) ** 2) * c0) / np.sum(c0)
    var_x1 = np.sum(((X - 1.0) ** 2) * c_end) / np.sum(c_end)
    var_y1 = np.sum(((Y - 1.0) ** 2) * c_end) / np.sum(c_end)

    dvar_x = var_x1 - var_x0
    dvar_y = var_y1 - var_y0

    assert np.isclose(dvar_x, 2.0 * Dx * t_sec, rtol=0.05)
    assert np.isclose(dvar_y, 2.0 * Dy * t_sec, rtol=0.05)
    assert np.isclose(dvar_x / dvar_y, Dx / Dy, rtol=0.05)


def test_2d_directional_flow_capture_vs_bypass():
    """Flow aimed directly at the vessel captures far more LNP than perpendicular cross-flow or opposing flow."""
    vessel = [LymphaticVessel(x=0.70, y=0.50, radius=0.09, kL=8.0e-4)]
    common = dict(
        M0=30.0,
        Lx=1.0,
        Ly=1.0,
        Dx=5.0e-9,
        Dy=1.0e-9,
        u_mag=1.2e-4,  # 1.2 um/s
        ku=5.0e-6,
        sigma0=0.07,
        x0=0.30,
        y0=0.50,
        vessels=vessel,
        open_boundaries=True,
    )

    # 0 deg: aimed directly from (0.3, 0.5) toward vessel at (0.7, 0.5)
    res_aligned = solve_rad_2d(RADModel2D(u_angle_deg=0.0, **common), t_max_hours=24.0, n_x=50, n_y=50, n_t=120)
    # 90 deg: perpendicular cross-flow (misses the vessel!)
    res_cross = solve_rad_2d(RADModel2D(u_angle_deg=90.0, **common), t_max_hours=24.0, n_x=50, n_y=50, n_t=120)
    # 180 deg: opposing flow (away from vessel!)
    res_opposing = solve_rad_2d(RADModel2D(u_angle_deg=180.0, **common), t_max_hours=24.0, n_x=50, n_y=50, n_t=120)

    assert res_aligned["M_lymph"][-1] > 3.0 * res_cross["M_lymph"][-1]
    assert res_aligned["M_lymph"][-1] > 5.0 * res_opposing["M_lymph"][-1]
    # Cross-flow should produce substantial vessel bypass (particles drifting off the top edge)
    assert res_cross["M_bypass"][-1] > res_aligned["M_bypass"][-1]


def test_2d_anisotropy_direction_matters():
    """With zero flow, a vessel along x receives much more mass when Dx >> Dy than when Dy >> Dx."""
    vessel_on_x = [LymphaticVessel(x=0.70, y=0.50, radius=0.08, kL=5.0e-4)]
    common = dict(
        M0=30.0,
        Lx=1.0,
        Ly=1.0,
        u_mag=0.0,
        u_angle_deg=0.0,
        ku=5.0e-6,
        sigma0=0.08,
        x0=0.50,
        y0=0.50,
        vessels=vessel_on_x,
        open_boundaries=False,
    )

    res_easy_x = solve_rad_2d(RADModel2D(Dx=2.0e-7, Dy=2.0e-8, **common), t_max_hours=24.0, n_x=45, n_y=45, n_t=100)
    res_easy_y = solve_rad_2d(RADModel2D(Dx=2.0e-8, Dy=2.0e-7, **common), t_max_hours=24.0, n_x=45, n_y=45, n_t=100)

    assert res_easy_x["M_lymph"][-1] > 2.0 * res_easy_y["M_lymph"][-1]


def test_2d_pure_decay():
    """With no flow, negligible diffusion, and no vessels, total tissue mass decays as exp(-ku * t)."""
    ku = 2.0e-5
    model = RADModel2D(
        M0=15.0,
        Lx=1.0,
        Ly=1.0,
        Dx=1e-12,
        Dy=1e-12,
        u_mag=0.0,
        ku=ku,
        sigma0=0.1,
        x0=0.5,
        y0=0.5,
        vessels=[],
        open_boundaries=False,
    )
    res = solve_rad_2d(model, t_max_hours=10.0, n_x=25, n_y=25, n_t=100)
    expected = np.exp(-ku * res["t_seconds"])
    actual = res["M_tissue"] / res["M_tissue"][0]
    assert np.allclose(actual, expected, rtol=0.03)
