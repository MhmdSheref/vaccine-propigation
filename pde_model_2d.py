"""2D Non-Symmetric Anisotropic Reaction-Advection-Diffusion (RAD) Model for mRNA-LNP Transport.

Models a 2D skeletal muscle tissue plane (x, y) in [0, Lx] x [0, Ly] with:
  1. Anisotropic diffusion tensor (Dx != Dy): one axis (e.g., along muscle fibers)
     is easier to travel through than the perpendicular axis.
  2. Directional interstitial background flow: u = (u_x, u_y) at arbitrary angle.
  3. Discrete, non-symmetric lymphatic capillary vessels at specified (x, y) coordinates.
  4. Strict 4-pool mass conservation:
       M0 = Mtissue(t) + Mcleared(t) + Mlymph(t) + Mbypass(t)
     where Mbypass tracks nanoparticles that miss the discrete vessels and exit the plane.

Solved via conservative Finite-Volume Operator Splitting (Implicit X-sweep + Implicit Y-sweep)
using vectorized O(N) tridiagonal Thomas solvers in pure NumPy.
"""

from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np


@dataclass
class LymphaticVessel:
    """A discrete draining initial lymphatic vessel/basin in the 2D tissue plane."""

    x: float  # center x-coordinate (cm)
    y: float  # center y-coordinate (cm)
    radius: float = 0.08  # capture zone radius (cm)
    kL: float = 5.0e-4  # peak lymphatic absorption rate (1/s)


@dataclass
class RADModel2D:
    """Parameters for 2D anisotropic, non-symmetric mRNA-LNP transport."""

    # Total injected dose (ug)
    M0: float = 30.0

    # 2D muscle plane dimensions (cm) and effective slice thickness H (cm)
    Lx: float = 1.0  # 10 mm
    Ly: float = 1.0  # 10 mm
    H: float = 0.2  # 2 mm slice thickness

    # Anisotropic effective diffusivities (cm^2/s): Dx along fibers, Dy across fibers
    Dx: float = 1.0e-8
    Dy: float = 2.0e-9

    # Background interstitial fluid flow magnitude (cm/s) and direction (degrees)
    # 0 deg = +x, 90 deg = +y, 180 deg = -x, 270 deg = -y
    u_mag: float = 1.0e-4  # 1.0 um/s
    u_angle_deg: float = 0.0

    # Local cellular uptake rate (1/s) and optional Michaelis-Menten half-saturation (ug/cm^3)
    ku: float = 1.0e-5
    km_uptake: float = float("inf")

    # Initial Gaussian bolus center (x0, y0) and spread radius sigma0 (cm)
    x0: float = 0.30
    y0: float = 0.50
    sigma0: float = 0.08

    # Discrete draining lymphatic vessels in the plane
    vessels: list[LymphaticVessel] = field(
        default_factory=lambda: [LymphaticVessel(x=0.72, y=0.50, radius=0.08, kL=5.0e-4)]
    )

    # If True, downstream outer edges allow convective outflow (quantifying vessel bypass).
    # If False, all 4 outer edges are zero-flux reflecting boundaries.
    open_boundaries: bool = True

    @property
    def ux(self) -> float:
        return self.u_mag * float(np.cos(np.deg2rad(self.u_angle_deg)))

    @property
    def uy(self) -> float:
        return self.u_mag * float(np.sin(np.deg2rad(self.u_angle_deg)))


def _solve_tridiagonal_batch(
    a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray
) -> np.ndarray:
    """Solve a batch of tridiagonal systems along axis 0 in O(N).

    a, b, c: shape (N,) or (N, M)
    d: shape (N, M)
    Returns x of shape (N, M).
    """
    n, m = d.shape
    cp = np.empty((n, m), dtype=float)
    dp = np.empty((n, m), dtype=float)

    b0 = b[0]
    cp[0] = c[0] / b0
    dp[0] = d[0] / b0

    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        if i < n - 1:
            cp[i] = c[i] / denom
        else:
            cp[i] = 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom

    x = np.empty((n, m), dtype=float)
    x[n - 1] = dp[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]

    return x


def _build_1d_sweep_matrix(
    n: int, d_step: float, dt: float, D: float, u: float, open_boundaries: bool
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build conservative 1D upwind+central Backward Euler tridiagonal matrix (I - dt*L)."""
    u_plus = max(u, 0.0)
    u_minus = min(u, 0.0)  # <= 0

    diff = D / (d_step**2)
    adv_plus = u_plus / d_step
    adv_minus = u_minus / d_step  # <= 0

    a = np.zeros(n, dtype=float)
    b = np.zeros(n, dtype=float)
    c = np.zeros(n, dtype=float)

    for i in range(n):
        b_val = 1.0
        # Left face i (internal if i > 0)
        if i > 0:
            a[i] = -dt * (diff + adv_plus)
            b_val += dt * (diff - adv_minus)
        elif open_boundaries and u_minus < 0.0:
            # Left outer convective outflow: flux out = (-u_minus) * c_0
            b_val += dt * (-adv_minus)

        # Right face i+1 (internal if i < n - 1)
        if i < n - 1:
            b_val += dt * (diff + adv_plus)
            c[i] = -dt * (diff - adv_minus)
        elif open_boundaries and u_plus > 0.0:
            # Right outer convective outflow: flux out = u_plus * c_{n-1}
            b_val += dt * adv_plus

        b[i] = b_val

    return a, b, c


def solve_rad_2d(
    model: RADModel2D,
    t_max_hours: float = 48.0,
    n_x: int = 50,
    n_y: int = 50,
    n_t: int = 160,
) -> dict[str, np.ndarray]:
    """Solve the 2D anisotropic RAD PDE using conservative implicit X/Y operator splitting."""
    dx = model.Lx / n_x
    dy = model.Ly / n_y
    dV = dx * dy * model.H

    x_centers = (np.arange(n_x, dtype=float) + 0.5) * dx
    y_centers = (np.arange(n_y, dtype=float) + 0.5) * dy
    X, Y = np.meshgrid(x_centers, y_centers, indexing="ij")

    t_max_seconds = t_max_hours * 3600.0
    dt = t_max_seconds / (n_t - 1)
    t_seconds = np.linspace(0.0, t_max_seconds, n_t)
    t_hours = t_seconds / 3600.0

    # Build 2D spatial lymphatic absorption map kL(x, y) from discrete vessels
    kL_2d = np.zeros((n_x, n_y), dtype=float)
    for v in model.vessels:
        dist = np.sqrt((X - v.x) ** 2 + (Y - v.y) ** 2)
        # Smooth super-Gaussian vessel capture disk (sharp edge over ~15% of radius)
        edge = max(0.15 * v.radius, 0.5 * min(dx, dy))
        kL_2d += v.kL / (1.0 + np.exp((dist - v.radius) / edge))

    # Initial 2D Gaussian bolus normalized so sum(c * dV) == M0 exactly
    raw_gauss = np.exp(-((X - model.x0) ** 2 + (Y - model.y0) ** 2) / (2.0 * (model.sigma0**2)))
    c0 = (model.M0 / (np.sum(raw_gauss) * dV)) * raw_gauss

    # Allocate storage: c[t, ix, iy]
    c_hist = np.zeros((n_t, n_x, n_y), dtype=float)
    c_hist[0] = c0

    m_tissue = np.zeros(n_t, dtype=float)
    m_cleared = np.zeros(n_t, dtype=float)
    m_lymph = np.zeros(n_t, dtype=float)
    m_bypass = np.zeros(n_t, dtype=float)
    m_tissue[0] = np.sum(c0) * dV

    ux = model.ux
    uy = model.uy
    ux_plus, ux_minus = max(ux, 0.0), min(ux, 0.0)
    uy_plus, uy_minus = max(uy, 0.0), min(uy, 0.0)

    # Build X-sweep and Y-sweep 1D tridiagonal operators
    ax, bx, cx = _build_1d_sweep_matrix(n_x, dx, dt, model.Dx, ux, model.open_boundaries)
    ay, by_base, cy = _build_1d_sweep_matrix(n_y, dy, dt, model.Dy, uy, model.open_boundaries)

    # Pre-broadcast static Y-sweep diagonals to shape (n_y, n_x) for batch solving
    ay_2d = np.broadcast_to(ay[:, None], (n_y, n_x))
    cy_2d = np.broadcast_to(cy[:, None], (n_y, n_x))
    by_base_2d = by_base[:, None] + dt * kL_2d.T  # shape (n_y, n_x)

    ku = model.ku
    km = model.km_uptake
    cum_cleared = 0.0
    cum_lymph = 0.0
    cum_bypass = 0.0

    for n in range(1, n_t):
        c_prev = c_hist[n - 1]

        # Step 1: Implicit X-sweep across all n_y rows simultaneously (shape n_x x n_y)
        c_star = _solve_tridiagonal_batch(ax, bx, cx, c_prev)
        c_star = np.maximum(c_star, 0.0)

        # Outflow across X boundaries during X-sweep
        step_bypass = 0.0
        if model.open_boundaries:
            if ux_minus < 0.0:
                step_bypass += np.sum((-ux_minus) * c_star[0, :]) * dy * model.H * dt
            if ux_plus > 0.0:
                step_bypass += np.sum(ux_plus * c_star[-1, :]) * dy * model.H * dt

        # Step 2: Implicit Y-sweep + Reaction across all n_x columns (transpose to n_y x n_x)
        if np.isinf(km):
            eff_ku = ku
            by_eff = by_base_2d + dt * ku
        else:
            eff_ku = ku / (1.0 + c_star / km)
            by_eff = by_base_2d + dt * eff_ku.T

        c_next_T = _solve_tridiagonal_batch(ay_2d, by_eff, cy_2d, c_star.T)
        c_next = np.maximum(c_next_T.T, 0.0)
        c_hist[n] = c_next

        # Outflow across Y boundaries during Y-sweep
        if model.open_boundaries:
            if uy_minus < 0.0:
                step_bypass += np.sum((-uy_minus) * c_next[:, 0]) * dx * model.H * dt
            if uy_plus > 0.0:
                step_bypass += np.sum(uy_plus * c_next[:, -1]) * dx * model.H * dt

        step_cleared = np.sum(eff_ku * c_next) * dV * dt
        step_lymph = np.sum(kL_2d * c_next) * dV * dt

        cum_cleared += step_cleared
        cum_lymph += step_lymph
        cum_bypass += step_bypass

        m_tissue[n] = np.sum(c_next) * dV
        m_cleared[n] = cum_cleared
        m_lymph[n] = cum_lymph
        m_bypass[n] = cum_bypass

    # Dimensionless numbers for the 2D anisotropic plane
    L_ref = 0.5 * (model.Lx + model.Ly)
    D_geo = np.sqrt(max(model.Dx * model.Dy, 1e-30))
    dim_nums = {
        "Pe_x": (ux * model.Lx) / model.Dx if model.Dx > 0 else float("inf"),
        "Pe_y": (uy * model.Ly) / model.Dy if model.Dy > 0 else float("inf"),
        "anisotropy_ratio": model.Dx / model.Dy if model.Dy > 0 else float("inf"),
        "Dau": (ku * (L_ref**2)) / D_geo if D_geo > 0 else float("inf"),
    }

    return {
        "x": x_centers,
        "y": y_centers,
        "dx": dx,
        "dy": dy,
        "t_hours": t_hours,
        "t_seconds": t_seconds,
        "c": c_hist,
        "kL_2d": kL_2d,
        "M_tissue": m_tissue,
        "M_cleared": m_cleared,
        "M_lymph": m_lymph,
        "M_bypass": m_bypass,
        "dim_nums": dim_nums,
        "model": model,
    }
