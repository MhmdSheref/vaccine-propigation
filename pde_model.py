"""1D Reaction-Advection-Diffusion (RAD) Mathematical Model for mRNA-LNP Transport.

Based on the biotransport formulation in:
"A Concise Mathematical Model of Locally Injected mRNA-LNP Transport to Draining Lymphatics"

Governing Equation:
    ∂c/∂t = D (∂²c/∂x²) - u (∂c/∂x) - ku*c - kL(x)*c

Boundary Conditions:
    At x = 0: -D ∂c/∂x + u c = 0 (symmetry / zero-flux at injection center)
    At x = L: -D ∂c/∂x = αL c (absorbing draining lymphatic boundary)

Mass Conservation:
    M0 = Mtissue(t) + Mcleared(t) + Mlymph(t)
"""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np


@dataclass
class RADModel:
    """Parameters for mRNA-LNP intramuscular transport to draining lymphatics."""

    # Total injected dose (ug)
    M0: float = 30.0

    # Domain length from injection site to draining lymphatic capillary (cm)
    L: float = 0.5

    # Effective diffusivity in muscle ECM (cm^2/s)
    D: float = 5.0e-9

    # Interstitial fluid drift velocity (cm/s)
    u: float = 1.0e-4  # 1.0 um/s = 1e-4 cm/s

    # Local cellular uptake rate by myocytes/macrophages (1/s)
    ku: float = 1.0e-5

    # Peak lymphatic transendothelial entry rate (1/s)
    kL_peak: float = 2.0e-4

    # Boundary transendothelial conductance at x=L (cm/s)
    alpha_L: float = 1.0e-4

    # Effective cross-sectional drainage area (cm^2)
    A: float = 1.0

    # Initial bolus spatial spread (standard deviation sigma0 in cm)
    sigma0: float = 0.08  # 0.8 mm = 0.08 cm

    # Lymphatic zone location (fraction of L where kL becomes active)
    lymph_start_fraction: float = 0.7

    # Half-saturation constant for cellular endocytosis (ug/cm^3)
    # Default is infinity (pure linear first-order kinetics)
    km_uptake: float = float("inf")


def calculate_dimensionless_numbers(
    D: float, u: float, ku: float, kL: float, L: float
) -> dict[str, float]:
    """Calculate the controlling dimensionless groups: Peclet and Damkohler numbers."""
    # Peclet number: advection vs diffusion
    pe = (u * L) / D if D > 0 else float("inf")

    # Damkohler number for uptake: cellular uptake vs diffusion
    dau = (ku * (L**2)) / D if D > 0 else float("inf")

    # Damkohler number for lymphatic entry: lymphatic absorption vs diffusion
    dal = (kL * (L**2)) / D if D > 0 else float("inf")

    return {
        "Pe": pe,
        "Dau": dau,
        "DaL": dal,
    }


def solve_tridiagonal(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Solve tridiagonal linear system A*x = d via Thomas algorithm in O(N).

    a: subdiagonal (length N, a[0] unused)
    b: main diagonal (length N)
    c: superdiagonal (length N, c[N-1] unused)
    d: right-hand side vector (length N)
    """
    n = len(d)
    cp = np.zeros(n)
    dp = np.zeros(n)

    # Forward elimination
    denom = b[0]
    cp[0] = c[0] / denom
    dp[0] = d[0] / denom

    for i in range(1, n):
        denom = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / denom if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / denom

    # Back substitution
    x = np.zeros(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]

    return x


def solve_rad_pde(
    model: RADModel,
    t_max_hours: float = 48.0,
    n_x: int = 150,
    n_t: int = 400,
    spatial_kL_transition_width: float = 0.05,
) -> dict[str, np.ndarray]:
    """Solve the 1D Reaction-Advection-Diffusion PDE using a conservative Finite Volume scheme.

    Uses an upwind advection + central diffusion discretization with implicit time integration,
    guaranteeing stability and strict conservation of total dose mass M0.
    """
    L = model.L
    dx = L / n_x
    x_centers = (np.arange(n_x) + 0.5) * dx

    t_max_seconds = t_max_hours * 3600.0
    dt = t_max_seconds / (n_t - 1)
    t_seconds = np.linspace(0.0, t_max_seconds, n_t)
    t_hours = t_seconds / 3600.0

    # Spatially distributed lymphatic entry profile kL(x)
    x_trans = model.lymph_start_fraction * L
    width = spatial_kL_transition_width * L
    kL_x = model.kL_peak / (1.0 + np.exp(-(x_centers - x_trans) / width))

    # Initial Gaussian condition normalized so sum(c * dx * A) == M0
    raw_gauss = np.exp(-(x_centers**2) / (2.0 * (model.sigma0**2)))
    integral_raw = np.sum(raw_gauss) * dx * model.A
    c0 = (model.M0 / integral_raw) * raw_gauss

    # Pre-allocate results array: c[time_step, spatial_cell]
    c = np.zeros((n_t, n_x))
    c[0, :] = c0

    # Mass tracking arrays
    m_tissue = np.zeros(n_t)
    m_cleared = np.zeros(n_t)
    m_lymph = np.zeros(n_t)

    m_tissue[0] = np.sum(c[0, :]) * dx * model.A
    m_cleared[0] = 0.0
    m_lymph[0] = 0.0

    # Matrix assembly for implicit time step: (I - dt * operator) c^{n+1} = c^n
    D = model.D
    u = model.u  # Can be positive (forward toward lymphatics) or negative (opposing)
    u_plus = max(u, 0.0)
    u_minus = min(u, 0.0)
    ku = model.ku
    km = model.km_uptake
    alpha_L = model.alpha_L

    # Flux coefficients with upwind flux splitting:
    # J_{i+1/2} = -D*(c_{i+1} - c_i)/dx + u_plus*c_i + u_minus*c_{i+1}
    diff_term = D / (dx**2)
    adv_plus = u_plus / dx
    adv_minus = u_minus / dx

    a = np.zeros(n_x)
    b = np.zeros(n_x)
    c_diag = np.zeros(n_x)

    for i in range(n_x):
        react = kL_x[i]

        if i == 0:
            # Left boundary J_{-1/2} = 0 (symmetry)
            # J_{1/2} = -D*(c_1 - c_0)/dx + u_plus*c_0 + u_minus*c_1
            # d c_0/dt = -J_{1/2}/dx - react*c_0
            b[i] = 1.0 + dt * (diff_term + adv_plus + react)
            c_diag[i] = -dt * (diff_term - adv_minus)
            a[i] = 0.0
        elif i == n_x - 1:
            # Right boundary J_{n_x - 1/2} = (alpha_L + u_plus) * c_{n_x - 1}
            # J_{n_x - 3/2} = -D*(c_{n-1} - c_{n-2})/dx + u_plus*c_{n-2} + u_minus*c_{n-1}
            a[i] = -dt * (diff_term + adv_plus)
            b[i] = 1.0 + dt * (diff_term - adv_minus + (alpha_L + u_plus) / dx + react)
            c_diag[i] = 0.0
        else:
            # Interior cells:
            a[i] = -dt * (diff_term + adv_plus)
            b[i] = 1.0 + dt * (2.0 * diff_term + adv_plus - adv_minus + react)
            c_diag[i] = -dt * (diff_term - adv_minus)

    # Time integration loop
    cum_cleared = 0.0
    cum_lymph = 0.0

    for n in range(1, n_t):
        rhs = c[n - 1, :].copy()
        
        # If uptake is linear (km is inf), we can incorporate ku directly into matrix b
        # If saturating (km is finite), we linearize ku_eff = ku / (1 + c_prev / km)
        if np.isinf(km):
            b_eff = b + dt * ku
            c_next = solve_tridiagonal(a, b_eff, c_diag, rhs)
            eff_ku_arr = np.full(n_x, ku)
        else:
            eff_ku_arr = ku / (1.0 + c[n - 1, :] / km)
            b_eff = b + dt * eff_ku_arr
            c_next = solve_tridiagonal(a, b_eff, c_diag, rhs)

        # Ensure non-negativity
        c_next = np.maximum(c_next, 0.0)
        c[n, :] = c_next

        # Exact discrete mass conservation matching the Backward Euler operator:
        step_cleared = np.sum(eff_ku_arr * c_next) * dx * model.A * dt
        boundary_flux = (alpha_L + u_plus) * c_next[-1]
        step_lymph = (np.sum(kL_x * c_next) * dx + boundary_flux) * model.A * dt

        cum_cleared += step_cleared
        cum_lymph += step_lymph

        m_tissue[n] = np.sum(c_next) * dx * model.A
        m_cleared[n] = cum_cleared
        m_lymph[n] = cum_lymph

    dim_nums = calculate_dimensionless_numbers(
        D=model.D, u=model.u, ku=model.ku, kL=model.kL_peak, L=model.L
    )

    return {
        "x": x_centers,
        "dx": dx,
        "t_hours": t_hours,
        "t_seconds": t_seconds,
        "c": c,
        "M_tissue": m_tissue,
        "M_cleared": m_cleared,
        "M_lymph": m_lymph,
        "kL_x": kL_x,
        "dim_nums": dim_nums,
        "model": model,
    }


def summarize_metrics(result: dict) -> dict[str, float]:
    """Calculate key pharmacokinetic summary metrics from simulation result."""
    m0 = result["model"].M0
    t_hours = result["t_hours"]
    m_lymph = result["M_lymph"]
    m_tissue = result["M_tissue"]
    m_cleared = result["M_cleared"]

    # Delivery fractions at standard timepoints
    def get_pct_at_hour(target_h: float) -> dict[str, float]:
        idx = int(np.argmin(np.abs(t_hours - target_h)))
        return {
            "lymph_pct": float(m_lymph[idx] / m0 * 100.0),
            "tissue_pct": float(m_tissue[idx] / m0 * 100.0),
            "cleared_pct": float(m_cleared[idx] / m0 * 100.0),
        }

    # Time to reach 25% and 50% lymphatic delivery
    t_25_idx = np.where(m_lymph >= 0.25 * m0)[0]
    t_25 = float(t_hours[t_25_idx[0]]) if len(t_25_idx) > 0 else float("inf")

    t_50_idx = np.where(m_lymph >= 0.50 * m0)[0]
    t_50 = float(t_50_idx[0]) if len(t_50_idx) > 0 else float("inf")

    return {
        "M0": m0,
        "at_6h": get_pct_at_hour(6.0),
        "at_24h": get_pct_at_hour(24.0),
        "at_48h": get_pct_at_hour(48.0),
        "t_25_hours": t_25,
        "t_50_hours": t_50,
        "final_lymph_pct": float(m_lymph[-1] / m0 * 100.0),
        "final_tissue_pct": float(m_tissue[-1] / m0 * 100.0),
        "final_cleared_pct": float(m_cleared[-1] / m0 * 100.0),
    }
