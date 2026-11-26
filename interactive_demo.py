"""Interactive Python Demo for the mRNA-LNP Intramuscular Transport Mathematical Model.

Visualizes the 1D Reaction-Advection-Diffusion (RAD) equation:
  ∂c/∂t = D ∂²c/∂x² - u ∂c/∂x - ku*c - kL(x)*c

Features:
  - Interactive parameter sliders for D, u, ku, kL, sigma0, M0.
  - Interactive time-scrubbing slider (0 to 168 hours / 7 days).
  - Play / Pause animation loop.
  - Preset buttons for benchmark formulations (MC3 vs DOG-IM4) and physical regimes.
  - Live calculations of dimensionless numbers: Peclet (Pe) and Damkohler (Dau, DaL).
  - Multi-compartment mass conservation tracking: Mtissue(t) + Mcleared(t) + Mlymph(t) == M0.
"""

from __future__ import annotations
import sys
import argparse
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, Button, RadioButtons
from pde_model import RADModel, solve_rad_pde, calculate_dimensionless_numbers, summarize_metrics


class InteractiveRADApp:
    def __init__(self, fig=None):
        self.fig = fig if fig is not None else plt.figure(figsize=(15, 9))
        self.fig.canvas.manager.set_window_title(
            "mRNA-LNP Biotransport to Draining Lymphatics - Interactive Demo"
        )

        # Default model parameters
        self.current_model = RADModel(
            M0=30.0,
            L=0.5,
            D=5.0e-9,
            u=1.0e-4,  # 1 um/s
            ku=1.0e-5,
            kL_peak=3.0e-4,
            alpha_L=1.0e-4,
            A=1.0,
            sigma0=0.08,  # 0.8 mm
        )

        self.t_max_hours = 72.0
        self.n_x = 120
        self.n_t = 300
        self.current_t_idx = 0
        self.is_playing = False
        self.timer = None

        # Solve initial PDE solution
        self.solve_current_model()

        # Set up plot layouts
        self.setup_ui()
        self.update_plots()

    def solve_current_model(self):
        """Re-solve the PDE with current parameters."""
        self.result = solve_rad_pde(
            self.current_model,
            t_max_hours=self.t_max_hours,
            n_x=self.n_x,
            n_t=self.n_t,
        )
        self.metrics = summarize_metrics(self.result)

    def setup_ui(self):
        """Create axes, plots, sliders, and buttons."""
        self.fig.clf()
        plt.subplots_adjust(left=0.07, bottom=0.30, right=0.96, top=0.93, wspace=0.28, hspace=0.32)

        # Main Title
        self.fig.suptitle(
            "1D Reaction–Advection–Diffusion Transport of Intramuscular mRNA-LNPs",
            fontsize=15,
            fontweight="bold",
            y=0.98,
        )

        # Axes
        self.ax_spatial = plt.subplot(2, 2, 1)
        self.ax_mass = plt.subplot(2, 2, 2)
        self.ax_regime = plt.subplot(2, 2, 3)
        self.ax_metrics = plt.subplot(2, 2, 4)

        # Controls area setup
        # Slider positions
        slider_left = 0.10
        slider_width = 0.35
        slider_height = 0.022
        v_gap = 0.035

        # Row 1: D and u
        ax_logD = plt.axes([slider_left, 0.22, slider_width, slider_height])
        ax_u = plt.axes([slider_left, 0.22 - v_gap, slider_width, slider_height])

        # Row 2: ku and kL
        ax_logku = plt.axes([slider_left, 0.22 - 2 * v_gap, slider_width, slider_height])
        ax_logkL = plt.axes([slider_left, 0.22 - 3 * v_gap, slider_width, slider_height])

        # Row 3: sigma0 and M0
        ax_sigma = plt.axes([slider_left, 0.22 - 4 * v_gap, slider_width, slider_height])
        ax_m0 = plt.axes([slider_left, 0.22 - 5 * v_gap, slider_width, slider_height])

        # Time scrubber slider (spans center)
        ax_time = plt.axes([0.55, 0.22, 0.38, slider_height])

        # Interactive widgets
        self.slider_logD = Slider(
            ax_logD, "log₁₀(D) [cm²/s]", -10.0, -7.0, valinit=np.log10(self.current_model.D)
        )
        self.slider_u = Slider(
            ax_u, "Velocity u [µm/s]", 0.0, 3.0, valinit=self.current_model.u * 1e4
        )
        self.slider_logku = Slider(
            ax_logku, "log₁₀(kᵤ) [s⁻¹]", -7.0, -3.0, valinit=np.log10(self.current_model.ku)
        )
        self.slider_logkL = Slider(
            ax_logkL, "log₁₀(k_L) [s⁻¹]", -6.0, -2.0, valinit=np.log10(self.current_model.kL_peak)
        )
        self.slider_sigma = Slider(
            ax_sigma, "Bolus σ₀ [mm]", 0.2, 2.0, valinit=self.current_model.sigma0 * 10.0
        )
        self.slider_m0 = Slider(
            ax_m0, "Dose M₀ [µg]", 10.0, 100.0, valinit=self.current_model.M0
        )
        self.slider_time = Slider(
            ax_time, "Time [hours]", 0.0, self.t_max_hours, valinit=0.0
        )

        # Buttons on bottom right
        btn_y = 0.15
        btn_w = 0.085
        btn_h = 0.035
        self.ax_btn_play = plt.axes([0.55, btn_y, btn_w, btn_h])
        self.ax_btn_mc3 = plt.axes([0.65, btn_y, btn_w, btn_h])
        self.ax_btn_dog = plt.axes([0.75, btn_y, btn_w, btn_h])
        self.ax_btn_reset = plt.axes([0.85, btn_y, btn_w, btn_h])

        self.btn_play = Button(self.ax_btn_play, "▶ Play", color="#e8f5e9", hovercolor="#c8e6c9")
        self.btn_mc3 = Button(self.ax_btn_mc3, "Preset: MC3", color="#e3f2fd", hovercolor="#bbdefb")
        self.btn_dog = Button(self.ax_btn_dog, "Preset: DOG-IM4", color="#fff3e0", hovercolor="#ffe0b2")
        self.btn_reset = Button(self.ax_btn_reset, "Reset", color="#f5f5f5", hovercolor="#eeeeee")

        # Connect events
        self.slider_logD.on_changed(self.on_param_change)
        self.slider_u.on_changed(self.on_param_change)
        self.slider_logku.on_changed(self.on_param_change)
        self.slider_logkL.on_changed(self.on_param_change)
        self.slider_sigma.on_changed(self.on_param_change)
        self.slider_m0.on_changed(self.on_param_change)
        self.slider_time.on_changed(self.on_time_change)

        self.btn_play.on_clicked(self.toggle_play)
        self.btn_mc3.on_clicked(self.load_mc3_preset)
        self.btn_dog.on_clicked(self.load_dog_preset)
        self.btn_reset.on_clicked(self.reset_defaults)

    def on_param_change(self, val=None):
        """Update model parameters from sliders and re-solve."""
        self.current_model.D = 10 ** self.slider_logD.val
        self.current_model.u = self.slider_u.val * 1e-4  # um/s to cm/s
        self.current_model.ku = 10 ** self.slider_logku.val
        self.current_model.kL_peak = 10 ** self.slider_logkL.val
        self.current_model.sigma0 = self.slider_sigma.val / 10.0  # mm to cm
        self.current_model.M0 = self.slider_m0.val

        self.solve_current_model()
        self.update_plots()

    def on_time_change(self, val):
        """Update current time index from scrubber."""
        t_target = self.slider_time.val
        t_arr = self.result["t_hours"]
        self.current_t_idx = int(np.argmin(np.abs(t_arr - t_target)))
        self.update_time_marker_only()

    def toggle_play(self, event=None):
        """Toggle animation playback."""
        self.is_playing = not self.is_playing
        if self.is_playing:
            self.btn_play.label.set_text("⏸ Pause")
            self.start_animation()
        else:
            self.btn_play.label.set_text("▶ Play")
            self.stop_animation()
        self.fig.canvas.draw_idle()

    def start_animation(self):
        """Create a timer for animation loop."""
        if self.timer is None:
            self.timer = self.fig.canvas.new_timer(interval=50)
            self.timer.add_callback(self.advance_frame)
        self.timer.start()

    def stop_animation(self):
        """Stop animation timer."""
        if self.timer is not None:
            self.timer.stop()

    def advance_frame(self):
        """Step to next time frame."""
        if not self.is_playing:
            return
        self.current_t_idx = (self.current_t_idx + 2) % len(self.result["t_hours"])
        curr_t = self.result["t_hours"][self.current_t_idx]
        self.slider_time.set_val(curr_t)

    def load_mc3_preset(self, event=None):
        """Load benchmark fast-draining MC3 formulation parameters."""
        self.slider_logD.set_val(np.log10(5.0e-9))
        self.slider_u.set_val(1.2)  # 1.2 um/s
        self.slider_logku.set_val(np.log10(2.0e-6))  # low uptake
        self.slider_logkL.set_val(np.log10(5.0e-4))  # rapid lymphatic drainage
        self.slider_sigma.set_val(0.8)

    def load_dog_preset(self, event=None):
        """Load prolonged retention DOG-IM4 formulation parameters."""
        self.slider_logD.set_val(np.log10(2.5e-9))
        self.slider_u.set_val(0.3)  # slow convective drift
        self.slider_logku.set_val(np.log10(6.0e-5))  # strong depot entrapment
        self.slider_logkL.set_val(np.log10(8.0e-5))
        self.slider_sigma.set_val(0.8)

    def reset_defaults(self, event=None):
        """Reset to baseline parameters."""
        self.slider_logD.set_val(-8.3)
        self.slider_u.set_val(1.0)
        self.slider_logku.set_val(-5.0)
        self.slider_logkL.set_val(-3.5)
        self.slider_sigma.set_val(0.8)
        self.slider_m0.set_val(30.0)
        self.slider_time.set_val(0.0)

    def update_time_marker_only(self):
        """Fast update when only time is scrubbed."""
        t_hours = self.result["t_hours"]
        x_mm = self.result["x"] * 10.0  # cm to mm
        c_curr = self.result["c"][self.current_t_idx, :]

        self.line_c_current.set_ydata(c_curr)
        self.title_spatial.set_text(
            f"LNP Concentration Profile at t = {t_hours[self.current_t_idx]:.1f} h"
        )
        self.line_time_marker.set_xdata([t_hours[self.current_t_idx], t_hours[self.current_t_idx]])

        # Update dynamic percentage annotations
        m0 = self.current_model.M0
        m_tis = self.result["M_tissue"][self.current_t_idx]
        m_clr = self.result["M_cleared"][self.current_t_idx]
        m_lym = self.result["M_lymph"][self.current_t_idx]

        self.txt_mass_status.set_text(
            f"At {t_hours[self.current_t_idx]:.1f}h:  "
            f"Depot: {m_tis/m0*100:.1f}% | "
            f"Uptake: {m_clr/m0*100:.1f}% | "
            f"Lymphatics: {m_lym/m0*100:.1f}%"
        )
        self.fig.canvas.draw_idle()

    def update_plots(self):
        """Full redraw of all panels when parameters change."""
        res = self.result
        x_mm = res["x"] * 10.0
        L_mm = self.current_model.L * 10.0
        t_hours = res["t_hours"]
        m0 = self.current_model.M0

        # --- Panel 1: Spatial Concentration c(x, t) ---
        self.ax_spatial.clear()
        c0 = res["c"][0, :]
        c_curr = res["c"][self.current_t_idx, :]

        # Initial bolus reference
        self.ax_spatial.plot(
            x_mm, c0, color="#78909c", linestyle="--", linewidth=1.5, label="Bolus t = 0 h"
        )
        (self.line_c_current,) = self.ax_spatial.plot(
            x_mm, c_curr, color="#1976d2", linewidth=2.5, label="Current c(x, t)"
        )

        # Highlight lymphatic absorption zone near x = L
        x_lymph_start = self.current_model.lymph_start_fraction * L_mm
        self.ax_spatial.axvspan(
            x_lymph_start, L_mm, color="#a5d6a7", alpha=0.35, label="Lymphatic Absorption Basin"
        )

        self.title_spatial = self.ax_spatial.set_title(
            f"LNP Concentration Profile at t = {t_hours[self.current_t_idx]:.1f} h",
            fontsize=11,
            fontweight="bold",
        )
        self.ax_spatial.set_xlabel("Tissue Depth x [mm] (Injection = 0 mm → Lymphatic = 5 mm)")
        self.ax_spatial.set_ylabel("Concentration c [µg/cm³]")
        self.ax_spatial.set_xlim(0.0, L_mm)
        self.ax_spatial.set_ylim(0.0, max(np.max(c0) * 1.05, 1.0))
        self.ax_spatial.grid(True, linestyle=":", alpha=0.6)
        self.ax_spatial.legend(loc="upper right", fontsize=8)

        # --- Panel 2: Three-Compartment Mass Balance ---
        self.ax_mass.clear()
        self.ax_mass.plot(
            t_hours, res["M_tissue"], color="#1e88e5", linewidth=2.0, label="Mtissue: Muscle Depot"
        )
        self.ax_mass.plot(
            t_hours, res["M_cleared"], color="#e53935", linewidth=2.0, label="Mcleared: Local Uptake"
        )
        self.ax_mass.plot(
            t_hours, res["M_lymph"], color="#43a047", linewidth=2.2, label="Mlymph: Draining Lymph"
        )

        total_mass = res["M_tissue"] + res["M_cleared"] + res["M_lymph"]
        self.ax_mass.plot(
            t_hours, total_mass, color="#212121", linestyle=":", linewidth=1.8, label="Total Mass (M₀)"
        )

        # Vertical line for current time
        self.line_time_marker = self.ax_mass.axvline(
            t_hours[self.current_t_idx], color="#ff9800", linestyle="-", linewidth=1.8
        )

        self.ax_mass.set_title("Mass Partitioning vs Elapsed Time (Eq. 5)", fontsize=11, fontweight="bold")
        self.ax_mass.set_xlabel("Time Elapsed [hours]")
        self.ax_mass.set_ylabel("mRNA Mass [µg]")
        self.ax_mass.set_xlim(0.0, self.t_max_hours)
        self.ax_mass.set_ylim(0.0, m0 * 1.08)
        self.ax_mass.grid(True, linestyle=":", alpha=0.6)
        self.ax_mass.legend(loc="center right", fontsize=8)

        self.txt_mass_status = self.ax_mass.text(
            0.03,
            0.08,
            f"At {t_hours[self.current_t_idx]:.1f}h:  "
            f"Depot: {res['M_tissue'][self.current_t_idx]/m0*100:.1f}% | "
            f"Uptake: {res['M_cleared'][self.current_t_idx]/m0*100:.1f}% | "
            f"Lymphatics: {res['M_lymph'][self.current_t_idx]/m0*100:.1f}%",
            transform=self.ax_mass.transAxes,
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="#ffffff", ec="#bdbdbd"),
        )

        # --- Panel 3: Dimensionless Regime Meter (Pe, Dau, DaL) ---
        self.ax_regime.clear()
        dim = res["dim_nums"]
        pe = dim["Pe"]
        dau = dim["Dau"]
        dal = dim["DaL"]

        labels = ["Péclet (Pe)", "Uptake Damköhler (Daᵤ)", "Lymphatic Damköhler (Da_L)"]
        values = [pe, dau, dal]
        log_vals = [np.log10(max(v, 1e-3)) for v in values]
        colors = ["#3949ab", "#d81b60", "#00897b"]

        y_pos = np.arange(len(labels))
        bars = self.ax_regime.barh(y_pos, log_vals, color=colors, height=0.45)
        self.ax_regime.axvline(0.0, color="#424242", linestyle="--", linewidth=1.2)  # value = 1.0 line

        self.ax_regime.set_yticks(y_pos)
        self.ax_regime.set_yticklabels(labels, fontsize=9, fontweight="bold")
        self.ax_regime.set_xlabel("log₁₀(Dimensionless Number) [0 corresponds to Ratio = 1.0]")
        self.ax_regime.set_xlim(-2.5, 4.5)
        self.ax_regime.set_title("Dimensionless Regime Controlling Numbers (Sec. 5)", fontsize=11, fontweight="bold")
        self.ax_regime.grid(True, axis="x", linestyle=":", alpha=0.6)

        # Annotate actual values on bars
        for idx, (b, val) in enumerate(zip(bars, values)):
            self.ax_regime.text(
                b.get_width() + 0.15,
                b.get_y() + 0.12,
                f"{val:.1f}",
                va="center",
                fontsize=8.5,
                fontweight="bold",
            )

        # Regime diagnostic text
        if pe > 10.0:
            pe_desc = "Advection-Dominated (Pe ≫ 1)"
        elif pe < 0.1:
            pe_desc = "Diffusion-Dominated (Pe ≪ 1)"
        else:
            pe_desc = "Coupled Convective-Diffusive (Pe ≈ 1)"

        if dau > 1.0:
            da_desc = "Depot-Trapping Favored (Daᵤ > 1)"
        else:
            da_desc = "Rapid Interstitial Transit Favored (Daᵤ < 1)"

        self.ax_regime.text(
            0.05,
            0.10,
            f"Transport Regime: {pe_desc}\nFate Dynamic: {da_desc}",
            transform=self.ax_regime.transAxes,
            fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.4", fc="#f5f5f5", ec="#e0e0e0"),
        )

        # --- Panel 4: Pharmacokinetic Summary Metrics Card ---
        self.ax_metrics.clear()
        self.ax_metrics.axis("off")
        m = self.metrics

        t50_str = "N/A" if np.isinf(m["t_50_hours"]) else f"{m['t_50_hours']:.1f} h"
        metrics_text = (
            f"BIOTRANSPORT PHARMACOKINETIC SUMMARY\n"
            f"━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n"
            f"Total Dose Injected (M₀):      {m['M0']:.1f} µg\n"
            f"Initial Bolus Spread (σ₀):     {self.current_model.sigma0 * 10:.2f} mm\n"
            f"Drainage Distance (L):          {self.current_model.L * 10:.1f} mm\n\n"
            f"Lymphatic Delivery Milestones:\n"
            f"  • At 6 Hours:                 {m['at_6h']['lymph_pct']:.1f}% of dose\n"
            f"  • At 24 Hours:                {m['at_24h']['lymph_pct']:.1f}% of dose\n"
            f"  • At 48 Hours:                {m['at_48h']['lymph_pct']:.1f}% of dose\n"
            f"  • Final End Delivery (72h):   {m['final_lymph_pct']:.1f}%\n\n"
            f"Fate Breakdown at 72h:\n"
            f"  • Absorbed by Lymphatics:    {m['final_lymph_pct']:.1f}%\n"
            f"  • Retained in Muscle Depot:  {m['final_tissue_pct']:.1f}%\n"
            f"  • Cleared by Local Cells:    {m['final_cleared_pct']:.1f}%\n"
            f"  • Transit T₅₀ (50% delivery): {t50_str}\n"
            f"━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n"
            f"Literature Mapping:\n"
            f"• MC3 LNPs: Rapid drainage to dLNs (high kL, low ku)\n"
            f"• DOG-IM4: Prolonged local muscle depot (high ku, low flow)"
        )

        self.ax_metrics.text(
            0.05,
            0.95,
            metrics_text,
            transform=self.ax_metrics.transAxes,
            fontsize=8.5,
            verticalalignment="top",
            fontfamily="monospace",
            bbox=dict(boxstyle="round,pad=0.6", fc="#fafafa", ec="#cfd8dc"),
        )

        self.fig.canvas.draw_idle()


def main():
    parser = argparse.ArgumentParser(description="Interactive mRNA-LNP biotransport simulation.")
    parser.add_argument(
        "--save-figure",
        type=str,
        default="",
        help="Path to save static figure snapshot without opening GUI window.",
    )
    args = parser.parse_args()

    if args.save_figure:
        matplotlib.use("Agg")
        app = InteractiveRADApp()
        app.fig.savefig(args.save_figure, dpi=200, bbox_inches="tight")
        print(f"Snapshot saved successfully to: {args.save_figure}")
        return

    app = InteractiveRADApp()
    plt.show()


if __name__ == "__main__":
    main()
