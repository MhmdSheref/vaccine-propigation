# mRNA-LNP Intramuscular Biotransport to Draining Lymphatics

A mathematical and computational modeling suite for the one-dimensional reaction–advection–diffusion (RAD) transport of locally injected mRNA-loaded lipid nanoparticles (LNPs) through skeletal muscle extracellular matrix (ECM) to draining initial lymphatic capillaries.

---

## Model Summary

The biotransport process along coordinate $x \in [0, L]$ (from injection center $x = 0$ to draining lymphatic capillary $x = L$) obeys:

$$\frac{\partial c}{\partial t} = D \frac{\partial^2 c}{\partial x^2} - u \frac{\partial c}{\partial x} - k_u c - k_L(x) c$$

### Boundary and Initial Conditions
* **Initial bolus ($t = 0$):** Gaussian depot $c(x, 0) = \frac{M_0}{A \sqrt{2\pi \sigma_0^2}} \exp\left(-\frac{x^2}{2\sigma_0^2}\right)$, normalized so $A \int_0^L c(x, 0) dx \equiv M_0$.
* **Center of injection ($x = 0$):** Zero-flux / symmetry: $-D \left.\frac{\partial c}{\partial x}\right|_{x=0} + u c(0, t) = 0$.
* **Draining vessel boundary ($x = L$):** Absorbing transendothelial boundary: $-D \left.\frac{\partial c}{\partial x}\right|_{x=L} = \alpha_L c(L, t)$, with advective outflow $u c(L, t)$.

### Strict Mass Conservation
At all times $t$, the total injected dose $M_0$ satisfies:

$$M_0 = M_{\text{tissue}}(t) + M_{\text{cleared}}(t) + M_{\text{lymph}}(t)$$

1. **$M_{\text{tissue}}(t)$:** Retained mobile LNP mass in muscle tissue.
2. **$M_{\text{cleared}}(t)$:** Cumulative dose endocytosed locally by muscle cells and resident macrophages.
3. **$M_{\text{lymph}}(t)$:** Cumulative dose absorbed into draining lymphatics (primes lymph node germinal centers).

---

## File Structure

* `pde_model.py`: Core biotransport PDE solver using a conservative finite-volume upwind/central scheme with implicit time integration and $O(N)$ tridiagonal Thomas algorithm. Mass conservation holds to $< 10^{-13}$ relative error.
* `interactive_demo.py`: Native desktop interactive GUI (PyQt6 / Matplotlib) featuring real-time sliders ($D, u, k_u, k_L, \sigma_0, M_0$), time-scrubbing slider ($0\text{--}168\text{ h}$), animation play/pause, preset toggles (MC3 vs DOG-IM4), and dimensionless regime gauges.
* `web_demo.html`: Browser-based interactive simulation dashboard with real-time client-side numerical solver (60 fps), responsive sliders, Chart.js visuals, and biophysical insight cards.
* `serve_demo.py`: Lightweight local HTTP server for the browser demo.
* `generate_visuals.py`: Generates high-resolution comparative figures and regime sensitivity contour maps.
* `generate_diffusion_vs_advection.py`: Generates the side-by-side comparison between diffusion-dominated and advection-dominated transport regimes at $t=0$, $t=1\text{ h}$, and $t=6\text{ h}$.
* `test_pde_model.py`: Comprehensive test suite testing mass conservation, pure decay analytical limit, pure diffusion spreading, dimensionless numbers, opposing velocity ($u < 0$), and dose linearity vs saturation.
* `model_insights.md`: Detailed mathematical derivations, physical interpretations, critique of the Robin boundary condition, opposing flow dynamics, saturating uptake, and non-dimensional analysis.
* `literature_sources.md`: Literature citations, PMIDs, DOIs, experimental methods, and parameter justifications.

---

## Quickstart

### 1. Run the Desktop Interactive GUI
```bash
python3 interactive_demo.py
```
* Use the sliders on the bottom left to modify parameters in real time.
* Click **"Preset: MC3"** to see rapid nodal drainage (benchmark ionizable lipid).
* Click **"Preset: DOG-IM4"** to observe multi-day local muscle depot retention.
* Use the **Time [hours]** slider or click **"▶ Play"** to watch the concentration wavefront propagate.

### 2. Launch the Web Browser Simulation
```bash
python3 serve_demo.py --port 8080
```
Open `http://localhost:8080/web_demo.html` in any browser.

### 3. Run Automated Tests
```bash
python3 -m pytest test_pde_model.py -v
```

### 4. Regenerate Visuals
```bash
python3 generate_visuals.py
python3 generate_diffusion_vs_advection.py
```
Output figures:
* `diffusion_vs_advection_comparison.png`: Comparison of spatial profiles at $t=0\text{ h}$, $t=1\text{ h}$, and $t=6\text{ h}$, plus 48h delivery kinetics.
* `mc3_vs_dog_im4_comparison.png`: Dual-panel comparison of spatial concentration and mass kinetics.
* `spatiotemporal_heatmaps.png`: 2D space-time $(x, t)$ concentration evolution.
* `parameter_sensitivity_map.png`: Lymphatic delivery efficiency over the $(\text{Pe}, \text{Da}_u)$ parameter plane.
