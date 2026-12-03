# Results phase report: mathematical modeling and simulation of intramuscular mRNA-LNP transport

## 1. Overview of the results phase

During the results phase, we translated the 1D Reaction-Advection-Diffusion (RAD) formulation into a verified numerical simulation suite, grounded every parameter in primary biophysics literature, stress-tested the model's assumptions (boundary conditions, opposing flow, and dose linearity), evaluated and rejected 1D spherical coordinates in favor of a symmetry-breaking 2D anisotropic tissue plane, and built interactive desktop and browser simulators with comparative visualizations.

All numerical results below come directly from [pde_model.py](file:///mnt/hdd_main/Repos/PDE/pde_model.py) and [pde_model_2d.py](file:///mnt/hdd_main/Repos/PDE/pde_model_2d.py) and are covered by automated verification in [test_pde_model.py](file:///mnt/hdd_main/Repos/PDE/test_pde_model.py) and [test_pde_model_2d.py](file:///mnt/hdd_main/Repos/PDE/test_pde_model_2d.py) (16/16 tests passing).

---

## 2. Numerical solver validation and mass conservation

We implemented conservative finite-volume Backward Euler solvers with upwind flux splitting and $O(N)$ tridiagonal Thomas solvers in pure NumPy (for Python) and mirrored them verbatim in client-side JavaScript for the interactive WebUI.

| Verification Check | Test Scope | Measured Result | Status |
| :--- | :--- | :--- | :--- |
| 1D Cartesian mass conservation | 48 h, $M_0 = 50\ \mu\text{g}$ | Max relative error $1.17 \times 10^{-14}$ | Pass |
| 1D Spherical mass conservation | 48 h, $1/r^2$ radial flow | Max relative error $4.50 \times 10^{-15}$ | Pass |
| 2D Anisotropic 4-pool conservation | 24 h, oblique flow, open edges | Max relative error $4.74 \times 10^{-15}$ | Pass |
| Pure cellular decay limit | $D \approx 0, u = 0, k_L = 0$ | Matches $\exp(-k_u t)$ within $3\%$ | Pass |
| 1D pure diffusion spreading | Gaussian variance growth | Matches $\Delta \mathrm{Var} = 2 D t$ within $10\%$ | Pass |
| 3D spherical pure diffusion | Analytical 3D Gaussian | $\Delta \langle r^2 \rangle = 6 D t$, $L_2$ error $< 3\%$ | Pass |
| 2D anisotropic diffusion | $D_x = 5 D_y$, $u = 0$ | $\Delta \mathrm{Var}_x / \Delta \mathrm{Var}_y = 5.0$ within $5\%$ | Pass |
| JS WebUI vs. Python solver parity | 1D spherical & 2D anisotropic | Difference $< 10^{-10}\ \mu\text{g}$ | Pass |

---

## 3. Literature grounding of model parameters

We cross-referenced every variable and constant in [methods_and_mathematical_modeling_of_lnp_transport.tex](file:///mnt/hdd_main/Repos/PDE/methods_and_mathematical_modeling_of_lnp_transport.tex) against 23 primary experimental, clinical, and computational studies (full report in [literature_sources.md](file:///mnt/hdd_main/Repos/PDE/literature_sources.md)). Key parameter findings:

- **Effective diffusivity ($D = 10^{-9}\text{--}10^{-8}\ \text{cm}^2/\text{s}$, baseline $5.0 \times 10^{-9}\ \text{cm}^2/\text{s}$):** Stokes-Einstein unhindered diffusivity for 60 to 100 nm LNPs at $37^\circ\text{C}$ is $6.6 \times 10^{-8}\text{--}1.1 \times 10^{-7}\ \text{cm}^2/\text{s}$, reduced 5 to 20 fold by ECM steric, hydrodynamic, and electrostatic hindrance (Stylianopoulos et al. 2010; Phillips et al. 1989; Di et al. 2023).
- **Interstitial fluid velocity ($u = 0.1\text{--}2.0\ \mu\text{m/s}$):** Resting soft-tissue velocity averages $0.6\ \mu\text{m/s}$ by in vivo FRAP (Chary & Jain 1989; Swartz & Fleury 2007), with transient post-injection peaks up to $5\ \mu\text{m/s}$ (Di et al. 2023).
- **Local cellular uptake ($k_u = 10^{-6}\text{--}10^{-4}\ \text{s}^{-1}$, baseline $10^{-5}\ \text{s}^{-1}$):** Non-human primate $^{64}\text{Cu}$-DOTA PET/CT shows ~40% muscle retention at 24 h, corresponding to $k_{\text{loss}} = 1.06 \times 10^{-5}\ \text{s}^{-1}$ (Buckley et al. 2025; Lemdani et al. 2024; Badhan et al. 2017).
- **Lymphatic entry ($k_L = 10^{-5}\text{--}10^{-3}\ \text{s}^{-1}$, $\alpha_L = 10^{-6}\text{--}10^{-4}\ \text{cm/s}$):** Primary human lymphatic endothelial monolayer models under $1\ \mu\text{m/s}$ transmural flow show active transcellular transport ($k_1 \approx 5.3 \times 10^{-5}\ \text{s}^{-1}$) outpaces passive paracellular leak ($k_3 \approx 3.6 \times 10^{-7}\ \text{s}^{-1}$) (McCright et al. 2024, 2022).
- **Clinical dosing and geometry:** $M_0 = 30\ \mu\text{g}$ (BNT162b2, 0.3 mL) to $50\text{--}100\ \mu\text{g}$ (mRNA-1273, 0.5 mL), initial bolus radius $\sigma_0 = 0.5\text{--}1.5\text{ mm}$, and anatomical distance $L = 3\text{--}5\text{ mm}$ from intrafascicular depot core to perimysial initial lymphatics (Walsh et al. 2020; Baden et al. 2021; Skalak et al. 1984).

---

## 4. 1D transport regime results

### 4.1 Diffusion-dominated vs. advection-dominated transport

Across physiological parameters ($L = 3\text{--}5\text{ mm}$, $u = 0.1\text{--}2.0\ \mu\text{m/s}$, $D = 10^{-9}\text{--}10^{-8}\ \text{cm}^2/\text{s}$), the Péclet number spans $\mathrm{Pe} = u L / D \approx 300\text{--}60,000 \gg 1$. Intramuscular LNP transport to draining lymphatics is strictly advection-dominated (visualized in [diffusion_vs_advection_comparison.png](file:///mnt/hdd_main/Repos/PDE/diffusion_vs_advection_comparison.png)):

| Regime | Parameters ($L = 5\text{ mm}, M_0 = 30\ \mu\text{g}$) | Transit Timescale | 24 h Lymphatic Delivery | Spatial Behavior |
| :--- | :--- | :--- | :--- | :--- |
| Diffusion-dominated | $u = 0.02\ \mu\text{m/s}, D = 10^{-8}\ \text{cm}^2/\text{s}$ | $\tau_{\text{diff}} \approx 34.7\text{ days}$ | $0.6\%$ | Symmetric broadening at depot; local uptake clears bolus before it reaches $L$ |
| Advection-dominated | $u = 1.20\ \mu\text{m/s}, D = 3\times 10^{-9}\ \text{cm}^2/\text{s}$ | $\tau_{\text{adv}} \approx 1.16\text{ hours}$ | $96.7\%$ | Coherent traveling wave reaches lymphatic basin by $t = 1\text{ h}$ |

### 4.2 Reproducing in vivo formulation divergence (MC3 vs. DOG-IM4)

Using formulation-specific parameters grounded in Lemdani et al. (2024), the 1D model reproduces the qualitative split between fast-draining MC3 and depot-retaining DOG-IM4 (visualized in [mc3_vs_dog_im4_comparison.png](file:///mnt/hdd_main/Repos/PDE/mc3_vs_dog_im4_comparison.png), [spatiotemporal_heatmaps.png](file:///mnt/hdd_main/Repos/PDE/spatiotemporal_heatmaps.png), and [parameter_sensitivity_map.png](file:///mnt/hdd_main/Repos/PDE/parameter_sensitivity_map.png)):

| Formulation (1D Cartesian, $M_0 = 30\ \mu\text{g}$) | 6 h Lymphatics | 6 h Local Uptake | 24 h Lymphatics | 24 h Local Uptake | Controlling Ratio ($\mathrm{Da}_{u,\text{adv}} = k_u L / u$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **MC3** ($u = 1.2\ \mu\text{m/s}, k_u = 2\times 10^{-6}\ \text{s}^{-1}$) | $99.3\%$ | $0.7\%$ | $99.3\%$ | $0.7\%$ | $\approx 0.008 \ll 1$ (rapid escape) |
| **DOG-IM4** ($u = 0.3\ \mu\text{m/s}, k_u = 6\times 10^{-5}\ \text{s}^{-1}$) | $43.7\%$ | $55.0\%$ | $44.9\%$ | $55.1\%$ | $\approx 1.0$ (strong local clearance) |

---

## 5. Critical model findings and structural limitations of 1D

Stress-testing the 1D formulation uncovered four important physical and mathematical behaviors (documented in Section 6 of [methods_and_mathematical_modeling_of_lnp_transport.pdf](file:///mnt/hdd_main/Repos/PDE/methods_and_mathematical_modeling_of_lnp_transport.pdf)):

1. **Robin boundary condition ambiguity:** Writing $-D \partial_x c|_{x=L} = \alpha_L c(L, t)$ accounts only for diffusive flux across $x = L$. In an advective field, total outward flux is $J_{\text{out}}(L, t) = (\alpha_L + u) c(L, t)$. Moreover, initial lymphatics form a distributed capillary plexus in the perimysium rather than a solid planar wall at $x = L$.
2. **Opposing interstitial flow ($u < 0$):** Reversing interstitial velocity from $+1.0\ \mu\text{m/s}$ to $-1.0\ \mu\text{m/s}$ drops 24 h lymphatic delivery from **$96.04\%$ to $0.00\%$**, trapping $57.79\%$ in local cellular uptake and leaving $42.21\%$ immobilized near the depot center.
3. **Dose invariance in linear kinetics vs. saturable uptake ($K_m$):** Because the base RAD equation is linear in $c$, scaling $M_0$ from $10\ \mu\text{g}$ to $100\ \mu\text{g}$ yields identical fractional delivery (**$81.77\%$** at both doses). Introducing Michaelis-Menten saturation ($R_{\text{uptake}} = \frac{k_u c}{1 + c/K_m}$ with $K_m = 50\ \mu\text{g/cm}^3$) breaks dose invariance: 24 h lymphatic delivery rises from **$87.52\%$ at $10\ \mu\text{g}$** to **$96.10\%$ at $100\ \mu\text{g}$** as high local concentrations saturate cellular endocytosis.
4. **Why 1D spherical coordinates were evaluated and scrapped:** We implemented and tested 1D spherical coordinates ($r \in [0, L]$ with $u(r) \propto 1/r^2$ outside $\sigma_0$) and an interactive 3D spherical visualizer. While spherical scaling lowered MC3 6 h delivery from $99.3\%$ to $82.3\%$ and dropped DOG-IM4 delivery from $44.9\%$ to $\sim 4\%$, spherical symmetry still assumes lymphatics surround the injection site uniformly in $360^\circ$ at $r = L$. Rotating a symmetric 3D cloud revealed no new spatial behavior over 1D curves, so the 3D spherical view was scrapped in favor of a symmetry-breaking 2D plane.

---

## 6. 2D non-symmetric anisotropic plane results

Moving to a 2D muscle tissue plane $(x, y) \in [0, 10\text{ mm}] \times [0, 10\text{ mm}]$ ([pde_model_2d.py](file:///mnt/hdd_main/Repos/PDE/pde_model_2d.py)) introduced directional background flow $\mathbf{u} = (u \cos\theta, u \sin\theta)$, anisotropic diffusion ($D_x \neq D_y$, reflecting muscle fiber alignment), and discrete lymphatic capillaries. This unlocked a fourth conserved mass pool that 1D cannot represent: **Vessel Bypass ($M_{\text{bypass}}$)**, the fraction of LNPs that misses the discrete capillary and drifts out of the local tissue plane.

### 6.1 Directional flow alignment vs. vessel bypass

For a depot at $(3, 5)\text{ mm}$ and a single discrete lymphatic capillary (radius $0.9\text{ mm}$, $k_L = 8 \times 10^{-4}\ \text{s}^{-1}$) at $(7, 5)\text{ mm}$, with $D_x / D_y = 5$ and $u = 1.2\ \mu\text{m/s}$ over 24 h:

| Flow Angle ($\theta$) | Lymphatic Capture ($M_{\text{lymph}}$) | Vessel Bypass ($M_{\text{bypass}}$) | Local Uptake ($M_{\text{cleared}}$) | Tissue Remaining ($M_{\text{tissue}}$) | Physical Outcome |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$0^\circ$ (direct hit)** | **$40.0\%$** | $57.8\%$ | $2.2\%$ | $0.0\%$ | Even directly aimed flow loses over half the dose around the sides of a single vessel |
| **$25^\circ$ (oblique)** | **$14.1\%$** | $83.2\%$ | $2.7\%$ | $0.0\%$ | Slight misalignment cuts lymphatic capture nearly 3-fold |
| **$30^\circ$ (oblique)** | **$11.2\%$** | $86.1\%$ | $2.7\%$ | $0.0\%$ | Plume grazes upper edge of vessel; most dose escapes |
| **$60^\circ$ (steep oblique)** | **$2.1\%$** | $95.6\%$ | $2.3\%$ | $0.0\%$ | Nearly complete miss |
| **$90^\circ$ (cross-flow)** | **$0.0\%$** | $97.9\%$ | $2.1\%$ | $0.0\%$ | Bolus sweeps straight past vessel toward top boundary |
| **$180^\circ$ (opposing)** | **$0.0\%$** | $98.7\%$ | $1.3\%$ | $0.0\%$ | Flow carries dose completely away from vessel |

### 6.2 Multi-vessel capillary array recovery

Under a $20^\circ$ oblique flow ($u = 1.2\ \mu\text{m/s}$, depot at $(2.5, 5.0)\text{ mm}$, capillary radius $0.8\text{ mm}$):
- **Single vessel** at $(6.5, 5.0)\text{ mm}$: **$14.4\%$** lymphatic capture, **$82.7\%$** bypass, $2.9\%$ local uptake.
- **3-vessel staggered array** at $(6.5, 5.0)$, $(7.2, 7.4)$, and $(7.2, 2.6)\text{ mm}$: **$32.9\%$** lymphatic capture (more than doubled), **$64.5\%$** bypass, $2.6\%$ local uptake.

### 6.3 Anisotropic matrix spreading and cross-sectional sink signatures

- Under pure anisotropic diffusion ($u = 0$, $D_x / D_y = 8$), a circular bolus elongates into an ellipse along the muscle fiber axis ($x$). Placing a discrete vessel along the easy-travel axis delivers **$21.5\%$** at 24 h with $0\%$ bypass, and orienting the easy axis toward the vessel delivers more than $2\times$ the mass compared to orienting the easy axis perpendicularly.
- Comparing horizontal ($c(x, y_0, t)$) and vertical ($c(x_0, y, t)$) cross-sections through the depot center cleanly separates matrix anisotropy (broader symmetric spreading along the easy axis) from discrete lymphatic uptake (an asymmetric sharp drop to zero where the slice intersects the capillary).

---

## 7. Deliverables produced in this phase

- **Solvers & Tests:** [pde_model.py](file:///mnt/hdd_main/Repos/PDE/pde_model.py), [pde_model_2d.py](file:///mnt/hdd_main/Repos/PDE/pde_model_2d.py), [test_pde_model.py](file:///mnt/hdd_main/Repos/PDE/test_pde_model.py), [test_pde_model_2d.py](file:///mnt/hdd_main/Repos/PDE/test_pde_model_2d.py).
- **Interactive Applications:** 2D non-symmetric browser simulator ([web_demo.html](file:///mnt/hdd_main/Repos/PDE/web_demo.html) + [serve_demo.py](file:///mnt/hdd_main/Repos/PDE/serve_demo.py)) with click-to-move vessel/depot placement, and 1D desktop GUI ([interactive_demo.py](file:///mnt/hdd_main/Repos/PDE/interactive_demo.py)).
- **Figures:** [diffusion_vs_advection_comparison.png](file:///mnt/hdd_main/Repos/PDE/diffusion_vs_advection_comparison.png), [mc3_vs_dog_im4_comparison.png](file:///mnt/hdd_main/Repos/PDE/mc3_vs_dog_im4_comparison.png), [spatiotemporal_heatmaps.png](file:///mnt/hdd_main/Repos/PDE/spatiotemporal_heatmaps.png), [parameter_sensitivity_map.png](file:///mnt/hdd_main/Repos/PDE/parameter_sensitivity_map.png).
- **Documentation & Manuscript:** [literature_sources.md](file:///mnt/hdd_main/Repos/PDE/literature_sources.md), [model_insights.md](file:///mnt/hdd_main/Repos/PDE/model_insights.md), [methods_and_mathematical_modeling_of_lnp_transport.tex](file:///mnt/hdd_main/Repos/PDE/methods_and_mathematical_modeling_of_lnp_transport.tex), and compiled [methods_and_mathematical_modeling_of_lnp_transport.pdf](file:///mnt/hdd_main/Repos/PDE/methods_and_mathematical_modeling_of_lnp_transport.pdf).
