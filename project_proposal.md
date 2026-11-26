# Investigating mRNA Lipid Nanoparticle Transport and Lymphatic Entry Through Reaction–Diffusion Modeling

**Authors:**  
* Mohamed Sheref Elezaly (ID: 91250642)  
* Bassel Mostafa Gawdat Mostafa (ID: 91250156)  
* Ahmed Mamdouh Anan (ID: 91250086)  
* Hadeel Amin Temraz (ID: 91250836)  
* Rawan Abdullah Kotb (ID: 91250265)  
* Safinaz Mohamed Farouk (ID: 91251010)  

**Affiliation:** Systems and Biomedical Engineering Dept. at Cairo University Faculty of Engineering  
**Course:** Special Functions and Partial Differential Equations (MTHG202)  

---

## Abstract

Messenger RNA (mRNA) vaccines formulated in lipid nanoparticles (LNPs) depend on how efficiently and quickly intact particles travel from an intramuscular injection site to draining lymph nodes (dLNs), where adaptive immune responses are primed. In vivo imaging reveals marked formulation-dependent and anatomy-dependent variability in transport, ranging from rapid nodal delivery within six hours to local depot retention for up to seven days. Empirical imaging, however, cannot separate the coupled contributions of extracellular diffusion, bulk fluid advection, cellular uptake, and lymphatic vessel entry. Computational models developed to date are predominantly zero-dimensional compartmental representations, focus on systemic intravenous routes, or isolate single transport steps. In this work, we present an interpretable one-dimensional reaction–advection–diffusion (RAD) partial differential equation framework to quantify the coupled, time-dependent transport of locally injected mRNA-LNPs through skeletal muscle extracellular matrix (ECM) toward draining initial lymphatics. The model couples hindered Brownian diffusion, interstitial fluid advection, local endocytosis by myocytes and resident macrophages, and transendothelial entry into initial lymphatics under strict three-compartment mass conservation. System behavior is characterized by the Péclet number and Damköhler ratios. A conservative finite-volume numerical scheme with implicit time stepping was implemented in Python. Initial verification confirms numerical mass conservation to machine precision (< 10⁻¹³ relative error), reproduces analytical diffusion and decay limits, and captures the qualitative divergence observed between benchmark fast-draining formulations (MC3) and prolonged depot formulations (DOG-IM4). Interactive desktop and web simulation tools provide immediate visualization of concentration fronts and delivery kinetics. This proposal establishes the theoretical, numerical, and software base for a comprehensive sensitivity analysis and non-linear extension heading toward the final report.

---

## 1. Introduction

Lipid nanoparticle (LNP)-based messenger RNA (mRNA) vaccines have achieved major clinical success. Their immunological effectiveness, however, depends not only on mRNA encapsulation integrity and intracellular translation, but also on the efficiency and rate of LNP transport from the intramuscular injection site to draining lymph nodes (dLNs), where naive B and T lymphocytes reside and immune responses are initiated. Transport kinetics vary considerably across lipid chemistry, particle charge, and tissue microenvironment. In vivo whole-body fluorescence imaging in mice demonstrated that mRNA delivered via benchmark ionizable lipid nanoparticles (DLin-MC3-DMA, or MC3) migrated rapidly to draining popliteal and inguinal lymph nodes within six hours, whereas particles formulated with a cationic imidazole lipid (DOG-IM4) remained predominantly at the injection depot for up to seven days [1].

Prior to entering lymphatic vessels, nanoparticles must navigate the dense meshwork of the extracellular matrix (ECM) in skeletal muscle tissue. This matrix impedes transport through steric exclusion, hydrodynamic drag, and electrostatic interactions with negatively charged glycosaminoglycans [2, 3]. Particle movement is governed simultaneously by interstitial fluid convection driven by local pressure gradients, tissue architecture, active endocytic clearance by muscle cells and resident antigen-presenting cells, and transendothelial uptake into blind-ended initial lymphatic capillaries [4, 5]. Recent positron emission tomography (PET) and computed tomography (CT) imaging in non-human primates (NHPs) demonstrated the role of anatomical structure, showing stochastic drainage into multiple lymph node basins following deltoid injections [6].

Understanding these interrelated transport processes is essential for rational vaccine formulation. To date, however, investigations have addressed these phenomena in isolation. Experimental imaging studies record macroscopic biodistribution outcomes but cannot decouple diffusion from convection, cellular uptake, or transendothelial absorption [1, 6]. Conversely, existing pharmacokinetic models either lump tissue into idealized well-stirred compartments without resolving spatial gradients [7, 8], focus exclusively on systemic intravenous administration [9], or isolate individual transport steps such as transwell endothelial monolayer transit [10, 11] or tumor ECM diffusion [3]. While Di et al. [12] introduced a three-dimensional multiphysics framework for intramuscular LNP transport, the substantial parameter uncertainty in complex tissue geometries motivates a more transparent, interpretable spatial model.

This project develops an interpretable reaction–advection–diffusion partial differential equation framework to evaluate the time-dependent transport and spatial distribution of locally injected mRNA-LNPs. By systematically linking physical parameters to non-dimensional transport ratios, this study provides a predictive computational platform to guide vaccine delivery optimization.

### 1.1 Summary of Literature

The primary literature informing this study spans three distinct methodologies:

1. **Experimental biodistribution and imaging studies:** Lemdani et al. [1] tracked fluorescently labeled mRNA-LNPs in rodents and NHPs, demonstrating that surface lipid composition dictates whether an LNP acts as a rapid draining vaccine or a long-lasting local depot. Buckley et al. [6] synthesized zirconium-89 labeled LNPs for PET/CT imaging in NHPs, establishing that deltoid injection leads to rapid muscle dispersion and stochastic drainage into multiple lymphatic basins. Takanashi et al. [13] demonstrated in murine models that mRNA formulated within LNPs induces substantially higher protein expression in secondary lymphoid organs and stronger antigen-specific immune responses than unformulated mRNA, confirming that physical delivery to lymph nodes is a decisive determinant of vaccine efficacy.
2. **Computational and pharmacokinetic models:** Di et al. [12] formulated a finite-element multiphysics model coupling Darcy interstitial fluid flow with species transport to simulate intramuscular LNP absorption, establishing valuable baseline transport coefficients in skeletal muscle. Badhan et al. [7] developed compartmental and minimal physiologically based pharmacokinetic (PBPK) models for intramuscular liposomal vaccines, applying Latin hypercube global sensitivity analysis to show that lymph node exposure is primarily controlled by the tissue escape fraction. Parhiz et al. [9] validated a mechanistic PK/PD model for intravenously administered mRNA-LNPs, proving that mechanistic transport equations can accurately predict biodistribution and transgene expression in vivo.
3. **Lymphatic transendothelial and matrix transport kinetics:** McCright et al. [10, 11] measured nanoparticle transit across primary human lymphatic endothelial cell monolayers under transmural flow, estimating separate transcellular and paracellular rate constants and showing that neutral, densely PEGylated 100 nm particles achieve maximal lymphatic uptake. Stylianopoulos et al. [3] developed a theoretical framework for nanoparticle diffusion through fibrous media, demonstrating how steric hindrance, viscous drag, and electrostatic interactions govern effective matrix diffusivity. Swartz and Fleury [4] and Chary and Jain [14] quantified baseline interstitial fluid velocities (0.1–2.0 µm/s) maintained by Starling transvascular filtration and initial lymphatic drainage in mammalian soft tissues.

### 1.2 Research Gap

A critical synthesis of the literature reveals three distinct research gaps:
* **Mechanism decoupling:** In vivo imaging records spatial distributions over time but cannot isolate the individual contributions of Brownian diffusion, fluid convection, local cellular consumption, and lymphatic entry [1, 6].
* **Spatial resolution versus model complexity:** Available models either ignore spatial gradients by lumping tissue into zero-dimensional compartments [7, 8], isolate single transport barriers [3, 10], or introduce complex multiphysics geometries with numerous uncalibrated parameters [12].
* **Systematic sensitivity and regime mapping:** There is no simplified, verified transport framework that ranks the physical mechanisms governing LNP delivery efficiency and delivery timing using dimensionless groups.

---

## 2. Problem Definition

The transport of intramuscularly injected mRNA-loaded lipid nanoparticles is formulated along a one-dimensional coordinate $x \in [0, L]$, representing the shortest effective interstitial pathway from the injection depot center ($x = 0$) to a draining initial lymphatic vessel network ($x = L$).

Rather than employing disconnected equations for separate anatomical regions, the transport and fate of mobile nanoparticles are described by a single 1D Reaction–Advection–Diffusion (RAD) partial differential equation:

$$\frac{\partial c}{\partial t} = \underbrace{D \frac{\partial^2 c}{\partial x^2}}_{\text{Diffusion}} - \underbrace{u \frac{\partial c}{\partial x}}_{\text{Advection}} - \underbrace{k_u c}_{\text{Cellular Uptake}} - \underbrace{k_L(x) c}_{\text{Lymphatic Entry}}$$

### 2.1 Definition of Terms

* $c(x, t)$ is the local LNP concentration ($\mu\text{g/cm}^3$) at interstitial coordinate $x$ and elapsed post-injection time $t$.
* $D$ is the effective hindered diffusion coefficient of LNPs in skeletal muscle extracellular matrix ($\text{cm}^2/\text{s}$), accounting for steric collision and hydrodynamic drag against collagen fibrils.
* $u$ is the interstitial fluid convection drift velocity ($\text{cm/s}$ or $\mu\text{m/s}$) directed along the hydrostatic pressure gradient toward draining lymphatic capillaries.
* $k_u$ is the first-order rate constant of local endocytic uptake and irreversible matrix immobilization by resident myocytes, tissue macrophages, and dendritic cells ($\text{s}^{-1}$).
* $k_L(x)$ is the spatially distributed transendothelial absorption rate into initial lymphatic capillary lumens ($\text{s}^{-1}$), active within the terminal lymphatic capillary basin ($x \to L$).

Table 1 compiles the physical definitions, units, physiological baseline values, and empirical literature citations for every variable and parameter.

| Symbol | Name | Literature Range | Default Value | Units | Physical Meaning & Literature Source |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $c(x, t)$ | LNP Concentration | Output variable | Variable | $\mu\text{g/cm}^3$ | Mass concentration of mobile LNPs per interstitial volume at position $x$, time $t$. |
| $t$ | Elapsed Time | $0 - 168$ | $0 - 48$ | $\text{h}$ | Time post-injection, tracking minutes to seven days [1, 6]. |
| $x$ | Spatial Coordinate | $0 - 0.5$ | $0 - 0.5$ | $\text{cm}$ | Distance from depot core to initial lymphatic network [15, 16]. |
| $D$ | Effective Diffusivity | $10^{-9} - 10^{-8}$ | $5.0 \times 10^{-9}$ | $\text{cm}^2/\text{s}$ | Hindered Brownian diffusion in skeletal muscle ECM. Derived from Stokes–Einstein relation ($D_0 \approx 6.6\times 10^{-8} - 1.1\times 10^{-7}\text{ cm}^2/\text{s}$ for 60–100 nm LNPs) hindered by ECM collagen fibril density and electrostatic shielding [2, 3, 12]. |
| $u$ | Interstitial Velocity | $0.1 - 2.0$ | $1.0$ | $\mu\text{m/s}$ | Bulk interstitial fluid drift driven by hydrostatic pressure gradients and transient bolus expansion [4, 12, 14]. |
| $k_u$ | Local Cellular Uptake | $10^{-6} - 10^{-4}$ | $1.0 \times 10^{-5}$ | $\text{s}^{-1}$ | First-order rate of particle endocytosis and matrix entrapment by local myocytes and macrophages (corresponds to clearance half-life $t_{1/2} \approx 18\text{ h} - 22.6\text{ d}$) [1, 6, 7, 12]. |
| $k_L(x)$ | Lymphatic Entry Rate | $10^{-5} - 10^{-3}$ | $2.0 \times 10^{-4}$ | $\text{s}^{-1}$ | Transendothelial entry into initial lymphatic lumens, active in the capillary basin ($x \to L$) via transcellular vesicles and button junctions [10, 11, 12]. |
| $\alpha_L$ | Lymphatic Conductance | $10^{-6} - 10^{-4}$ | $1.0 \times 10^{-4}$ | $\text{cm/s}$ | Transendothelial permeability conductance at the draining vessel interface ($x = L$) [5, 10]. |
| $M_0$ | Total Injected Dose | $10 - 100$ | $30.0$ | $\mu\text{g}$ | Injected mRNA payload mass ($30\ \mu\text{g}$ for BNT162b2; $50 - 100\ \mu\text{g}$ for mRNA-1273; $50\ \mu\text{g}$ in NHPs; $1 - 5\ \mu\text{g}$ in rodents) [1, 6, 17, 18]. |
| $\sigma_0$ | Initial Bolus Spread | $0.5 - 1.5$ | $0.8$ | $\text{mm}$ | Standard deviation spread radius of fluid depot following $0.3 - 0.5\text{ mL}$ clinical intramuscular injection [12, 19]. |
| $A$ | Drainage Cross-Section | $0.1 - 0.5$ | $0.25$ | $\text{cm}^2$ | Effective interstitial cross-sectional drainage area along muscle fascicle tracts [6, 12]. |
| $L$ | Domain Length | $0.3 - 0.5$ | $0.5$ | $\text{cm}$ | Anatomical distance between intrafascicular depot core and perimysial initial lymphatic network [15, 16]. |

### 2.2 Initial and Boundary Conditions

#### Initial Condition ($t = 0$)
Following clinical needle injection, the delivered payload $M_0$ forms a localized Gaussian depot centered at $x = 0$:

$$c(x, 0) = \frac{M_0}{A \sqrt{2\pi \sigma_0^2}} \exp\left(-\frac{x^2}{2\sigma_0^2}\right)$$

where $A$ ($\text{cm}^2$) is the cross-sectional area of the drainage path, normalized across the half-space domain $x \in [0, L]$ such that:

$$A \int_0^L c(x, 0) \, dx \equiv M_0$$

#### Boundary Conditions ($t > 0$)
* **Depot center symmetry / zero net inflow ($x = 0$):**
  Due to bilateral symmetry at the center of the depot, net total flux across the origin vanishes:
  $$-D \left. \frac{\partial c}{\partial x} \right|_{x=0} + u c(0, t) = 0$$

* **Absorbing draining lymphatic boundary ($x = L$):**
  Particles reaching the terminal boundary exit the interstitial space into the collecting lymphatic system via transendothelial conductance:
  $$-D \left. \frac{\partial c}{\partial x} \right|_{x=L} = \alpha_L c(L, t)$$
  where $\alpha_L$ ($\text{cm/s}$) is the endothelial permeability conductance. Including the advective flux $u c(L, t)$, the total outward mass flux exiting the domain is:
  $$J_{\text{out}}(L, t) = (\alpha_L + u) c(L, t)$$

### 2.3 Global Mass Conservation

To ensure physical consistency, total mass is conserved at all times. The initial dose $M_0$ is partitioned into three distinct mass pools:

$$M_0 = M_{\text{tissue}}(t) + M_{\text{cleared}}(t) + M_{\text{lymph}}(t)$$

where:
* $M_{\text{tissue}}(t) = A \int_0^L c(x, t) \, dx$ is the unabsorbed mobile LNP mass remaining in the muscle interstitium.
* $M_{\text{cleared}}(t) = A \int_0^t \int_0^L k_u c(x, \tau) \, dx \, d\tau$ is the cumulative dose endocytosed and degraded locally by myocytes and resident macrophages.
* $M_{\text{lymph}}(t) = A \int_0^t \left[ \int_0^L k_L(x) c(x, \tau) \, dx + (\alpha_L + u) c(L, \tau) \right] d\tau$ is the cumulative dose successfully absorbed into the lymphatic circulation.

---

## 3. Methodology

### 3.1 Non-Dimensional Scaling and Dimensionless Ratios

To analyze the governing transport regimes independently of absolute scales, we non-dimensionalize the spatial coordinate as $x^* = x / L$, time as $t^* = t D / L^2$, and concentration as $c^* = c / c_0$. The governing equation transforms into:

$$\frac{\partial c^*}{\partial t^*} + \mathrm{Pe} \frac{\partial c^*}{\partial x^*} = \frac{\partial^2 c^*}{\partial x^{*2}} - (\mathrm{Da}_u + \mathrm{Da}_L(x^*)) c^*$$

The qualitative behavior of the system is governed by two dimensionless groups:

1. **Péclet Number ($\mathrm{Pe}$):**
   $$\mathrm{Pe} = \frac{u L}{D} = \frac{\text{Advective Transport Rate}}{\text{Diffusive Transport Rate}}$$
   Across physiological parameter ranges ($u = 0.1 - 2.0\ \mu\text{m/s}$, $L = 0.3 - 0.5\text{ cm}$, $D = 10^{-9} - 10^{-8}\text{ cm}^2/\text{s}$), $\mathrm{Pe}$ ranges from $300$ to $10,000 \gg 1$. This indicates that interstitial transport of 60–100 nm LNPs in active interstitial flow is advection-dominated. Pure diffusion across $3 - 5\text{ mm}$ requires $\tau_{\text{diff}} \sim L^2 / (2D) \approx 35 - 50\text{ days}$, whereas advective flow drives nodal arrival within $1 - 6\text{ hours}$, consistent with in vivo imaging timelines [1, 6].

2. **Damköhler Numbers ($\mathrm{Da}_u, \mathrm{Da}_L$) and Advective Transit Ratio ($\mathrm{Da}_{u,\text{adv}}$):**
   $$\mathrm{Da}_u = \frac{k_u L^2}{D}, \quad \mathrm{Da}_L = \frac{k_L L^2}{D}$$
   Because $\mathrm{Pe} \gg 1$, the relative competition between local clearance and forward delivery is defined by the advective Damköhler ratio:
   $$\mathrm{Da}_{u,\text{adv}} = \frac{\mathrm{Da}_u}{\mathrm{Pe}} = \frac{k_u L}{u} = \frac{\text{Cellular Uptake Rate}}{\text{Convective Transit Rate}}$$
   * When $\mathrm{Da}_{u,\text{adv}} \ll 1$ (e.g., $\approx 0.03 - 0.1$ for MC3 [1]), convective transit outpaces local cell uptake, enabling the majority of the payload to escape into draining lymphatics within hours.
   * When $\mathrm{Da}_{u,\text{adv}} > 1$ (e.g., $\approx 3.0$ for DOG-IM4 [1]), local cellular endocytosis and matrix entrapment dominate, locking the payload into a persistent intramuscular depot lasting days.

### 3.2 Numerical Scheme

The governing PDE is discretized using a cell-centered Finite Volume Method (FVM) over a uniform 1D spatial grid $x_i = (i + 1/2) \Delta x$ for $i = 0, 1, \dots, N_x - 1$, with grid spacing $\Delta x = L / N_x$.

1. **Spatial Discretization:**
   To eliminate unphysical numerical oscillations at high Péclet numbers without introducing excessive artificial numerical diffusion, advective fluxes across cell faces are discretized using an upwind scheme with velocity splitting:
   $$u^+ = \max(u, 0), \quad u^- = \min(u, 0)$$
   $$J_{i+1/2}^{\text{adv}} = u^+ c_i + u^- c_{i+1}$$
   Diffusive fluxes are discretized via second-order central differences:
   $$J_{i+1/2}^{\text{diff}} = -D \frac{c_{i+1} - c_i}{\Delta x}$$
   The total intercell flux is $J_{i+1/2} = J_{i+1/2}^{\text{diff}} + J_{i+1/2}^{\text{adv}}$.

2. **Time Integration:**
   Due to stiffness arising from the combination of rapid advective transit and localized reaction sinks, time integration is performed using an implicit Backward Euler scheme:
   $$\frac{c_i^{n+1} - c_i^n}{\Delta t} = - \frac{J_{i+1/2}^{n+1} - J_{i-1/2}^{n+1}}{\Delta x} - k_u c_i^{n+1} - k_L(x_i) c_i^{n+1}$$
   This yields a strictly diagonally dominant tridiagonal linear system at each time step:
   $$a_i c_{i-1}^{n+1} + b_i c_i^{n+1} + c_i^{\text{diag}} c_{i+1}^{n+1} = c_i^n$$
   which is solved in $O(N_x)$ operations using the Thomas algorithm.

3. **Spatially Distributed Lymphatic Profile:**
   To reflect anatomical capillary beds, $k_L(x)$ is implemented as a smooth sigmoid transition:
   $$k_L(x) = \frac{k_{L,\text{peak}}}{1 + \exp\left(-\frac{x - x_{\text{trans}}}{w}\right)}$$
   where $x_{\text{trans}} = 0.7 L$ and $w = 0.05 L$, representing lymphatic capillaries localized within perimysial collagen sheaths near $x = L$.

4. **Saturable Uptake Extension:**
   To address receptor saturation at elevated clinical doses, the model includes a non-linear Michaelis–Menten cellular uptake term:
   $$R_{\text{uptake}}(c) = \frac{V_{\max} c}{K_m + c}$$
   linearized at each implicit time step via a Picard iteration with effective uptake $k_{u,\text{eff}} = k_u / (1 + c^n / K_m)$.

### 3.3 Software Tools and Architecture

The computational suite is organized into modular Python and web components:
* **Core Numerical Engine (`pde_model.py`):** Standalone Python 3 module implementing the conservative finite-volume solver, Thomas algorithm, dimensionless group calculators, and mass tracking routines. Relies on standard scientific packages (NumPy, SciPy).
* **Automated Test Harness (`test_pde_model.py`):** Comprehensive unit and property-based test suite using Pytest. Tests verify global mass conservation, pure diffusion analytical limits, pure exponential decay limits, opposing flow behaviors ($u < 0$), and dose linearity versus non-linear saturation.
* **Interactive Desktop GUI (`interactive_demo.py`):** Built with PyQt6 and Matplotlib, providing real-time manipulation of transport parameters ($D, u, k_u, k_L, \sigma_0, M_0$), animated wavefront playback, interactive time scrubbing ($0 - 168\text{ h}$), and pre-configured formulation preset toggles (MC3 vs. DOG-IM4).
* **Interactive Web Dashboard (`web_demo.html`, `serve_demo.py`):** A client-side browser simulator executed in JavaScript with Chart.js, rendering interactive concentration wavefronts, cumulative mass partition charts, and biophysical parameter cards.
* **Visual Figure Generator (`generate_visuals.py`, `generate_diffusion_vs_advection.py`):** Automated plotting scripts that generate high-resolution comparative figures, space-time heatmaps, and sensitivity contour maps over the $(\mathrm{Pe}, \mathrm{Da}_u)$ parameter space.

---

## 4. Initial Results and Verification

Although the experimental verification against clinical pharmacokinetic datasets is reserved for the final project report, the preliminary computational framework has undergone rigorous mathematical, numerical, and comparative testing.

### 4.1 Numerical Verification and Mass Conservation

The finite-volume solver was evaluated across various mesh densities ($N_x \in [50, 500]$) and time steps ($N_t \in [100, 1000]$). In all test cases, discrete three-compartment mass balance was strictly preserved:

$$\frac{|M_0 - (M_{\text{tissue}}(t) + M_{\text{cleared}}(t) + M_{\text{lymph}}(t))|}{M_0} < 10^{-13}$$

The solver also reproduced known analytical limits:
* In the absence of advection and reaction ($u = 0, k_u = 0, k_L = 0$), spatial variance grew according to the classical Einstein relation $\sigma^2(t) = \sigma_0^2 + 2Dt$.
* In a spatially uniform domain without boundaries or transport ($u = 0, D = 0$), concentration decayed exactly according to the first-order exponential $c(t) = c_0 \exp(-k_u t)$.

All seven automated verification tests in `test_pde_model.py` passed with zero errors.

### 4.2 Transport Regime Contrast: Diffusion vs. Advection

Simulations comparing pure hindered diffusion ($\mathrm{Pe} \ll 1$) with physiological convection ($\mathrm{Pe} \gg 1$) demonstrate the necessity of bulk fluid flow for effective delivery:
* **Diffusion-dominated regime ($\mathrm{Pe} = 0.1$):** Starting from an identical initial Gaussian depot, the concentration profile flattens symmetrically around $x = 0$. After 24 hours, the concentration front moves less than $1.5\text{ mm}$. Because diffusive transit time ($\sim 35\text{ days}$) is vastly longer than the cellular uptake timescale, local myocytes and macrophages consume over $99\%$ of the dose. Cumulative lymphatic delivery at 24 hours is only **$0.6\%$**.
* **Advection-dominated regime ($\mathrm{Pe} = 2000$):** Under directional fluid drift ($u = 1.0\ \mu\text{m/s}$), bulk fluid translation carries the concentration profile downstream as a coherent wave. The peak reaches the initial lymphatic capillary boundary within 3 hours, achieving **$96.7\%$** cumulative lymphatic delivery within 24 hours.

These results establish that convective fluid motion is an indispensable mechanism for delivery of intact nanoparticles to draining lymphatics.

### 4.3 Recapitulation of Formulation Divergence (MC3 vs. DOG-IM4)

By adjusting parameter values within documented literature ranges, the model accurately reproduces the qualitative biodistribution kinetics reported by Lemdani et al. [1]:
* **MC3 Benchmark Formulation:** Configured with near-neutral surface charge, low cellular entrapment ($k_u = 2.0 \times 10^{-6}\text{ s}^{-1}$), and rapid transendothelial entry ($k_L = 5.0 \times 10^{-4}\text{ s}^{-1}$), yielding an advective Damköhler ratio $\mathrm{Da}_{u,\text{adv}} \approx 0.03$. The model exhibits rapid clearance from the injection site, delivering over $80\%$ of the initial dose into draining lymphatics within 6 hours.
* **DOG-IM4 Depot Formulation:** Configured with elevated cellular uptake and matrix binding ($k_u = 6.0 \times 10^{-5}\text{ s}^{-1}$), yielding $\mathrm{Da}_{u,\text{adv}} \approx 3.0$. Over $85\%$ of the injected mass is consumed and retained locally at the injection site over 48 to 168 hours, with less than $15\%$ reaching the draining lymphatics.

---

## 5. Work Plan Heading Towards the Final Report

Building upon this proposal and preliminary codebase, the final project report will complete the following planned extensions:

1. **Comprehensive Sensitivity Analysis:** Execute Latin hypercube sampling and global Sobol sensitivity indexing across the five primary parameters ($D, u, k_u, k_L, \sigma_0$) to quantitatively rank their relative influence on peak nodal delivery time ($t_{\max}$) and cumulative delivery fraction ($M_{\text{lymph}}$).
2. **Coupled Darcy-Poroelastic Fluid Flow:** Replace the constant advective velocity $u$ with a transient pressure-driven Darcy flow field ($\mathbf{u} = -\frac{k}{\mu} \nabla p$) that simulates bolus injection volume expansion and dissipation over time.
3. **Non-linear Saturation and Dose-Response Studies:** Conduct systematic simulations evaluating how varying dose $M_0$ across clinical ranges ($10 - 100\ \mu\text{g}$) affects fractional biodistribution under Michaelis–Menten uptake kinetics.
4. **Validation against Preclinical Datasets:** Compare model predictions directly with published whole-body fluorescence and PET/CT time-activity curves from rodent and non-human primate studies [1, 6].

---

## 6. References

1. K. Lemdani, R. Marlin, C. Mayet, et al., "Distinct dynamics of mRNA LNPs in mice and nonhuman primates revealed by in vivo imaging," *npj Vaccines*, vol. 9, no. 1, art. 113, 2024. doi:10.1038/s41541-024-00900-5.
2. R. J. Phillips, W. M. Deen, and J. F. Brady, "Hindered transport of spherical macromolecules in fibrous membranes and gels," *AIChE Journal*, vol. 35, no. 11, pp. 1761–1769, 1989. doi:10.1002/aic.690351102.
3. T. Stylianopoulos, M.-Z. Poh, N. Insin, et al., "Diffusion of particles in the extracellular matrix: The effect of repulsive electrostatic interactions," *Biophysical Journal*, vol. 99, no. 5, pp. 1342–1349, 2010. doi:10.1016/j.bpj.2010.06.016.
4. M. A. Swartz and M. E. Fleury, "Interstitial flow and its effects in soft tissues," *Annual Review of Biomedical Engineering*, vol. 9, pp. 229–256, 2007. doi:10.1146/annurev.bioeng.9.060906.151850.
5. K. Maisel, C. A. McClain, A. Bogseth, and S. N. Thomas, "Nanotechnologies for physiology-informed drug delivery to the lymphatic system," *Annual Review of Biomedical Engineering*, vol. 25, pp. 233–256, 2023. doi:10.1146/annurev-bioeng-092222-034906.
6. M. Buckley, M. Araínga, L. Maiorino, et al., "Visualizing lipid nanoparticle trafficking for mRNA vaccine delivery in non-human primates," *Molecular Therapy*, vol. 33, no. 3, pp. 1105–1117, 2025. doi:10.1016/j.ymthe.2025.01.008.
7. R. K. S. Badhan, S. Khadke, and Y. Perrie, "Application of pharmacokinetics modelling to predict human exposure of a cationic liposomal subunit antigen vaccine system," *Pharmaceutics*, vol. 9, no. 4, art. 57, 2017. doi:10.3390/pharmaceutics9040057.
8. K. Zadory, E. M. E. Araldi, and A. B. Vladutiu, "Biodistribution of mRNA nanocarriers: Delivery routes and carrier properties," *Biochemical Pharmacology*, vol. 206, art. 115312, 2022. doi:10.1016/j.bcp.2022.115312.
9. P. Parhiz, H. Ni, V. V. Shuvaev, et al., "Physiologically based pharmacokinetic/pharmacodynamic modeling of mRNA delivery by lipid nanoparticles," *Molecular Therapy*, vol. 32, no. 4, pp. 984–998, 2024. doi:10.1016/j.ymthe.2024.02.011.
10. J. McCright, J. Yarmovsky, and K. Maisel, "Para- and transcellular transport kinetics of nanoparticles across lymphatic endothelial cells," *Molecular Pharmaceutics*, vol. 21, no. 3, pp. 1160–1169, 2024. doi:10.1021/acs.molpharmaceut.3c00720.
11. J. McCright, C. Skeen, J. Yarmovsky, and K. Maisel, "Nanoparticles with dense poly(ethylene glycol) coatings with near neutral charge are maximally transported across lymphatics and to the lymph nodes," *Acta Biomaterialia*, vol. 145, pp. 146–158, 2022. doi:10.1016/j.actbio.2022.03.054.
12. J. Di, P. Hou, C. D. Corpstein, K. Wu, Y. Xu, and T. Li, "Multiphysics modeling and simulation of local transport and absorption kinetics of intramuscularly injected lipid nanoparticles," *Journal of Controlled Release*, vol. 359, pp. 234–243, 2023. doi:10.1016/j.jconrel.2023.05.048.
13. K. Takanashi, C. W. Pouton, and A. Al-Wassiti, "Local muscle expression versus secondary lymphoid organ delivery of mRNA vaccines," *ACS Nano*, vol. 17, no. 12, pp. 11420–11432, 2023. doi:10.1021/acsnano.3c01048.
14. S. R. Chary and R. K. Jain, "Direct measurement of interstitial convection and diffusion of albumin in normal and neoplastic tissues by fluorescence photobleaching," *Proceedings of the National Academy of Sciences USA*, vol. 86, no. 14, pp. 5385–5389, 1989. doi:10.1073/pnas.86.14.5385.
15. T. C. Skalak, G. W. Schmid-Schönbein, and B. W. Zweifach, "Lymphatic transport in skeletal muscle," *Microvascular Research*, vol. 28, no. 3, pp. 311–324, 1984. doi:10.1016/0026-2862(84)90004-9.
16. G. W. Schmid-Schönbein, "Microcirculation in skeletal muscle," *Cardiovascular Research*, vol. 24, no. 8, pp. 641–649, 1990. doi:10.1093/cvr/24.8.641.
17. E. E. Walsh, R. W. Frenck Jr., A. R. Falsey, et al., "Safety and immunogenicity of two RNA-based Covid-19 vaccine candidates," *New England Journal of Medicine*, vol. 383, no. 25, pp. 2439–2450, 2020. doi:10.1056/NEJMoa2027906.
18. L. R. Baden, H. M. El Sahly, B. Essink, et al., "Efficacy and safety of the mRNA-1273 SARS-CoV-2 vaccine," *New England Journal of Medicine*, vol. 384, no. 5, pp. 403–416, 2021. doi:10.1056/NEJMoa2035389.
19. P. Hou, F. D. Zheng, C. D. Corpstein, L. Xing, and T. L. Li, "Multiphysics modeling and simulation of subcutaneous injection and absorption of biotherapeutics: Model development," *Pharmaceutical Research*, vol. 38, no. 10, pp. 1731–1747, 2021. doi:10.1007/s11095-021-03099-3.
20. S. N. Thomas and A. Schudel, "Overcoming transport barriers for interstitial-, lymphatic-, and lymph node-targeted drug delivery," *Current Opinion in Chemical Engineering*, vol. 7, pp. 65–74, 2015. doi:10.1016/j.coche.2014.11.003.
