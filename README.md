# Laminar, Thermal, Transitional & Turbulent Boundary Layer over a Flat Plate

![Flat Plate Flow Visualization](Images/1.Flat_Plate_freestream.png)

A validated, object-oriented Python framework and technical Jupyter Notebook for solving and analyzing **incompressible 2D boundary layers and convective heat transfer over a flat plate / Falkner–Skan wedge**.

> **Start here:** Open [**`Flat_Plate_Notebook.ipynb`**](Flat_Plate_Notebook.ipynb) directly on GitHub for the complete theoretical derivation, physical interpretation, and live-computed figures for every regime.

---

## Physical Regimes Covered

| Regime | Governing Model | Key Phenomena & Capabilities |
| :--- | :--- | :--- |
| **Baseline Laminar (Blasius)** | $f''' + f f'' = 0$ (RK45 + Brent shooting) | Universal similarity profile, $\delta_{99}$, $\delta^*$, $\delta^{**}$, $H = 2.591$, $C_f(x)$, two-sided drag $C_d = 2.656/\sqrt{Re_L}$ |
| **Wall Suction & Blowing** | Porous wall BC $f(0) = -\sqrt{2}\,v_w^*$ | Laminar flow control (suction $v_w^* < 0$), transpiration cooling (blowing $v_w^* > 0$), blow-off separation limit $v_w^* \approx 0.619$ |
| **Falkner–Skan Pressure Gradients** | $f''' + f f'' + \beta(1 - f'^2) = 0$ | Favorable ($\beta > 0$) vs. adverse ($\beta < 0$) pressure gradients, wedge flows $u_e \propto x^m$, separation onset $\beta_{\text{sep}} \approx -0.1988$ |
| **Thermal BL (Isothermal Wall)** | $\theta'' + Pr\, f\,\theta' = 0$ (exact Pohlhausen quadrature) | Prandtl sweep $Pr \in [0.01, 100]$ (liquid metals, air, oils), $\delta_{T,99}(x)$, local Nusselt number $Nu_x$ |
| **Constant Heat Flux Cooling** | $\phi'' + Pr\,f\phi' - Pr(1-\beta)f'\phi = 0$ (tridiagonal FD) | Electronics / avionics cooling at fixed $q_p\ [\mathrm{W/m^2}]$, 2D temperature plume $T(x,y)$, wall hot-spot growth $T_p(x) \propto \sqrt{x}$ |
| **Transition & Plate Drag Sweep** | Michel criterion $Re_{\theta,\text{tr}} = 2.9\,Re_x^{0.4}$ | Transition onset $Re_{x,\text{tr}} \approx 2.52 \times 10^6$, exact momentum-thickness stitching at $x_t$, smooth $C_d(Re_L)$ from $5\times 10^5$ to $5\times 10^7$ |
| **Turbulent Boundary Layer** | Inner mixing-length wall law + outer defect law + Log-Wake ODE | $U^+(y^+)$, viscous vs. Reynolds stress balance, defect law $F(\eta)$, Log-Wake vs. Prandtl–Schlichting & 1/7 power law |

---

## Visual Gallery

### Laminar Hydrodynamics: Blasius, Suction/Blowing & Falkner–Skan

| Baseline Blasius ($Re_L = 6.38 \times 10^5$) | Suction & Blowing ($v_w^*$) |
| :---: | :---: |
| ![Baseline Blasius](Images/blasius_baseline_Re=637502.png) | ![Suction and Blowing](Images/laminar_vw_Re=637502.png) |

| Falkner–Skan Pressure Gradients ($\beta$) | Thermal BL — Isothermal Wall ($Pr$ sweep) |
| :---: | :---: |
| ![Falkner-Skan Pressure Gradients](Images/laminar_beta_Re=637502.png) | ![Thermal BL Prandtl Sweep](Images/laminar_thermal_Re=637502.png) |

### Thermal Engineering, Transition & Turbulence

| Constant Heat Flux Equipment Cooling ($q_p = 500\ \mathrm{W/m^2}$) | Two-Sided Plate Drag $C_d(Re_L)$ |
| :---: | :---: |
| ![Constant Heat Flux Cooling](Images/laminar_const_flux_Re=637502.png) | ![Drag vs Reynolds](Images/Drag(Re).png) |

| Turbulent Wall Stresses & Defect Law | Turbulent & Transitional Profiles ($Re_L = 10^7$) |
| :---: | :---: |
| ![Turbulent Wall Stresses and Defect](Images/turbulent_wall_stresses_and_defect.png) | ![Turbulent Profiles Re=1e7](Images/turbulent_profiles_Re=1e+07.png) |

---

## Repository Structure

```text
Laminar-Thermal-Flat-Plate/
├── Flat_Plate_Notebook.ipynb   # Complete theoretical & computational Jupyter notebook (with embedded outputs)
├── FreeStream.py               # Air properties (Sutherland viscosity, ideal gas density, Pr, Re)
├── Flat_Plate.py               # Plate geometry & log-spaced streamwise / wall-normal / similarity grids
├── Shooting_Method.py          # RK45 + Brent / damped secant BVP solver with blow-up & underflow guards
├── Boundary_Layer.py           # OOP solvers: laminar, thermal (Tp & qp), turbulent (log-wake & 1/7), transitional
├── Plotting.py                 # Multi-panel matplotlib visualization utilities
├── main.py                     # Driver script regenerating all 9 figures in Images/
├── validate.py                 # Automated 50-check verification suite against textbook/course benchmarks
├── requirements.txt            # Python dependencies
└── Images/                     # Schematics and generated figures
```

---

## Quickstart

```bash
# 1. Clone the repository
git clone https://github.com/Jpescudero/Laminar-Thermal-Flat-Plate.git
cd Laminar-Thermal-Flat-Plate

# 2. Install dependencies
pip install -r requirements.txt

# 3. Run the automated validation suite (50 benchmark checks)
python validate.py

# 4. Run the full simulation driver & regenerate all plots into Images/
python main.py

# 5. Launch the interactive notebook locally
jupyter notebook Flat_Plate_Notebook.ipynb
```

---

## Validation Highlights (`validate.py`)

All **50 automated checks** pass against analytical solutions and reference tables:

- **Blasius**: $f''(0) = 0.46960$, $\lim(\eta - f) = 1.21678$, $H = 2.591$, $C_f\sqrt{Re_x} = 0.6641$, $C_d\sqrt{Re_L} = 2.6566$.
- **Falkner–Skan**: exact agreement across $\beta \in [-0.15, 1.75]$ (Cuadro 1.1).
- **Blow-off limit**: $f''(0) \to 0$ at $v_w^* = 0.619$.
- **Thermal BL**: $-\theta'(0)$ verified across $Pr \in [0.01, 100]$ (Cuadro 1.2), and constant-flux wall heat transfer $-k\,\partial T/\partial y|_0 = q_p$ recovered accurately.
- **Turbulence & Transition**: Log-Wake $C_d(Re_L = 10^7) = 0.00600$ vs. Prandtl–Schlichting $0.00601$ ($< 0.2\%$ error); wall-law $B \approx 5.31$, defect-law $\int F\,\mathrm{d}\eta \approx -1.00$, Michel $Re_{x,\text{tr}} = 2.52 \times 10^6$.

---

## Roadmap

This repository serves as the validated physics backend for an upcoming **interactive web portfolio** featuring real-time parameter sliders ($v_w^*$, $\beta$, $Pr$, $q_p$, $Re_L$) for instant visual exploration of boundary-layer physics.

## References

- H. Schlichting & K. Gersten, *Boundary-Layer Theory*, 9th ed., Springer, 2017.
- F. M. White, *Viscous Fluid Flow*, 3rd ed., McGraw-Hill, 2006.
- *Capa Límite — Mecánica de Fluidos II* (UPM / ETSIAE course notes).
- M. Rodríguez, *Capa Límite Turbulenta* (UPM / ETSIAE course notes).
- D. Apsley, *Stability and Transition* (University of Manchester notes).
