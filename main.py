"""Main driver script for laminar, thermal, turbulent, and transitional flat-plate studies."""

import numpy as np
import matplotlib.pyplot as plt

from Flat_Plate import flat_plate
from FreeStream import freestream
from Boundary_Layer import (
    laminar_boundary_layer,
    turbulent_boundary_layer,
    transition_boundary_layer,
)
from Plotting import plotting


def main(plot=False):
    # ==========================================================================
    # Problem Specification
    # ==========================================================================
    L = 1.0      # Length of the plate (m)
    Tp = 320.0   # Plate surface temperature (K)

    fp = flat_plate(L, Tp)

    # ==========================================================================
    # Laminar Case
    # ==========================================================================
    ue = 10.0  # Freestream velocity (m/s) -> Re ~ 6.38e5 (air at 300 K)
    fs = freestream(ue, L)

    delta_est = L / (fs.Re ** 0.5)
    fs.print_data(delta_est, "Laminar Case")

    fp.grid(delta_est, ue, fs.nu)

    # Parameter sweeps
    vw_list = [-2.0, -1.0, 0.0, 0.2, 0.45]
    beta_list = [-0.15, -0.1, 0.0, 0.1, 0.3, 0.5]
    Pr_list = [0.03, 0.1, 0.3, 0.71, 1.0, 10.0]

    # 0. Baseline Blasius overview
    bl_baseline = laminar_boundary_layer(fp, fs, vw=0.0, beta=0.0)
    plotting.blasius_baseline(fp, fs, bl_baseline, n=0)

    # 1. Suction / Blowing
    laminars_vw = {}
    for vw in vw_list:
        laminars_vw[str(vw)] = laminar_boundary_layer(fp, fs, vw=vw, beta=0.0)
    plotting.laminar(fp, fs, laminars_vw, delta_est, vw_list, "vw", 1)

    # 2. Falkner-Skan Pressure Gradients
    laminars_beta = {}
    for beta in beta_list:
        laminars_beta[str(beta)] = laminar_boundary_layer(fp, fs, vw=0.0, beta=beta)
    plotting.laminar(fp, fs, laminars_beta, delta_est, beta_list, "beta", 2)

    # 3. Thermal Boundary Layer (Prandtl Number sweep, Tp = const)
    laminars_pr = {}
    for pr in Pr_list:
        fs_pr = freestream(ue, L, Pr=pr)
        laminars_pr[str(pr)] = laminar_boundary_layer(fp, fs_pr, vw=0.0, beta=0.0)
    plotting.laminar_thermal(fp, fs, laminars_pr, delta_est, Pr_list, "Pr", 3)

    # 3b. Constant Heat Flux Cooling (e.g., avionics / equipment dissipating qp W/m^2)
    qp_equip = 500.0  # W/m^2
    bl_const_temp = laminar_boundary_layer(fp, fs, vw=0.0, beta=0.0, thermal_bc="const_temp")
    bl_const_flux = laminar_boundary_layer(
        fp, fs, vw=0.0, beta=0.0, thermal_bc="const_flux", qp=qp_equip
    )
    plotting.laminar_const_flux(fp, fs, bl_const_flux, bl_const_temp, 6)
    print(
        f"Equipment cooling (qp = {qp_equip:.0f} W/m^2): "
        f"Tp(x=L) = {bl_const_flux.Tp_x[-1]:.2f} K "
        f"(+{bl_const_flux.Tp_x[-1] - fs.T:.2f} K above T_inf)"
    )

    # ==========================================================================
    # Reynolds Sweep: Laminar vs. Turbulent vs. Transitional Drag
    # ==========================================================================
    # Keep flow strictly incompressible (ue = 50 m/s, M ~ 0.14) and vary plate
    # length L to sweep Re_L from 5e5 to 5e7 cleanly.
    ue_sweep = 50.0
    fs_ref = freestream(ue_sweep, 1.0)
    Re_targets = np.logspace(np.log10(5e5), np.log10(5e7), 100)

    # Critical transition Reynolds number from Michel criterion (Blasius: Re_{x,tr} ~ 2.52e6)
    Re_tr_michel = 2.521e6

    Re_vals = []
    Cd_l = []
    Cd_t_log = []
    Cd_t_7th = []
    Cd_l_t = []
    xt_over_L = []

    for Re_t in Re_targets:
        L_sweep = Re_t * fs_ref.nu / ue_sweep
        fs_s = freestream(ue_sweep, L_sweep)
        fp_s = flat_plate(L_sweep, Tp)
        delta_s_est = L_sweep / (fs_s.Re ** 0.5)
        fp_s.grid(delta_s_est, ue_sweep, fs_s.nu, n_x=500, n_y=30)

        Re_vals.append(fs_s.Re)

        # Laminar boundary layer (Michel transition criterion from stability.pdf)
        l_bl = laminar_boundary_layer(fp_s, fs_s, vw=0.0, beta=0.0, transition_model="michel")
        Cd_l.append(l_bl.Cd)
        # Use NaN when fully laminar so the plot doesn't falsely show xt/L = 0
        xt_over_L.append(l_bl.xt / L_sweep if l_bl.xt > 0.0 else np.nan)

        # Fully turbulent boundary layers (Log-Wake & 1/7 Power Law)
        t_bl_log = turbulent_boundary_layer(fp_s, fs_s, model="log_wake")
        t_bl_7th = turbulent_boundary_layer(fp_s, fs_s, model="seventh_law")
        Cd_t_log.append(t_bl_log.Cd)
        Cd_t_7th.append(t_bl_7th.Cd)

        # Transitional boundary layer (exact split at xt -> smooth Cd(Re_L))
        if l_bl.xt > 0.0:
            tl_bl = transition_boundary_layer(fp_s, fs_s, l_bl, model="log_wake")
            Cd_l_t.append(tl_bl.Cd)
        else:
            Cd_l_t.append(l_bl.Cd)

    plotting.drag_reynolds(Re_vals, Cd_l, Cd_t_log, Cd_l_t, 4, Cd_t_7th=Cd_t_7th, Re_tr=Re_tr_michel)
    plotting.xt_reynolds(Re_vals, xt_over_L, 5, Re_tr=Re_tr_michel)

    # ==========================================================================
    # Detailed Turbulent & Transitional Case (Re_L = 1e7, CL_Turbulenta.pdf)
    # ==========================================================================
    Re_turb_case = 1e7
    L_turb = Re_turb_case * fs_ref.nu / ue_sweep
    fs_turb = freestream(ue_sweep, L_turb)
    fp_turb = flat_plate(L_turb, Tp)
    fp_turb.grid(L_turb / np.sqrt(fs_turb.Re), ue_sweep, fs_turb.nu, n_x=500, n_y=120)

    l_turb = laminar_boundary_layer(fp_turb, fs_turb, vw=0.0, beta=0.0, transition_model="michel")
    t_log = turbulent_boundary_layer(fp_turb, fs_turb, model="log_wake")
    t_7th = turbulent_boundary_layer(fp_turb, fs_turb, model="seventh_law")
    tl_turb = transition_boundary_layer(fp_turb, fs_turb, l_turb, model="log_wake")

    print(
        f"Turbulent case (Re_L = {fs_turb.Re:.2e}, L = {L_turb:.2f} m): "
        f"xt/L = {tl_turb.xt/L_turb:.3f}, "
        f"Cd_lam = {l_turb.Cd:.5f}, Cd_trans = {tl_turb.Cd:.5f}, Cd_turb = {t_log.Cd:.5f}"
    )

    plotting.turbulent_profiles(fp_turb, fs_turb, l_turb, t_log, t_7th, tl_turb, 7)
    plotting.turbulent_wall_stresses(8)

    if plot:
        plt.show()


if __name__ == "__main__":
    main(plot=True)
