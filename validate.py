"""Validation suite comparing Class/ solvers against the course notes.

Checks:
1. Freestream air properties at 300 K (Sutherland law, ideal gas, Prandtl).
2. Blasius exact constants (Capa_Limite_MF-II.pdf Section 1.3).
3. Falkner-Skan Cuadro 1.1 (Capa_Limite_MF-II.pdf p. 17).
4. Suction / blowing critical separation vw* = 0.619 (p. 15).
5. Thermal boundary layer Cuadro 1.2 (Capa_Limite_MF-II.pdf p. 20).
6. Turbulent log-wake & 1/7 law models (CL_Turbulenta.pdf Eq. 66-75).
7. Michel transition criterion (stability.pdf Eq. 21) & smooth Cd(Re).
"""

import numpy as np

from FreeStream import freestream
from Flat_Plate import flat_plate
from Boundary_Layer import (
    laminar_boundary_layer,
    turbulent_boundary_layer,
    transition_boundary_layer,
)


def check_close(name, actual, expected, rtol=1e-2, atol=1e-4):
    ok = np.isclose(actual, expected, rtol=rtol, atol=atol)
    status = "PASS" if ok else "FAIL"
    print(f"[{status}] {name:42s}: got {actual:10.5f}, expected {expected:10.5f}")
    return bool(ok)


def run_validation():
    all_ok = True

    print("=== 1. Freestream Air Properties (T=300 K, P=101325 Pa) ===")
    fs = freestream(10.0, 1.0)
    all_ok &= check_close("mu (Pa*s) x 1e5", fs.mu * 1e5, 1.8459, rtol=1e-3)
    all_ok &= check_close("rho (kg/m^3)", fs.rho, 1.1768, rtol=1e-3)
    all_ok &= check_close("nu (m^2/s) x 1e5", fs.nu * 1e5, 1.5685, rtol=1e-3)
    all_ok &= check_close("Pr (air)", fs.Pr, 0.708, rtol=1e-2)
    all_ok &= check_close("Re (ue=10, L=1)", fs.Re, 637534.0, rtol=1e-3)

    fp = flat_plate(1.0, 320.0)
    delta_est = 1.0 / np.sqrt(fs.Re)
    fp.grid(delta_est, fs.ue, fs.nu)

    print("\n=== 2. Blasius Flat Plate (Capa_Limite_MF-II.pdf Eq. 1.41-1.45) ===")
    bl = laminar_boundary_layer(fp, fs, vw=0.0, beta=0.0)
    all_ok &= check_close("f''(0)", bl.fdd[0], 0.46960, rtol=1e-3)
    all_ok &= check_close("lim(eta - f)", bl.eta_full[-1] - bl.f_full[-1], 1.21678, rtol=2e-3)
    all_ok &= check_close("delta* * sqrt(Rex) / x", (bl.delta_s * np.sqrt(bl.Rex) / fp.x)[-1], 1.7208, rtol=2e-3)
    all_ok &= check_close("delta** * sqrt(Rex) / x", (bl.delta_ss * np.sqrt(bl.Rex) / fp.x)[-1], 0.6641, rtol=2e-3)
    all_ok &= check_close("Shape factor H", bl.H[-1], 2.591, rtol=2e-3)
    all_ok &= check_close("cf * sqrt(Rex)", (bl.cf * np.sqrt(bl.Rex))[-1], 0.6641, rtol=2e-3)
    all_ok &= check_close("Cd (2-sided) * sqrt(Re_L)", bl.Cd * np.sqrt(fs.Re), 2.6565, rtol=5e-3)
    all_ok &= check_close("Temp(y=0) == Tp", float(bl.Temp[0, -1]), fp.Tp, rtol=1e-4)
    all_ok &= check_close("Temp(y=inf) == T_inf", float(bl.Temp[-1, -1]), fs.T, rtol=1e-3)

    print("\n=== 3. Falkner-Skan Cuadro 1.1 (Capa_Limite_MF-II.pdf p. 17) ===")
    cuadro_1_1 = [
        (-0.15, 0.2166, 1.6467),
        (-0.05, 0.4004, 1.3125),
        (0.0, 0.4696, 1.2169),
        (0.1, 0.5871, 1.0803),
        (0.4, 0.8545, 0.8527),
        (1.0, 1.2326, 0.6481),
        (1.75, 1.5857, 0.5253),
    ]
    for beta_val, fdd_ref, disp_ref in cuadro_1_1:
        fs_bl = laminar_boundary_layer(fp, fs, vw=0.0, beta=beta_val)
        all_ok &= check_close(f"beta={beta_val:5.2f} f''(0)", fs_bl.fdd[0], fdd_ref, rtol=5e-3, atol=2e-3)
        all_ok &= check_close(
            f"beta={beta_val:5.2f} lim(eta-f)",
            fs_bl.eta_full[-1] - fs_bl.f_full[-1],
            disp_ref,
            rtol=5e-3,
            atol=2e-3,
        )

    print("\n=== 4. Suction / Blowing (Capa_Limite_MF-II.pdf p. 15) ===")
    bl_suck = laminar_boundary_layer(fp, fs, vw=-1.0, beta=0.0)
    bl_blow = laminar_boundary_layer(fp, fs, vw=0.619, beta=0.0)
    all_ok &= check_close("Suction (vw=-1) thins delta*", float(bl_suck.delta_s[-1] < bl.delta_s[-1]), 1.0)
    all_ok &= check_close("Suction (vw=-1) delta* > 0", float(bl_suck.delta_s[-1] > 0.0), 1.0)
    all_ok &= check_close("Blowing sep (vw=0.619) f''(0)~0", bl_blow.fdd[0], 0.0, rtol=1e-2, atol=5e-3)

    print("\n=== 5. Thermal BL Cuadro 1.2 (Capa_Limite_MF-II.pdf p. 20) ===")
    cuadro_1_2 = [
        (0.01, 0.0730),
        (0.03, 0.1195),
        (0.1, 0.1981),
        (0.3, 0.3037),
        (1.0, 0.4696),
        (10.0, 1.0297),
        (100.0, 2.2231),
    ]
    for pr_val, dtheta_ref in cuadro_1_2:
        fs_pr = freestream(10.0, 1.0, Pr=pr_val)
        th_bl = laminar_boundary_layer(fp, fs_pr, vw=0.0, beta=0.0)
        all_ok &= check_close(f"Pr={pr_val:6.2f} -theta'(0)", -th_bl.thetad_full[0], dtheta_ref, rtol=1.5e-2, atol=1e-3)

    print("\n=== 5b. Constant Heat Flux BL (qp = 500 W/m^2) ===")
    qp_test = 500.0
    # Exact similarity coefficients Nu/(Rex^0.5 * Pr^(1/3)) (approx. rule: 0.453, large-Pr limit: 0.464)
    for pr_val, ref_coeff in ((0.71, 0.457), (1.0, 0.459), (10.0, 0.463)):
        fs_pr = freestream(10.0, 1.0, Pr=pr_val)
        cf_bl = laminar_boundary_layer(
            fp, fs_pr, vw=0.0, beta=0.0, thermal_bc="const_flux", qp=qp_test
        )
        nu_coeff = cf_bl.Nu[-1] / (np.sqrt(cf_bl.Rex[-1]) * (pr_val ** (1.0 / 3.0)))
        all_ok &= check_close(f"Pr={pr_val:5.2f} Nu/(Rex^0.5*Pr^1/3)", nu_coeff, ref_coeff, rtol=5e-3)
    cf_air = laminar_boundary_layer(fp, fs, vw=0.0, beta=0.0, thermal_bc="const_flux", qp=qp_test)
    all_ok &= check_close("const_flux Temp(y=0) == Tp_x", float(cf_air.Temp[0, -1]), float(cf_air.Tp_x[-1]), rtol=1e-4)
    all_ok &= check_close("const_flux Temp(y=inf) == T_inf", float(cf_air.Temp[-1, -1]), fs.T, rtol=1e-3)
    # Check wall heat flux -k * dT/dy|_{y=0} == qp at x = L (using 1-sided 2nd order FD)
    dy_wall = fp.y[1] - fp.y[0]
    dT_dy0 = (-3.0 * cf_air.Temp[0, -1] + 4.0 * cf_air.Temp[1, -1] - cf_air.Temp[2, -1]) / (2.0 * dy_wall)
    qp_num = -fs.k * dT_dy0
    all_ok &= check_close("const_flux -k*dT/dy(0) == qp", float(qp_num), qp_test, rtol=3e-2)

    print("\n=== 6. Turbulent Models (CL_Turbulenta.pdf Eq. 66-75) at Re=1e7 ===")
    ue_t = 50.0
    fs_ref = freestream(ue_t, 1.0)
    L_1e7 = 1e7 * fs_ref.nu / ue_t
    fs_t = freestream(ue_t, L_1e7)
    fp_t = flat_plate(L_1e7, 320.0)
    fp_t.grid(L_1e7 / np.sqrt(fs_t.Re), ue_t, fs_t.nu)

    t_log = turbulent_boundary_layer(fp_t, fs_t, model="log_wake")
    t_7th = turbulent_boundary_layer(fp_t, fs_t, model="seventh_law")
    t_rod = turbulent_boundary_layer(fp_t, fs_t, model="seventh_law_rodriguez")

    # Schoenherr / White / Prandtl-Schlichting reference at Re_x = 1e7
    Cd_PS_1e7 = 2.0 * 0.455 / (np.log10(1e7) ** 2.58)
    all_ok &= check_close("log_wake cf(Re=1e7)", t_log.cf[-1], 0.00245, rtol=0.08)
    all_ok &= check_close("log_wake Cd(Re=1e7) vs Prandtl-Schl.", t_log.Cd, Cd_PS_1e7, rtol=0.01)
    all_ok &= check_close("7th_law cf(Re=1e7) = 0.0592*Re^-0.2", t_7th.cf[-1], 0.0592 * (1e7 ** -0.2), rtol=1e-3)
    all_ok &= check_close("7th_law Cd(Re=1e7) = 0.148*Re^-0.2", t_7th.Cd, 0.148 * (1e7 ** -0.2), rtol=1e-2)
    all_ok &= check_close("7th_rodriguez cf(Re=1e7) ~ 0.027*Re^-1/7", t_rod.cf[-1], 0.027 * (1e7 ** (-1.0 / 7.0)), rtol=0.03)
    all_ok &= check_close("7th_law u(y=inf) == ue", float(t_7th.u[-1, -1]), ue_t, rtol=1e-4)
    all_ok &= check_close("7th_law u(y=0) == 0", float(t_7th.u[0, -1]), 0.0, atol=1e-8)

    # Wall-law & defect-law checks (CL_Turbulenta.pdf Eq. 38-39, 63-65)
    wall = turbulent_boundary_layer.wall_law_profile()
    m_wall = (wall["y_plus"] > 200) & (wall["y_plus"] < 1000)
    B_eff = float(np.mean(wall["U_plus"][m_wall] - (1.0 / 0.41) * np.log(wall["y_plus"][m_wall])))
    all_ok &= check_close("wall_law log intercept B (Eq. 39)", B_eff, 5.3, rtol=0.02)
    defect = turbulent_boundary_layer.defect_law_profile()
    int_F = float(getattr(np, "trapezoid", np.trapz)(defect["F"], defect["eta"]))
    all_ok &= check_close("defect_law int(F d_eta) (fn. 3)", int_F, -1.0, rtol=0.01)
    m_def = (defect["eta"] > 0.002) & (defect["eta"] < 0.02)
    A_eff = float(np.mean(defect["F"][m_def] - (1.0 / 0.41) * np.log(defect["eta"][m_def])))
    all_ok &= check_close("defect_law log intercept A(0)", A_eff, 0.62, rtol=0.06)

    print("\n=== 7. Transition (stability.pdf Eq. 21) & Non-Mutation ===")
    l_1e7 = laminar_boundary_layer(fp_t, fs_t, vw=0.0, beta=0.0, transition_model="michel")
    Re_x_tr = l_1e7.xt * ue_t / fs_t.nu
    all_ok &= check_close("Michel Re_{x,tr} / 1e6", Re_x_tr / 1e6, 2.50, rtol=0.02)

    cf_before = l_1e7.cf.copy()
    tl_1e7 = transition_boundary_layer(fp_t, fs_t, l_1e7, model="log_wake")
    all_ok &= check_close("l_bl not mutated by transition", float(np.allclose(l_1e7.cf, cf_before)), 1.0)
    all_ok &= check_close("Cd_lam < Cd_trans < Cd_turb", float(l_1e7.Cd < tl_1e7.Cd < t_log.Cd), 1.0)

    print("\n" + ("ALL CHECKS PASSED!" if all_ok else "SOME CHECKS FAILED!"))
    if not all_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    run_validation()
