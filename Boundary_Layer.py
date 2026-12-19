"""Boundary layer models for a flat plate / Falkner-Skan wedge.

Equations follow the course notes:
- Laminar (Blasius, suction/blowing, Falkner-Skan, thermal): Capa_Limite_MF-II.pdf
- Turbulent (log-wake equilibrium & 1/7 power law): CL_Turbulenta.pdf (M. Rodriguez)
- Transition (Michel criterion): stability.pdf (D. Apsley) & Cebeci/Smith
"""

import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.linalg import solve_banded

from Shooting_Method import shooting_method

_trapz = getattr(np, "trapezoid", np.trapz)


class boundary_layer:
    """Base boundary layer class with common properties and drag integration."""

    def __init__(self, *args, **kwargs):
        self.Rex = np.array([])
        self.delta = np.array([])
        self.delta_s = np.array([])
        self.delta_ss = np.array([])
        self.H = np.array([])
        self.tw = np.array([])
        self.cf = np.array([])

        # Drag coefficients
        self.Cd = 0.0      # Two-sided plate drag coefficient (ref. planform area w*L)
        self.Cf_avg = 0.0  # One-sided mean skin-friction coefficient (Cd / 2)

        # 2D velocity fields
        self.u = np.array([])
        self.v = np.array([])

    def Drag(self, L, w, ue, rho, x, leading_edge_exp=None):
        """Integrate wall shear stress along both sides of the plate.

        Parameters
        ----------
        leading_edge_exp : float or None
            Optional power-law exponent p of tau_w ~ x^(-p) near x = 0 to add
            the analytic leading-edge contribution on [0, x[0]] (e.g., 0.5 for
            Blasius laminar, 0.2 for 1/7 turbulent).
        """
        integral = float(_trapz(self.tw, x))
        if leading_edge_exp is not None and x[0] > 0.0 and leading_edge_exp < 1.0:
            integral += float(self.tw[0] * x[0] / (1.0 - leading_edge_exp))
        D = 2.0 * w * integral
        self.Cd = (2.0 * D) / (rho * ue ** 2 * w * L)
        self.Cf_avg = 0.5 * self.Cd


# ===========================================================================
# Turbulent Boundary Layer (CL_Turbulenta.pdf, M. Rodriguez)
# ===========================================================================

class turbulent_boundary_layer(boundary_layer):
    """Incompressible zero-pressure-gradient turbulent boundary layer."""

    # Universal constants from CL_Turbulenta.pdf (Section 3.3, 4, 5.1)
    KAPPA = 0.41
    B = 5.3
    A0 = 0.62        # A(Pi=0) for zero pressure gradient -> B - A = 4.68
    C_WALL = 36.5    # Mixing-length damping constant in Eq. (38)-(39)
    C_OUTER = 1.0 / 44.0  # Outer eddy-viscosity constant in Eq. (65)
    CLAUSER_G = 6.1  # Clauser equilibrium shape parameter for ZPG

    def __init__(self, fp, fs, model="log_wake"):
        super().__init__()
        self.model = model
        self.Delta = np.array([])   # Clauser normalized thickness (Eq. 8)
        self.u_s = np.array([])     # Friction velocity u_* (m/s)
        self.solve(fp, fs, model)

    @classmethod
    def wall_law_profile(cls, y_plus_max=3000.0, n_pts=1500):
        """Universal near-wall velocity profile U+(y+) and shear stresses.

        Implements CL_Turbulenta.pdf Eq. (37)-(39) (Figs. 1 and 2):
            l+(y+) = kappa * y+ * (1 - exp(-y+ / C))
            U+(y+) = int_0^{y+} d(xi) / (1 + l+(xi))
            tau_v+ = 1 / (1 + l+),   G = -<u'v'> / u*^2 = l+ / (1 + l+)
        """
        yp = np.logspace(-1, np.log10(y_plus_max), n_pts)
        lp = cls.KAPPA * yp * (1.0 - np.exp(-yp / cls.C_WALL))
        dUp = 1.0 / (1.0 + lp)
        # Include linear sublayer contribution [0, yp[0]]
        Up = cumulative_trapezoid(dUp, yp, initial=0.0) + yp[0]
        tau_visc = dUp
        tau_turb = lp * dUp
        return {
            "y_plus": yp,
            "U_plus": Up,
            "l_plus": lp,
            "tau_visc": tau_visc,
            "tau_turb": tau_turb,
        }

    @classmethod
    def defect_law_profile(cls, eta_max=1.5, n_pts=2500):
        """Zero-pressure-gradient velocity defect law F(eta) = (U - Ue) / u*.

        Implements CL_Turbulenta.pdf Eq. (63)-(65) (Fig. 4):
            -eta * dF/deta = dG/deta,   G = (l_T / Delta) * dF/deta
            l_T / Delta = C_outer * (1 - exp(-kappa * eta / C_outer))
        """
        k = cls.KAPPA
        C_o = cls.C_OUTER
        eta = np.logspace(-4, np.log10(eta_max), n_pts)

        def nu_t(e):
            return C_o * (1.0 - np.exp(-k * e / C_o))

        def rhs(e, g):
            return [-e * g[0] / nu_t(e)]

        sol = solve_ivp(rhs, (float(eta[0]), float(eta[-1])), [1.0], t_eval=eta, rtol=1e-10, atol=1e-12)
        if not sol.success:
            raise RuntimeError(f"Defect-law ODE failed: {sol.message}")
        G = sol.y[0]
        Fp = G / nu_t(eta)
        # Integrate backward from infinity where F -> 0
        F = cumulative_trapezoid(Fp[::-1], eta[::-1], initial=0.0)[::-1]
        return {
            "eta": eta,
            "F": F,
            "G": G,
            "nu_t": nu_t(eta),
        }

    @classmethod
    def composite_velocity_profile(cls, Re_x_val, n_pts=400):
        """Velocity profile u/ue vs y/delta_99 from the defect law at a given Re_x.

        Reproduces Fig. 9 of CL_Turbulenta.pdf (for comparison with (y/delta)^(1/7)).
        """
        Re_x_arr = np.logspace(2.0, np.log10(max(float(Re_x_val), 1e3)), 300)
        Re_x_ext = np.concatenate([[0.0], Re_x_arr])
        Re_ds = float(cls._solve_log_wake_ode(Re_x_ext, 1.0)[-1])
        u_s_ue = 1.0 / ((1.0 / cls.KAPPA) * np.log(Re_ds) + (cls.B - cls.A0))

        defect = cls.defect_law_profile()
        wall = cls.wall_law_profile(y_plus_max=max(500.0, Re_ds * 2.0), n_pts=1200)

        # Outer solution: u/ue = 1 + (u*/ue) * F(y / Delta)
        F_99 = -0.01 / u_s_ue
        eta_99 = float(np.interp(F_99, defect["F"], defect["eta"]))
        y_over_delta = np.linspace(0.0, 1.25, n_pts)
        eta_vals = y_over_delta * eta_99
        y_plus_vals = eta_vals * Re_ds  # since y+/eta = u*Delta/nu = Re_delta*

        u_outer = 1.0 + u_s_ue * np.interp(eta_vals, defect["eta"], defect["F"])
        u_inner = u_s_ue * np.interp(y_plus_vals, wall["y_plus"], wall["U_plus"])

        # Smooth blend in overlap/sublayer region (inner valid for y+ < 60, outer above)
        blend = np.where(y_plus_vals < 1.0, 0.0, np.clip((y_plus_vals - 20.0) / 60.0, 0.0, 1.0))
        u_over_ue = np.clip((1.0 - blend) * u_inner + blend * u_outer, 0.0, 1.0)
        u_over_ue[0] = 0.0
        return y_over_delta, u_over_ue, u_s_ue, eta_99

    @classmethod
    def _solve_log_wake_ode(cls, Re_x, Re_delta_s_0):
        """Integrate d(Re_delta*)/d(Re_x) = 1 / ((1/kappa)*ln(Re_delta*) + B - A)^2.

        CL_Turbulenta.pdf Eq. (66)-(67).
        """
        k = cls.KAPPA
        BA = cls.B - cls.A0

        def rhs(_rex, red):
            val = max(float(red[0]), 1.0)
            denom = (1.0 / k) * np.log(val) + BA
            return [1.0 / (denom ** 2)]

        sol = solve_ivp(
            rhs,
            (float(Re_x[0]), float(Re_x[-1])),
            [max(float(Re_delta_s_0), 1.0)],
            method="RK45",
            t_eval=Re_x,
            rtol=1e-9,
            atol=1e-10,
        )
        if not sol.success:
            raise RuntimeError(f"Turbulent log-wake ODE failed: {sol.message}")
        return sol.y[0]

    def seventh_law(self, ue, rho, mu, nu, x):
        """Prandtl 1/7 power-law turbulent boundary layer (Schlichting/White).

        Self-consistent with Karman momentum integral d(theta)/dx = cf/2:
            delta    = 0.380 * x * Re_x^(-1/5)
            delta*   = delta / 8     = 0.0475 * x * Re_x^(-1/5)
            delta**  = (7/72)*delta  = 0.0369 * x * Re_x^(-1/5)
            cf       = 0.0592 * Re_x^(-1/5)
        """
        self.Rex = ue * x / nu
        rex_m15 = self.Rex ** (-0.2)

        self.delta = 0.38 * x * rex_m15
        self.delta_s = self.delta / 8.0
        self.delta_ss = (7.0 / 72.0) * self.delta
        self.H = self.delta_s / self.delta_ss  # 9/7 = 1.2857

        # Corrected: cf scales with Re_x^(-1/5) (NOT Re_delta^(-1/5))
        self.cf = 0.0592 * rex_m15
        self.tw = 0.5 * rho * ue ** 2 * self.cf
        self.u_s = np.sqrt(self.tw / rho)
        self.Delta = ue * self.delta_s / self.u_s

    def seventh_law_rodriguez(self, ue, rho, mu, nu, x):
        """Simplified 1/7 power law from CL_Turbulenta.pdf Eq. (71)-(75).

        Uses cf = a * Re_delta^(-1/6) with a = 0.02 -> Re_delta = (6*a*Re_x)^(6/7).
        """
        a = 0.02
        self.Rex = ue * x / nu
        Re_delta = (6.0 * a * self.Rex) ** (6.0 / 7.0)

        self.delta = nu * Re_delta / ue
        self.delta_s = self.delta / 8.0
        self.delta_ss = (7.0 / 72.0) * self.delta
        self.H = self.delta_s / self.delta_ss

        self.cf = a * (Re_delta ** (-1.0 / 6.0))
        self.tw = 0.5 * rho * ue ** 2 * self.cf
        self.u_s = np.sqrt(self.tw / rho)
        self.Delta = ue * self.delta_s / self.u_s

    def log_wake(self, ue, rho, mu, nu, x):
        """Log-law equilibrium turbulent boundary layer (CL_Turbulenta.pdf Eq. 66-67)."""
        self.Rex = ue * x / nu
        k = self.KAPPA
        BA = self.B - self.A0

        # Safe starting condition at Re_x[0]: integrate from Re_x = 0 with Re_delta* = 1
        # so the denominator (1/k)*ln(Re_delta*) + B - A never approaches zero.
        Re_x_ext = np.concatenate([[0.0], self.Rex])
        Re_delta_s = self._solve_log_wake_ode(Re_x_ext, Re_delta_s_0=1.0)[1:]

        u_s_over_ue = 1.0 / ((1.0 / k) * np.log(Re_delta_s) + BA)
        self.u_s = ue * u_s_over_ue

        # Displacement thickness (Eq. 66) & Clauser normalized thickness Delta (Eq. 8)
        self.delta_s = nu * Re_delta_s / ue
        self.Delta = ue * self.delta_s / self.u_s

        # 99% boundary layer thickness (~0.30 * Delta from Fig. 4 of CL_Turbulenta.pdf)
        self.delta = 0.30 * self.Delta

        # Second-order momentum thickness theta = delta* * (1 - G * u_*/ue)
        # (reduces to theta ~ delta* at very high Re as in Eq. 51 of CL_Turbulenta.pdf)
        self.delta_ss = self.delta_s * np.maximum(0.5, 1.0 - self.CLAUSER_G * u_s_over_ue)
        self.H = self.delta_s / self.delta_ss

        # Wall shear stress & local skin friction
        self.tw = rho * (self.u_s ** 2)
        self.cf = self.tw / (0.5 * rho * ue ** 2)

    def grid_values(self, ue, Y):
        """Evaluate 2D velocity field u(x, y) using the 1/7 power-law profile."""
        ratio = np.clip(Y / self.delta[np.newaxis, :], 0.0, 1.0)
        self.u = ue * (ratio ** (1.0 / 7.0))
        self.v = np.zeros_like(self.u)

    def solve(self, fp, fs, model):
        ue, rho, mu, nu = fs.ue, fs.rho, fs.mu, fs.nu
        x, L, w, Y = fp.x, fp.L, fp.w, fp.Y

        if model == "seventh_law":
            self.seventh_law(ue, rho, mu, nu, x)
            le_exp = 0.2
        elif model == "seventh_law_rodriguez":
            self.seventh_law_rodriguez(ue, rho, mu, nu, x)
            le_exp = 1.0 / 7.0
        elif model == "log_wake":
            self.log_wake(ue, rho, mu, nu, x)
            le_exp = 0.2
        else:
            raise ValueError(f"Unknown turbulent model '{model}'.")

        self.Drag(L, w, ue, rho, x, leading_edge_exp=le_exp)
        self.grid_values(ue, Y)


# ===========================================================================
# Laminar Boundary Layer (Capa_Limite_MF-II.pdf Sections 1.3, 1.4, 1.5)
# ===========================================================================

class laminar_boundary_layer(boundary_layer):
    """Self-similar laminar boundary layer (Blasius, suction/blowing, Falkner-Skan, thermal)."""

    def __init__(
        self,
        fp,
        fs,
        vw=0.0,
        beta=0.0,
        transition_model="michel",
        thermal_bc="const_temp",
        qp=500.0,
    ):
        super().__init__()
        self.vw = float(vw)
        self.beta = float(beta)
        self.transition_model = transition_model
        if thermal_bc not in ("const_temp", "const_flux"):
            raise ValueError(
                f"Unknown thermal_bc '{thermal_bc}'. Use 'const_temp' or 'const_flux'."
            )
        self.thermal_bc = thermal_bc
        self.qp = float(qp)  # Prescribed wall heat flux (W/m^2) when thermal_bc='const_flux'

        # Boundary conditions (Eq. 1.46, 1.51, 1.52):
        # f(0) = -sqrt(2 - beta) * vw  (reduces to -sqrt(2)*vw for Blasius beta = 0)
        self.f0 = [-np.sqrt(2.0 - self.beta) * self.vw, 0.0, 0.0]
        self.finf = [0.0, 1.0, 0.0]
        self.theta0 = [1.0, 0.0]
        self.thetainf = [0.0, 0.0]

        # Velocity similarity solution (evaluated on fp.eta)
        self.eta = np.array([])
        self.f = np.array([])
        self.fd = np.array([])
        self.fdd = np.array([])

        # Thermal similarity solution (evaluated on fp.eta and adaptive eta_thermal)
        self.eta_thermal = np.array([])
        self.phi_full = np.array([])
        self.phid_full = np.array([])
        self.theta_full = np.array([])
        self.thetad_full = np.array([])
        self.theta = np.array([])
        self.thetad = np.array([])
        self.delta_T = np.array([])
        self.Nu = np.array([])
        self.Tp_x = np.array([])
        self.Temp = np.array([])

        # Transition location xt (0.0 if fully laminar over plate)
        self.xt = 0.0

        # Edge velocity distribution ue(x)
        self.ue = np.array([])

        self.solve(fp, fs, self.vw, self.beta)

    def fblasius(self, f, eta, beta):
        """Falkner-Skan / Blasius ODE (Capa_Limite_MF-II.pdf Eq. 1.52)."""
        return [f[1], f[2], -f[0] * f[2] - beta * (1.0 - f[1] ** 2)]

    def fthermal(self, theta, eta_val, Pr, f_arr, eta_arr):
        """Thermal boundary layer ODE (Capa_Limite_MF-II.pdf Eq. 1.65).

        For eta > eta_arr[-1], uses exact asymptotic linear growth
        f(eta) = f(eta_end) + (eta - eta_end) since f'(infinity) = 1.
        """
        if eta_val <= eta_arr[-1]:
            f_val = float(np.interp(eta_val, eta_arr, f_arr))
        else:
            f_val = float(f_arr[-1] + (eta_val - eta_arr[-1]))
        return [theta[1], -Pr * f_val * theta[1]]

    def _solve_thermal_exact(self, Pr, eta_vel, f_vel):
        """Solve theta'' + Pr*f(eta)*theta' = 0 using Pohlhausen quadrature + shooting check.

        Uses an adaptive domain eta_max_th ~ 14 / sqrt(Pr) so low-Pr fluids
        (e.g. Pr = 0.01, 0.03, 0.1) decay smoothly to 0 without clipping.
        Capa_Limite_MF-II.pdf Eq. (1.67)-(1.68).
        """
        eta_max_th = max(float(eta_vel[-1]), 14.0 / np.sqrt(max(Pr, 1e-4)))
        n_pts = max(800, int(40 * eta_max_th))
        # Fine spacing near wall (important for high Pr) plus extended tail for low Pr
        eta_inner = np.linspace(0.0, min(6.0, eta_max_th), 601)
        if eta_max_th > 6.0:
            eta_outer = np.linspace(6.0, eta_max_th, max(400, n_pts - 600))[1:]
            eta_th = np.concatenate([eta_inner, eta_outer])
        else:
            eta_th = eta_inner

        # Evaluate f(eta) on eta_th with exact far-field extension f' -> 1
        f_th = np.where(
            eta_th <= eta_vel[-1],
            np.interp(eta_th, eta_vel, f_vel),
            f_vel[-1] + (eta_th - eta_vel[-1]),
        )

        # Cumulative integral F(eta) = int_0^eta f(xi) dxi
        d_eta = np.diff(eta_th)
        F_cum = np.concatenate([[0.0], np.cumsum(0.5 * (f_th[:-1] + f_th[1:]) * d_eta)])

        # Integrand exp(-Pr * F(eta)), clipped for numerical safety at large Pr
        exponent = np.clip(-Pr * F_cum, -700.0, 50.0)
        E = np.exp(exponent)

        # Cumulative integral from 0 to eta
        I_cum = np.concatenate([[0.0], np.cumsum(0.5 * (E[:-1] + E[1:]) * d_eta)])
        I_total = I_cum[-1]

        theta_full = 1.0 - I_cum / I_total
        thetad_full = -E / I_total
        return eta_th, theta_full, thetad_full

    def _solve_thermal_const_flux(self, Pr, beta, eta_vel, f_vel, fd_vel):
        """Solve the constant-heat-flux thermal similarity ODE via tridiagonal FD:

            phi'' + Pr * f * phi' - Pr * (1 - beta) * f' * phi = 0
            phi'(0) = -1,   phi(infinity) = 0

        where T(x, y) - T_inf = (q_p / k) * sqrt((2 - beta) * nu * x / u_e) * phi(eta).
        Uses a non-uniform grid (fine near the wall, long tail for low Pr) and
        scipy.linalg.solve_banded for unconditional stability across Pr.
        """
        eta_max_th = max(float(eta_vel[-1]), 14.0 / np.sqrt(max(Pr, 1e-4)))
        # Fine grid near the wall for high Pr, coarser tail for low Pr
        n_inner = 800
        eta_inner = np.linspace(0.0, min(6.0, eta_max_th), n_inner + 1)
        if eta_max_th > 6.0:
            n_outer = max(600, int(35 * (eta_max_th - 6.0)))
            eta_outer = np.linspace(6.0, eta_max_th, n_outer + 1)[1:]
            eta_th = np.concatenate([eta_inner, eta_outer])
        else:
            eta_th = eta_inner

        # Evaluate f and f' on eta_th with exact far-field extension (f' -> 1)
        f_th = np.where(
            eta_th <= eta_vel[-1],
            np.interp(eta_th, eta_vel, f_vel),
            f_vel[-1] + (eta_th - eta_vel[-1]),
        )
        fd_th = np.interp(eta_th, eta_vel, fd_vel)

        n = len(eta_th)
        ab = np.zeros((3, n))
        rhs = np.zeros(n)

        # Wall BC at i = 0: phi'(0) = -1, with phi''(0) = Pr * f(0) from the ODE
        h0 = eta_th[1] - eta_th[0]
        ab[1, 0] = 1.0
        ab[0, 1] = -1.0
        rhs[0] = h0 - 0.5 * (h0 ** 2) * Pr * f_th[0]

        # Interior nodes i = 1 .. n - 2 (2nd-order non-uniform FD stencil)
        hm = eta_th[1:-1] - eta_th[:-2]
        hp = eta_th[2:] - eta_th[1:-1]
        hsum = hm + hp

        b = Pr * f_th[1:-1]
        c = Pr * (1.0 - beta) * fd_th[1:-1]

        a_low = (2.0 - b * hp) / (hm * hsum)
        a_diag = -2.0 / (hm * hp) + b * (hp - hm) / (hm * hp) - c
        a_up = (2.0 + b * hm) / (hp * hsum)

        idx = np.arange(1, n - 1)
        ab[2, idx - 1] = a_low
        ab[1, idx] = a_diag
        ab[0, idx + 1] = a_up

        # Far-field BC at i = n - 1: phi(eta_max) = 0
        ab[1, n - 1] = 1.0
        rhs[n - 1] = 0.0

        phi_full = solve_banded((1, 1), ab, rhs)
        phid_full = np.gradient(phi_full, eta_th, edge_order=2)
        phid_full[0] = -1.0

        return eta_th, phi_full, phid_full

    def x_values(self, eta_vel, beta, ue_ref, rho, mu, nu, x, Pr):
        """Compute streamwise boundary-layer properties (Eq. 1.53-1.56, 1.74)."""
        m = beta / (2.0 - beta)
        self.Rex = self.ue * x / nu

        # 99% hydrodynamic boundary layer thickness
        eta_99 = float(np.interp(0.99, self.fd_full, eta_vel))
        self.delta = eta_99 * x * np.sqrt((2.0 - beta) / self.Rex)

        # Displacement thickness integral: int_0^inf (1 - f') d_eta = (eta_end - f_end) + f(0)
        # Reduces to lim_{eta->inf}(eta - f) when f(0) = 0 (Eq. 1.55)
        disp_int = float((eta_vel[-1] - self.f_full[-1]) + self.f_full[0])
        self.delta_s = x * np.sqrt((2.0 - beta) / self.Rex) * disp_int

        # Momentum thickness integral: int_0^inf f'*(1 - f') d_eta
        # Identical to (f''(0) - f(0) - beta * disp_int) / (1 + beta) (Eq. 1.56 when f(0) = 0)
        mom_int = float(_trapz(self.fd_full * (1.0 - self.fd_full), eta_vel))
        self.delta_ss = x * np.sqrt((2.0 - beta) / self.Rex) * mom_int

        # Shape factor H = delta* / delta** (2.591 for Blasius)
        self.H = self.delta_s / self.delta_ss

        # Wall shear stress (Eq. 1.53) and skin friction coefficient (Eq. 1.54)
        self.tw = rho * (self.ue ** 2) * self.fdd_full[0] * np.sqrt((m + 1.0) / (2.0 * self.Rex))
        self.cf = 2.0 * self.fdd_full[0] / np.sqrt((2.0 - beta) * self.Rex)

        # Local Nusselt number (Eq. 1.74)
        self.Nu = -np.sqrt(self.Rex / (2.0 - beta)) * self.thetad_full[0]

        # 99% thermal boundary layer thickness (where theta drops to 0.01)
        # theta_full is monotonically decreasing from 1 -> 0, so reverse for np.interp
        eta_T99 = float(np.interp(0.01, self.theta_full[::-1], self.eta_thermal[::-1]))
        self.delta_T = eta_T99 * x * np.sqrt((2.0 - beta) / self.Rex)

        # Transition criterion (Michel)
        Re_theta = (self.delta_ss * self.ue) / nu
        if self.transition_model == "michel":
            # David Apsley stability.pdf Eq. (21): Re_theta = 2.9 * Re_x^0.4
            # Gives Re_{x,tr} = 2.5e6 for Blasius flat plate
            Re_theta_crit = 2.9 * (self.Rex ** 0.4)
        elif self.transition_model == "michel_cebeci":
            # Cebeci/Smith empirical Michel fit (4e5 < Re_x < 7e6):
            # Re_theta = 1.535 * Re_x^0.444 -> Re_{x,tr} = 3.16e6 for Blasius
            Re_theta_crit = 1.535 * (self.Rex ** 0.444)
        else:
            raise ValueError(f"Unknown transition_model '{self.transition_model}'.")

        diff = Re_theta - Re_theta_crit
        crossings = np.where(diff > 0.0)[0]
        if len(crossings) > 0:
            i = int(crossings[0])
            if i == 0:
                self.xt = float(x[0])
            else:
                # Linear interpolation for smooth xt(Re)
                w_interp = -diff[i - 1] / (diff[i] - diff[i - 1])
                self.xt = float(x[i - 1] + w_interp * (x[i] - x[i - 1]))
        else:
            self.xt = 0.0

    def grid_values(self, eta_vel, beta, ue_ref, L, nu, T, Tp, X, Y, k=0.0262):
        """Compute 2D velocity (u, v) and temperature (Temp) fields on (X, Y)."""
        m = beta / (2.0 - beta)
        ue_X = ue_ref * ((X / L) ** m)
        ETA_local = Y * np.sqrt(ue_X / ((2.0 - beta) * nu * X))

        fd_grid = np.interp(ETA_local, eta_vel, self.fd_full)
        # Exact far-field linear extension for f(eta) when ETA > eta_vel[-1]
        f_grid = np.where(
            ETA_local <= eta_vel[-1],
            np.interp(ETA_local, eta_vel, self.f_full),
            self.f_full[-1] + (ETA_local - eta_vel[-1]),
        )

        # Horizontal and vertical velocity components (Eq. 1.51)
        self.u = ue_X * fd_grid
        self.v = np.sqrt((nu * ue_X) / ((2.0 - beta) * X)) * ((1.0 - beta) * ETA_local * fd_grid - f_grid)

        # Thermal boundary layer temperature field (K)
        if self.thermal_bc == "const_flux":
            scale_x = (self.qp / k) * np.sqrt((2.0 - beta) * nu * X[0, :] / ue_X[0, :])
            self.Tp_x = T + scale_x * self.phi_full[0]
            scale_X = (self.qp / k) * np.sqrt((2.0 - beta) * nu * X / ue_X)
            phi_grid = np.interp(ETA_local, self.eta_thermal, self.phi_full)
            self.Temp = T + scale_X * phi_grid
        else:
            self.Tp_x = np.full(X.shape[1], Tp, dtype=float)
            THETA = np.interp(ETA_local, self.eta_thermal, self.theta_full)
            self.Temp = (Tp - T) * THETA + T

    def solve(self, fp, fs, vw, beta):
        if beta >= 2.0:
            raise ValueError(
                f"Falkner-Skan wedge parameter beta={beta} must be < 2.0 "
                "(beta = 2 corresponds to exponential ue(x), m -> infinity)."
            )

        ue_ref, rho, mu, nu, Pr, T = fs.ue, fs.rho, fs.mu, fs.nu, fs.Pr, fs.T
        L, w, Tp, x, X, Y = fp.L, fp.w, fp.Tp, fp.x, fp.X, fp.Y

        # Falkner-Skan exterior velocity distribution ue(x) = ue_ref * (x / L)^m
        m = beta / (2.0 - beta)
        self.ue = ue_ref * ((x / L) ** m)

        # Choose similarity domain eta_max according to boundary layer thickness:
        # for large beta > 0 the layer is very thin and shooting over too large eta
        # amplifies exponential instability (~exp(eta^2/2)) beyond float64 precision.
        if beta >= 1.2 and vw <= 0.0:
            eta_max_vel = 4.5
        elif beta >= 0.5 and vw <= 0.0:
            eta_max_vel = 6.0
        elif beta >= 0.0 and vw <= 0.2:
            eta_max_vel = 8.0
        else:
            eta_max_vel = 11.0
        eta_vel = np.linspace(0.0, eta_max_vel, max(len(fp.eta), 601))

        sm = shooting_method()
        sm.q = 1
        sm.non_negative_q = True
        # Tight, physically informed initial bracket for f''(0)
        # (monotonically increasing with beta and -vw)
        s_est = max(0.05, 0.47 + 0.78 * beta - 0.8 * vw)
        s_lo = max(0.0, s_est - 0.6)
        s_hi = s_est + 0.8
        sm.s = [s_lo, s_hi]

        y = sm.execute(self.fblasius, eta_vel, self.f0, self.finf, (beta,), bracket=(s_lo, s_hi))
        self.eta_full = eta_vel
        self.f_full, self.fd_full, self.fdd_full = y[:, 0], y[:, 1], y[:, 2]

        # Store profiles on fp.eta with exact far-field extension (f'=1, f''=0)
        self.eta = fp.eta
        self.f = np.where(
            fp.eta <= eta_vel[-1],
            np.interp(fp.eta, eta_vel, self.f_full),
            self.f_full[-1] + (fp.eta - eta_vel[-1]),
        )
        self.fd = np.interp(fp.eta, eta_vel, self.fd_full)
        self.fdd = np.interp(fp.eta, eta_vel, self.fdd_full)

        # Solve thermal similarity ODE on adaptive eta_thermal domain
        if self.thermal_bc == "const_flux":
            self.eta_thermal, self.phi_full, self.phid_full = self._solve_thermal_const_flux(
                Pr, beta, eta_vel, self.f_full, self.fd_full
            )
            phi_0 = float(self.phi_full[0])
            self.theta_full = self.phi_full / phi_0
            self.thetad_full = self.phid_full / phi_0
        else:
            self.eta_thermal, self.theta_full, self.thetad_full = self._solve_thermal_exact(
                Pr, eta_vel, self.f_full
            )
            self.phi_full = np.array([])
            self.phid_full = np.array([])

        self.theta = np.interp(fp.eta, self.eta_thermal, self.theta_full)
        self.thetad = np.interp(fp.eta, self.eta_thermal, self.thetad_full)

        # Streamwise properties, drag, and 2D fields
        self.x_values(eta_vel, beta, ue_ref, rho, mu, nu, x, Pr)
        # Leading-edge exponent for tau_w ~ x^((3m-1)/2) is (1 - 3m)/2 (0.5 for Blasius)
        le_exp = 0.5 * (1.0 - 3.0 * m)
        self.Drag(L, w, ue_ref, rho, x, leading_edge_exp=le_exp if le_exp < 1.0 else None)
        self.grid_values(eta_vel, beta, ue_ref, L, nu, T, Tp, X, Y, k=fs.k)


# ===========================================================================
# Transitional Boundary Layer (Laminar -> Turbulent matched at xt)
# ===========================================================================

class transition_boundary_layer(boundary_layer):
    """Combined laminar-to-turbulent boundary layer matched by momentum thickness at xt."""

    def __init__(self, fp, fs, l_bl, model="log_wake"):
        super().__init__()
        self.model = model
        self.xt = float(l_bl.xt)
        self.solve(fp, fs, l_bl, model)

    def _stitch_log_wake(self, ue, rho, mu, nu, x, l_bl, L, w):
        """Match laminar to turbulent log-wake by enforcing continuous momentum thickness at xt."""
        self.Rex = np.array(l_bl.Rex, copy=True)
        self.delta = np.array(l_bl.delta, copy=True)
        self.delta_s = np.array(l_bl.delta_s, copy=True)
        self.delta_ss = np.array(l_bl.delta_ss, copy=True)
        self.H = np.array(l_bl.H, copy=True)
        self.tw = np.array(l_bl.tw, copy=True)
        self.cf = np.array(l_bl.cf, copy=True)

        if self.xt <= 0.0 or self.xt >= x[-1]:
            self.Drag(L, w, ue, rho, x, leading_edge_exp=0.5)
            return

        # Split exactly at xt (no snapping jitter!) so Cd(Re_L) is smooth
        lam_mask = x < self.xt
        turb_mask = x > self.xt
        x_lam = x[lam_mask]
        x_turb = x[turb_mask]

        # Interpolated laminar properties right at x = xt
        Rex_t = ue * self.xt / nu
        delta_t = float(np.interp(self.xt, x, l_bl.delta))
        delta_s_t = float(np.interp(self.xt, x, l_bl.delta_s))
        theta_t = float(np.interp(self.xt, x, l_bl.delta_ss))
        tw_t_lam = float(np.interp(self.xt, x, l_bl.tw))

        # Turbulent segment starting exactly at x = xt
        x_turb_full = np.concatenate([[self.xt], x_turb])
        Rex_turb_full = ue * x_turb_full / nu

        Re_theta_t = max(1.0, theta_t * ue / nu)
        Re_delta_s_turb = turbulent_boundary_layer._solve_log_wake_ode(Rex_turb_full, Re_theta_t)

        k = turbulent_boundary_layer.KAPPA
        BA = turbulent_boundary_layer.B - turbulent_boundary_layer.A0
        G = turbulent_boundary_layer.CLAUSER_G

        u_s_over_ue = 1.0 / ((1.0 / k) * np.log(Re_delta_s_turb) + BA)
        u_s = ue * u_s_over_ue

        delta_s_turb = nu * Re_delta_s_turb / ue
        Delta_turb = ue * delta_s_turb / u_s
        delta_turb = 0.30 * Delta_turb
        delta_ss_turb = delta_s_turb * np.maximum(0.5, 1.0 - G * u_s_over_ue)
        tw_turb = rho * (u_s ** 2)
        cf_turb = tw_turb / (0.5 * rho * ue ** 2)

        # Store profiles on original plate grid x (keeping exact length)
        idx = int(np.searchsorted(x, self.xt))
        if idx < len(x):
            self.delta[idx:] = delta_turb[1:] if len(delta_turb) > 1 and x[idx] > self.xt else delta_turb[: len(x) - idx]
            self.delta_s[idx:] = delta_s_turb[1:] if len(delta_s_turb) > 1 and x[idx] > self.xt else delta_s_turb[: len(x) - idx]
            self.delta_ss[idx:] = delta_ss_turb[1:] if len(delta_ss_turb) > 1 and x[idx] > self.xt else delta_ss_turb[: len(x) - idx]
            self.H[idx:] = self.delta_s[idx:] / self.delta_ss[idx:]
            self.tw[idx:] = tw_turb[1:] if len(tw_turb) > 1 and x[idx] > self.xt else tw_turb[: len(x) - idx]
            self.cf[idx:] = cf_turb[1:] if len(cf_turb) > 1 and x[idx] > self.xt else cf_turb[: len(x) - idx]

        # Exact split drag integration: [0, xt] laminar + [xt, L] turbulent
        x_lam_full = np.concatenate([x_lam, [self.xt]])
        tw_lam_full = np.concatenate([l_bl.tw[lam_mask], [tw_t_lam]])
        int_lam = float(_trapz(tw_lam_full, x_lam_full)) + float(tw_lam_full[0] * x_lam_full[0] / 0.5)
        int_turb = float(_trapz(tw_turb, x_turb_full))
        D = 2.0 * w * (int_lam + int_turb)
        self.Cd = (2.0 * D) / (rho * ue ** 2 * w * L)
        self.Cf_avg = 0.5 * self.Cd

    def _stitch_seventh_law(self, ue, rho, mu, nu, x, l_bl):
        """Match laminar to 1/7 power-law turbulent BL via virtual origin x0."""
        self.Rex = np.array(l_bl.Rex, copy=True)
        self.delta = np.array(l_bl.delta, copy=True)
        self.delta_s = np.array(l_bl.delta_s, copy=True)
        self.delta_ss = np.array(l_bl.delta_ss, copy=True)
        self.H = np.array(l_bl.H, copy=True)
        self.tw = np.array(l_bl.tw, copy=True)
        self.cf = np.array(l_bl.cf, copy=True)

        if self.xt <= 0.0 or self.xt >= x[-1]:
            return

        idx = int(np.searchsorted(x, self.xt))
        if idx >= len(x) - 1:
            return

        # Virtual origin x0 such that theta_turb(x_t - x0) = theta_lam(x_t)
        theta_t = float(l_bl.delta_ss[idx])
        c_theta = 0.38 * (7.0 / 72.0)  # 0.036944...
        dx_virt = ((theta_t / c_theta) * ((ue / nu) ** 0.2)) ** 1.25
        x0 = x[idx] - dx_virt

        x_eff = x[idx:] - x0
        Rex_eff = ue * x_eff / nu
        rex_m15 = Rex_eff ** (-0.2)

        delta_turb = 0.38 * x_eff * rex_m15
        delta_s_turb = delta_turb / 8.0
        delta_ss_turb = (7.0 / 72.0) * delta_turb
        cf_turb = 0.0592 * rex_m15
        tw_turb = 0.5 * rho * ue ** 2 * cf_turb

        self.delta[idx:] = delta_turb
        self.delta_s[idx:] = delta_s_turb
        self.delta_ss[idx:] = delta_ss_turb
        self.H[idx:] = delta_s_turb / delta_ss_turb
        self.tw[idx:] = tw_turb
        self.cf[idx:] = cf_turb

    def solve(self, fp, fs, l_bl, model="log_wake"):
        ue, rho, mu, nu = fs.ue, fs.rho, fs.mu, fs.nu
        x, L, w = fp.x, fp.L, fp.w

        if model == "log_wake":
            self._stitch_log_wake(ue, rho, mu, nu, x, l_bl, L, w)
        elif model == "seventh_law":
            self._stitch_seventh_law(ue, rho, mu, nu, x, l_bl)
            self.Drag(L, w, ue, rho, x, leading_edge_exp=0.5)
        else:
            raise ValueError(f"Unknown transition turbulent model '{model}'.")
