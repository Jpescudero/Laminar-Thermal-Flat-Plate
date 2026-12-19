"""Matplotlib plotting utilities for flat-plate boundary layer solutions."""

import os
import numpy as np
import matplotlib.pyplot as plt

_IMAGES_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Images")


def _save_fig(fig, filename):
    os.makedirs(_IMAGES_DIR, exist_ok=True)
    fig.savefig(os.path.join(_IMAGES_DIR, filename), bbox_inches="tight")


class plotting:
    """Static plotting helpers for laminar, thermal, turbulent, and transitional cases."""

    COLORS = [
        "firebrick",
        "sienna",
        "black",
        "lightseagreen",
        "olivedrab",
        "mediumvioletred",
        "steelblue",
    ]

    @staticmethod
    def blasius_baseline(fp, fs, bl, n=0, save=True):
        """4-panel baseline Blasius overview: similarity functions, 2D u(x,y), thicknesses, and Cf."""
        fig = plt.figure(num=n, figsize=(16, 10), dpi=100, facecolor="w", edgecolor="k")
        fig.suptitle(
            rf"Baseline Blasius Laminar Boundary Layer ($u_e = {fs.ue:.1f}\ \mathrm{{m/s}}$, "
            rf"$L = {fp.L:.2f}\ \mathrm{{m}}$, $Re_L = {fs.Re:.2e}$)",
            fontsize=15,
            fontweight="bold",
        )

        # Panel 1 (top left): Similarity functions f, f', f''
        ax1 = fig.add_subplot(221)
        ax1.plot(bl.eta_full, bl.f_full, "firebrick", linewidth=2.2, label=r"$f(\eta)$ (stream function)")
        ax1.plot(bl.eta_full, bl.fd_full, "steelblue", linewidth=2.2, label=r"$f'(\eta) = u/u_e$")
        ax1.plot(bl.eta_full, bl.fdd_full, "olivedrab", linewidth=2.2, label=r"$f''(\eta) \propto \tau$")
        ax1.axhline(1.0, color="gray", linestyle="--", linewidth=1.0)
        ax1.set_title(r"Blasius Similarity Functions $f(\eta),\, f'(\eta),\, f''(\eta)$")
        ax1.set_xlabel(r"$\eta = y \sqrt{u_e / (2\nu x)}$")
        ax1.set_ylabel("Dimensionless Value")
        ax1.set_xlim(0, 6.0)
        ax1.set_ylim(0, 5.0)
        ax1.legend(loc="upper left", fontsize=9.5)
        ax1.grid(True)

        # Panel 2 (top right): 2D streamwise velocity field u(x, y) + thicknesses
        ax2 = fig.add_subplot(222)
        y_lim_mm = min(float(fp.y[-1]) * 1000.0, float(bl.delta[-1]) * 1000.0 * 1.6)
        pcm = ax2.pcolormesh(fp.X, fp.Y * 1000.0, bl.u, shading="auto", cmap="viridis")
        cbar = fig.colorbar(pcm, ax=ax2)
        cbar.set_label(r"Streamwise Velocity $u$ (m/s)")
        ax2.plot(fp.x, bl.delta * 1000.0, "k-", linewidth=2.2, label=r"$\delta_{99}$")
        ax2.plot(fp.x, bl.delta_s * 1000.0, "r-", linewidth=2.0, label=r"$\delta^*$ (displacement)")
        ax2.plot(fp.x, bl.delta_ss * 1000.0, "w--", linewidth=2.0, label=r"$\delta^{**}$ (momentum)")
        ax2.set_title(r"2D Velocity Field $u(x, y)$ & Characteristic Thicknesses")
        ax2.set_xlabel(r"$x$ (m)")
        ax2.set_ylabel(r"$y$ (mm)")
        ax2.set_xlim(0, fp.L)
        ax2.set_ylim(0, y_lim_mm)
        ax2.legend(loc="upper left", fontsize=9, facecolor="#333333", labelcolor="white", framealpha=0.75)

        # Panel 3 (bottom left): Boundary layer thicknesses delta_99, delta*, delta**
        ax3 = fig.add_subplot(223)
        ax3.plot(fp.x, bl.delta * 1000.0, "steelblue", linewidth=2.2, label=r"$\delta_{99} \approx 4.91\,x / \sqrt{Re_x}$")
        ax3.plot(fp.x, bl.delta_s * 1000.0, "firebrick", linewidth=2.2, label=r"$\delta^* = 1.721\,x / \sqrt{Re_x}$")
        ax3.plot(fp.x, bl.delta_ss * 1000.0, "olivedrab", linewidth=2.2, label=r"$\delta^{**} = 0.664\,x / \sqrt{Re_x}$")
        ax3.set_title(rf"Boundary Layer Thicknesses Along Plate ($H = \delta^*/\delta^{{**}} = {bl.H[-1]:.3f}$)")
        ax3.set_xlabel(r"$x$ (m)")
        ax3.set_ylabel("Thickness (mm)")
        ax3.set_xlim(0, fp.L)
        ax3.legend(loc="upper left", fontsize=9.5)
        ax3.grid(True)

        # Panel 4 (bottom right): Local skin friction Cf(x) and wall shear stress tau_w(x)
        ax4 = fig.add_subplot(224)
        ax4.plot(fp.x, bl.cf, "k-", linewidth=2.2, label=r"$C_f(x) = 0.664 / \sqrt{Re_x}$")
        ax4.set_title(rf"Local Skin Friction Coefficient ($C_d = 2\,C_F = {bl.Cd:.5f}$)")
        ax4.set_xlabel(r"$x$ (m)")
        ax4.set_ylabel(r"$C_f(x)$")
        ax4.set_xlim(0, fp.L)
        ax4.set_ylim(0, min(0.025, float(bl.cf[len(bl.cf) // 20]) * 2.5))
        ax4.legend(loc="upper right", fontsize=9.5)
        ax4.grid(True)

        fig.tight_layout(rect=[0, 0, 1, 0.94])
        if save:
            _save_fig(fig, f"blasius_baseline_Re={fs.Re:.0f}.png")
        return fig

    @staticmethod
    def laminar(fp, fs, bl, delta_est, solutions, string, n, save=True):
        fig = plt.figure(num=n, figsize=(16, 10), dpi=100, facecolor="w", edgecolor="k")
        if string == "vw":
            fig.suptitle(
                f"Blasius Laminar Flat Plate: Suction / Blowing (Re = {fs.Re:.2e})",
                fontsize=16,
                fontweight="bold",
            )
        elif string == "beta":
            fig.suptitle(
                f"Falkner-Skan Laminar Boundary Layer: Pressure Gradients (Re = {fs.Re:.2e})",
                fontsize=16,
                fontweight="bold",
            )

        # U/ue vs eta
        ax = fig.add_subplot(221)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax.plot(sol.fd, fp.eta, color=color, linewidth=2, label=f"{string} = {val:g}")
        ax.set_title(r"Non-dimensional Streamwise Velocity $u/u_e$")
        ax.set_ylabel(r"$\eta$")
        ax.set_xlabel(r"$u/u_e$")
        ax.set_xlim(0, 1.05)
        ax.set_ylim(0, 6)
        ax.legend(loc="upper left")
        ax.grid(True)

        # Non-dimensional vertical velocity vs eta: (1 - beta)*eta*f' - f
        ax = fig.add_subplot(222)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            beta_val = val if string == "beta" else 0.0
            v_nd = (1.0 - beta_val) * fp.eta * sol.fd - sol.f
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax.plot(v_nd, fp.eta, color=color, linewidth=2, label=f"{string} = {val:g}")
        ax.set_title(r"Non-dimensional Wall-Normal Velocity $V^*$")
        ax.set_ylabel(r"$\eta$")
        ax.set_xlabel(r"$v / \sqrt{\nu u_e / ((2-\beta)x)}$")
        if string == "vw":
            ax.set_xlim(-3, 4)
        else:
            ax.set_xlim(-1, 3)
        ax.set_ylim(0, 6)
        ax.legend(loc="upper left")
        ax.grid(True)

        # Boundary layer thickness delta(x)
        ax = fig.add_subplot(223)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax.plot(
                fp.x,
                sol.delta,
                color=color,
                linewidth=2,
                label=rf"$\delta$, {string} = {val:g}",
            )
        ax.set_title(r"Boundary Layer Thickness $\delta_{99}(x)$")
        ax.set_xlabel(r"$x$ (m)")
        ax.set_ylabel(r"$\delta_{99}$ (m)")
        ax.set_xlim(0, fp.L)
        ax.legend()
        ax.grid(True)

        # Local skin friction coefficient Cf(x)
        ax = fig.add_subplot(224)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax.plot(fp.x, sol.cf, color=color, linewidth=2, label=f"{string} = {val:g}")
        ax.set_title(r"Local Skin Friction Coefficient $C_f(x)$")
        ax.set_xlabel(r"$x$ (m)")
        ax.set_ylabel(r"$C_f$")
        ax.set_xlim(0, fp.L)
        # Scale y-axis cleanly around the baseline (0) curve away from leading-edge singularity
        cf_ref = bl["0.0"].cf if "0.0" in bl else bl[str(solutions[0])].cf
        ax.set_ylim(0, min(0.05, float(cf_ref[len(cf_ref) // 20]) * 2.5))
        ax.legend(loc="upper right")
        ax.grid(True)

        fig.tight_layout(rect=[0, 0, 1, 0.95])
        if save:
            fname = f"laminar_{string}_Re={fs.Re:.0f}.png"
            _save_fig(fig, fname)
        return fig

    @staticmethod
    def laminar_thermal(fp, fs, bl, delta_est, solutions, string, n, save=True):
        fig = plt.figure(num=n, figsize=(16, 10), dpi=100, facecolor="w", edgecolor="k")
        fig.suptitle(
            f"Blasius Thermal Boundary Layer for Different Prandtl Numbers (Re = {fs.Re:.2e})",
            fontsize=16,
            fontweight="bold",
        )

        # Panel 1 (left, full height): eta (vertical) vs theta (horizontal)
        # Matches the orientation of the velocity profiles u/ue vs eta so the
        # thermal layer height above the plate is immediately intuitive.
        ax_th = fig.add_subplot(121)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax_th.plot(
                sol.theta_full,
                sol.eta_thermal,
                color=color,
                linewidth=2,
                label=f"{string} = {val:g}",
            )
        ax_th.set_title(r"Temperature Profile $\theta(\eta)$ (height $\eta$ vertical)")
        ax_th.set_xlabel(r"$\theta = (T - T_\infty)/(T_p - T_\infty)$")
        ax_th.set_ylabel(r"$\eta$ (dimensionless height above plate)")
        ax_th.set_xlim(-0.02, 1.02)
        ax_th.set_ylim(0, 14)
        ax_th.legend(loc="upper right")
        ax_th.grid(True)

        # Panel 2 (top right): Thermal boundary layer thickness delta_T(x)
        # Directly corresponds to panel 1: low Pr -> thick layer (top), high Pr -> thin (bottom).
        ax_dt = fig.add_subplot(222)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax_dt.plot(
                fp.x,
                sol.delta_T * 1000.0,
                color=color,
                linewidth=2,
                label=f"{string} = {val:g}",
            )
        # Overlay hydrodynamic thickness delta_99 (same for all Pr in incompressible Blasius)
        ref_sol = bl[str(solutions[0])]
        ax_dt.plot(
            fp.x,
            ref_sol.delta * 1000.0,
            color="gray",
            linestyle="--",
            linewidth=1.5,
            label=r"$\delta_{99}$ (velocity)",
        )
        ax_dt.set_title(r"Thermal Boundary Layer Thickness $\delta_{T,99}(x)$")
        ax_dt.set_xlabel(r"$x$ (m)")
        ax_dt.set_ylabel(r"$\delta_{T,99}$ (mm)")
        ax_dt.set_xlim(0, fp.L)
        ax_dt.legend(loc="upper left", fontsize=9)
        ax_dt.grid(True)

        # Panel 3 (bottom right): Local Nusselt number Nu_x(x) ~ x / delta_T
        # Opposite ordering from delta_T: thin layer (high Pr) -> steep gradient -> high Nu.
        ax_nu = fig.add_subplot(224)
        for idx, val in enumerate(solutions):
            sol = bl[str(val)]
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax_nu.plot(fp.x, sol.Nu, color=color, linewidth=2, label=f"{string} = {val:g}")
        ax_nu.set_title(r"Local Nusselt Number $Nu_x(x) \sim x / \delta_T$ (heat transfer)")
        ax_nu.set_xlabel(r"$x$ (m)")
        ax_nu.set_ylabel(r"$Nu_x$")
        ax_nu.set_xlim(0, fp.L)
        ax_nu.legend(loc="upper left", fontsize=9)
        ax_nu.grid(True)

        fig.tight_layout(rect=[0, 0, 1, 0.95])
        if save:
            _save_fig(fig, f"laminar_thermal_Re={fs.Re:.0f}.png")
        return fig

    @staticmethod
    def laminar_const_flux(fp, fs, bl_cf, bl_ct, n, save=True):
        """Plot air temperature field T(x, y), profiles T(y), wall T_p(x), and Nu_x
        for a constant-heat-flux heated plate (e.g., avionics / equipment cooling).
        """
        fig = plt.figure(num=n, figsize=(16, 10), dpi=100, facecolor="w", edgecolor="k")
        fig.suptitle(
            rf"Constant Heat Flux Cooling ($q_p = {bl_cf.qp:.0f}\ \mathrm{{W/m^2}}$, "
            rf"Air $Pr = {fs.Pr:.2f}$, $T_\infty = {fs.T:.0f}\ \mathrm{{K}}$, "
            rf"$Re_L = {fs.Re:.2e}$)",
            fontsize=15,
            fontweight="bold",
        )

        y_lim_mm = min(float(fp.y[-1]) * 1000.0, float(bl_cf.delta_T[-1]) * 1000.0 * 1.45)

        # Panel 1 (top left): 2D air temperature field T(x, y)
        ax1 = fig.add_subplot(221)
        pcm = ax1.pcolormesh(
            fp.X,
            fp.Y * 1000.0,
            bl_cf.Temp,
            shading="auto",
            cmap="inferno",
        )
        cbar = fig.colorbar(pcm, ax=ax1)
        cbar.set_label(r"Air Temperature $T$ (K)")
        ax1.plot(fp.x, bl_cf.delta_T * 1000.0, "w-", linewidth=2, label=r"$\delta_{T,99}$")
        ax1.plot(fp.x, bl_cf.delta * 1000.0, "c--", linewidth=1.6, label=r"$\delta_{99}$ (vel)")
        ax1.set_title(r"2D Air Temperature Field $T(x, y)$ Above Heated Plate")
        ax1.set_xlabel(r"$x$ (m)")
        ax1.set_ylabel(r"$y$ (mm)")
        ax1.set_xlim(0, fp.L)
        ax1.set_ylim(0, y_lim_mm)
        ax1.legend(loc="upper left", fontsize=9)

        # Panel 2 (bottom left): Vertical air temperature profiles at selected x stations
        ax2 = fig.add_subplot(223)
        stations = [0.1, 0.3, 0.6, 1.0]
        for idx, frac in enumerate(stations):
            x_target = frac * fp.L
            ix = int(np.argmin(np.abs(fp.x - x_target)))
            color = plotting.COLORS[idx % len(plotting.COLORS)]
            ax2.plot(
                bl_cf.Temp[:, ix],
                fp.y * 1000.0,
                color=color,
                linewidth=2,
                label=f"x = {fp.x[ix]:.2f} m ($T_p$ = {bl_cf.Tp_x[ix]:.1f} K)",
            )
        ax2.axvline(fs.T, color="gray", linestyle="--", linewidth=1.2, label=rf"$T_\infty$ = {fs.T:.0f} K")
        ax2.set_title(r"Air Temperature Profiles $T(y)$ at Different Stations")
        ax2.set_xlabel(r"Air Temperature $T$ (K)")
        ax2.set_ylabel(r"$y$ (mm above plate)")
        ax2.set_ylim(0, y_lim_mm)
        ax2.legend(loc="upper right", fontsize=9)
        ax2.grid(True)

        # Panel 3 (top right): Wall surface temperature T_p(x)
        ax3 = fig.add_subplot(222)
        ax3.plot(
            fp.x,
            bl_cf.Tp_x,
            color="firebrick",
            linewidth=2.2,
            label=rf"$q_p = {bl_cf.qp:.0f}\ \mathrm{{W/m^2}}$ ($T_p \propto \sqrt{{x}}$)",
        )
        ax3.axhline(
            fs.T,
            color="gray",
            linestyle="--",
            linewidth=1.2,
            label=rf"$T_\infty = {fs.T:.0f}\ \mathrm{{K}}$",
        )
        ax3.set_title(r"Plate / Equipment Surface Temperature $T_p(x)$")
        ax3.set_xlabel(r"$x$ (m)")
        ax3.set_ylabel(r"$T_p(x)$ (K)")
        ax3.set_xlim(0, fp.L)
        ax3.legend(loc="lower right", fontsize=9)
        ax3.grid(True)

        # Panel 4 (bottom right): Nusselt comparison q_p = const vs T_p = const
        ax4 = fig.add_subplot(224)
        ax4.plot(
            fp.x,
            bl_cf.Nu,
            color="firebrick",
            linewidth=2.2,
            label=r"$q_p = \mathrm{const}$ ($\approx 0.453\,Re_x^{1/2} Pr^{1/3}$)",
        )
        ax4.plot(
            fp.x,
            bl_ct.Nu,
            color="steelblue",
            linewidth=2.0,
            linestyle="--",
            label=r"$T_p = \mathrm{const}$ ($\approx 0.332\,Re_x^{1/2} Pr^{1/3}$)",
        )
        ax4.set_title(r"Local Nusselt Number: $q_p = \mathrm{const}$ vs. $T_p = \mathrm{const}$")
        ax4.set_xlabel(r"$x$ (m)")
        ax4.set_ylabel(r"$Nu_x$")
        ax4.set_xlim(0, fp.L)
        ax4.legend(loc="upper left", fontsize=9)
        ax4.grid(True)

        fig.tight_layout(rect=[0, 0, 1, 0.94])
        if save:
            _save_fig(fig, f"laminar_const_flux_Re={fs.Re:.0f}.png")
        return fig

    @staticmethod
    def boundary_layer(fp, fs, bl, delta_est, ax, pcolor=False):
        if pcolor and len(bl.u) > 0:
            ax.pcolormesh(fp.X, fp.Y, bl.u, shading="auto")
        ax.plot(fp.x, bl.delta, "b-", linewidth=2, label=r"$\delta_{99}$")
        ax.plot(fp.x, bl.delta_s, "r-", linewidth=2, label=r"$\delta^*$")
        ax.plot(fp.x, bl.delta_ss, "c-", linewidth=2, label=r"$\delta^{**}$")
        ax.set_xlabel(r"$x$ (m)")
        ax.set_ylabel(r"$y$ (m)")
        ax.set_xlim(0, fp.L)
        ax.legend()
        ax.grid(True)

    @staticmethod
    def theta(fp, fs, bl):
        fig = plt.figure(6)
        plt.plot(bl.eta_thermal, bl.theta_full, linewidth=2, label=f"Pr = {fs.Pr:.3g}")
        plt.title("Thermal Boundary Layer")
        plt.xlabel(r"$\eta$")
        plt.ylabel(r"$\theta$")
        plt.xlim(0, 15)
        plt.ylim(0, 1.02)
        plt.legend()
        plt.grid(True)
        return fig

    @staticmethod
    def drag_reynolds(Re, Cd_l, Cd_t_log, Cd_l_t, n, Cd_t_7th=None, Re_tr=None, save=True):
        Re_arr = np.asarray(Re, dtype=float)
        Cd_PS = 2.0 * 0.455 / (np.log10(Re_arr) ** 2.58)

        fig = plt.figure(num=n, figsize=(14, 8), dpi=100, facecolor="w", edgecolor="k")
        plt.loglog(Re_arr, Cd_l, "k-", linewidth=2, label=r"Laminar (Blasius: $2.656/\sqrt{Re_L}$)")
        plt.loglog(Re_arr, Cd_t_log, "r-", linewidth=2.2, label="Turbulent (Log-Wake, M. Rodríguez)")
        plt.loglog(
            Re_arr,
            Cd_PS,
            color="darkred",
            linestyle=":",
            linewidth=2.0,
            label=r"Turbulent (Prandtl-Schlichting: $0.910/(\log_{10} Re_L)^{2.58}$)",
        )
        if Cd_t_7th is not None:
            plt.loglog(Re_arr, Cd_t_7th, "r--", linewidth=1.4, alpha=0.8, label=r"Turbulent (1/7 Power Law: $0.148\,Re_L^{-0.2}$)")
        plt.loglog(Re_arr, Cd_l_t, "b-", linewidth=2.4, label="Transitional (Michel + Log-Wake)")
        if Re_tr is not None:
            plt.axvline(Re_tr, color="gray", linestyle="--", linewidth=1.3, alpha=0.8)
            plt.text(
                Re_tr * 0.94,
                0.0048,
                rf"Transition onset" "\n" rf"$Re_{{x,\mathrm{{tr}}}} \approx {Re_tr/1e6:.2f}\times 10^6$",
                ha="right",
                va="center",
                fontsize=9.5,
                color="dimgray",
            )
            plt.axvspan(Re_arr[0], Re_tr, color="lightsteelblue", alpha=0.14, label="Fully laminar regime")
        plt.title(r"Two-Sided Plate Drag Coefficient $C_d$ vs. Reynolds Number", fontsize=15)
        plt.xlabel(r"$Re_L$", fontsize=13)
        plt.ylabel(r"$C_d = 2\,C_F$", fontsize=13)
        plt.xlim(Re_arr[0], Re_arr[-1])
        plt.legend(prop={"size": 10}, loc="lower left")
        plt.grid(True, which="both", linestyle=":", alpha=0.7)
        if save:
            _save_fig(fig, "Drag(Re).png")
        return fig

    @staticmethod
    def xt_reynolds(Re, xt_over_L, n, Re_tr=None, save=True):
        Re_arr = np.asarray(Re, dtype=float)
        xt_arr = np.asarray(xt_over_L, dtype=float)

        fig = plt.figure(num=n, figsize=(14, 8), dpi=100, facecolor="w", edgecolor="k")
        if Re_tr is not None:
            plt.axvspan(Re_arr[0], Re_tr, color="lightsteelblue", alpha=0.22, label="Fully laminar (no transition on plate)")
            plt.axvline(Re_tr, color="gray", linestyle="--", linewidth=1.5)
            Re_th = Re_arr[Re_arr >= Re_tr]
            plt.semilogx(
                Re_th,
                Re_tr / Re_th,
                color="firebrick",
                linestyle="--",
                linewidth=1.8,
                label=rf"Analytical $x_t/L = Re_{{x,\mathrm{{tr}}}} / Re_L$ ($Re_{{x,\mathrm{{tr}}}} = {Re_tr/1e6:.2f}\times 10^6$)",
            )
        plt.semilogx(Re_arr, xt_arr, "k-", linewidth=2.4, label="Computed $x_t / L$ (Michel criterion)")
        plt.title("Relative Transition Location $x_t / L$ vs. Reynolds Number (Michel Criterion)", fontsize=15)
        plt.xlabel(r"$Re_L$", fontsize=13)
        plt.ylabel(r"$x_t / L$ (fraction of plate length)", fontsize=13)
        plt.xlim(Re_arr[0], Re_arr[-1])
        plt.ylim(0.0, 1.08)
        plt.legend(prop={"size": 10.5}, loc="upper right")
        plt.grid(True, which="both", linestyle=":", alpha=0.7)
        if save:
            _save_fig(fig, "x_transition(Re).png")
        return fig

    @staticmethod
    def turbulent_profiles(fp_t, fs_t, l_bl, t_log, t_7th, tl_bl, n, Re_profiles=(1e6, 1e7), save=True):
        """4-panel turbulent & transitional summary matching CL_Turbulenta.pdf."""
        from Boundary_Layer import turbulent_boundary_layer

        fig = plt.figure(num=n, figsize=(16, 10), dpi=100, facecolor="w", edgecolor="k")
        fig.suptitle(
            rf"Turbulent & Transitional Flat-Plate Boundary Layer ($Re_L = {fs_t.Re:.2e}$, "
            rf"$u_e = {fs_t.ue:.0f}\ \mathrm{{m/s}}$, $L = {fp_t.L:.2f}\ \mathrm{{m}}$)",
            fontsize=15,
            fontweight="bold",
        )

        x_norm = fp_t.x / fp_t.L
        xt_norm = tl_bl.xt / fp_t.L if tl_bl.xt > 0 else None

        # Panel 1 (top left): Thicknesses delta_99, delta*, delta** along x
        ax1 = fig.add_subplot(221)
        ax1.plot(x_norm, l_bl.delta * 1000.0, "k--", linewidth=1.8, label=r"$\delta_{99}$ laminar (Blasius)")
        ax1.plot(x_norm, t_log.delta * 1000.0, "r--", linewidth=1.6, alpha=0.7, label=r"$\delta_{99}$ fully turb. (Log-Wake)")
        ax1.plot(x_norm, tl_bl.delta * 1000.0, "b-", linewidth=2.3, label=r"$\delta_{99}$ transitional")
        ax1.plot(x_norm, tl_bl.delta_s * 1000.0, "c-", linewidth=1.8, label=r"$\delta^*$ transitional")
        ax1.plot(x_norm, tl_bl.delta_ss * 1000.0, "g-", linewidth=1.8, label=r"$\delta^{**}$ transitional")
        if xt_norm is not None:
            ax1.axvline(xt_norm, color="gray", linestyle=":", linewidth=1.4, label=rf"$x_t/L = {xt_norm:.2f}$")
        ax1.set_title(r"Boundary Layer Thicknesses Along the Plate")
        ax1.set_xlabel(r"$x / L$")
        ax1.set_ylabel("Thickness (mm)")
        ax1.set_xlim(0, 1.0)
        ax1.legend(loc="upper left", fontsize=8.5)
        ax1.grid(True)

        # Panel 2 (top right): Local skin friction Cf(x)
        ax2 = fig.add_subplot(222)
        ax2.plot(x_norm, l_bl.cf, "k--", linewidth=1.8, label="Laminar (Blasius)")
        ax2.plot(x_norm, t_log.cf, "r-", linewidth=1.7, alpha=0.85, label="Turbulent (Log-Wake)")
        ax2.plot(x_norm, t_7th.cf, "r--", linewidth=1.4, alpha=0.75, label="Turbulent (1/7 Power Law)")
        ax2.plot(x_norm, tl_bl.cf, "b-", linewidth=2.3, label="Transitional (Michel + Log-Wake)")
        if xt_norm is not None:
            ax2.axvline(xt_norm, color="gray", linestyle=":", linewidth=1.4)
        ax2.set_title(r"Local Skin Friction Coefficient $C_f(x)$")
        ax2.set_xlabel(r"$x / L$")
        ax2.set_ylabel(r"$C_f(x)$")
        ax2.set_xlim(0, 1.0)
        ax2.set_ylim(0, min(0.015, float(t_log.cf[len(t_log.cf) // 8]) * 2.4))
        ax2.legend(loc="upper right", fontsize=8.5)
        ax2.grid(True)

        # Panel 3 (bottom left): Universal near-wall profile U+(y+) (Fig. 1 of CL_Turbulenta.pdf)
        ax3 = fig.add_subplot(223)
        wall = turbulent_boundary_layer.wall_law_profile(y_plus_max=3000.0)
        yp = wall["y_plus"]
        ax3.semilogx(yp, wall["U_plus"], "k-", linewidth=2.3, label=r"Model Eq. (39) ($C = 36.5$)")
        yp_sub = yp[yp <= 12.0]
        ax3.semilogx(yp_sub, yp_sub, "b--", linewidth=1.5, label=r"Viscous sublayer: $U^+ = y^+$")
        yp_log = yp[yp >= 20.0]
        k = turbulent_boundary_layer.KAPPA
        B = turbulent_boundary_layer.B
        ax3.semilogx(yp_log, (1.0 / k) * np.log(yp_log) + B, "r--", linewidth=1.5, label=rf"Log law: $\frac{{1}}{{0.41}}\ln y^+ + {B:.1f}$")
        ax3.axvspan(5, 40, color="gold", alpha=0.14, label=r"Buffer layer ($5 < y^+ < 40$)")
        ax3.set_title(r"Near-Wall Velocity Profile $U^+(y^+)$ (M. Rodríguez, Fig. 1)")
        ax3.set_xlabel(r"$y^+ = u_* y / \nu$")
        ax3.set_ylabel(r"$U^+ = U / u_*$")
        ax3.set_xlim(0.2, 3000)
        ax3.set_ylim(0, 27)
        ax3.legend(loc="upper left", fontsize=8.5)
        ax3.grid(True, which="both", linestyle=":", alpha=0.7)

        # Panel 4 (bottom right): u/ue vs y/delta_99 (Fig. 9 of CL_Turbulenta.pdf)
        ax4 = fig.add_subplot(224)
        colors_re = ["firebrick", "steelblue", "olivedrab"]
        for idx, re_v in enumerate(Re_profiles):
            yd, u_ue, _, _ = turbulent_boundary_layer.composite_velocity_profile(re_v)
            ax4.plot(u_ue, yd, color=colors_re[idx % len(colors_re)], linewidth=2.1, label=rf"Log-Wake ($Re_x = 10^{{{int(np.log10(re_v))}}}$)")
        yd_7 = np.linspace(0.0, 1.0, 200)
        ax4.plot(yd_7 ** (1.0 / 7.0), yd_7, "r--", linewidth=1.8, label=r"Power law: $(y/\delta)^{1/7}$")
        # Blasius laminar profile normalized by delta_99
        eta_99_lam = float(np.interp(0.99, l_bl.fd_full, l_bl.eta_full))
        ax4.plot(l_bl.fd_full, l_bl.eta_full / eta_99_lam, "k-", linewidth=1.9, label="Laminar (Blasius)")
        ax4.set_title(r"Velocity Profile Comparison $u/u_e$ vs. $y/\delta_{99}$")
        ax4.set_xlabel(r"$u / u_e$")
        ax4.set_ylabel(r"$y / \delta_{99}$")
        ax4.set_xlim(0, 1.05)
        ax4.set_ylim(0, 1.15)
        ax4.legend(loc="lower right", fontsize=8.5)
        ax4.grid(True)

        fig.tight_layout(rect=[0, 0, 1, 0.94])
        if save:
            _save_fig(fig, f"turbulent_profiles_Re={fs_t.Re:.0e}.png")
        return fig

    @staticmethod
    def turbulent_wall_stresses(n, save=True):
        """Reproduce Figs. 2 and 4 of CL_Turbulenta.pdf (shear stresses & defect law)."""
        from Boundary_Layer import turbulent_boundary_layer

        fig = plt.figure(num=n, figsize=(15, 6.5), dpi=100, facecolor="w", edgecolor="k")
        fig.suptitle(
            "Turbulent Boundary Layer Structure (M. Rodríguez)",
            fontsize=15,
            fontweight="bold",
        )

        # Left panel: Fig. 2 — Viscous vs Turbulent shear stress near the wall
        wall = turbulent_boundary_layer.wall_law_profile(y_plus_max=1000.0)
        yp = wall["y_plus"]
        ax1 = fig.add_subplot(121)
        ax1.semilogx(yp, wall["tau_visc"], "b-", linewidth=2.2, label=r"Viscous stress: $\partial U^+ / \partial y^+$")
        ax1.semilogx(yp, wall["tau_turb"], "r-", linewidth=2.2, label=r"Turbulent stress: $G = -\overline{u'v'}/u_*^2$")
        ax1.semilogx(yp, wall["tau_visc"] + wall["tau_turb"], "k:", linewidth=1.6, label=r"Total stress (= 1)")
        ax1.set_title(r"Near-Wall Dimensionless Shear Stresses (Viscous vs. Reynolds)")
        ax1.set_xlabel(r"$y^+ = u_* y / \nu$")
        ax1.set_ylabel("Dimensionless Stress")
        ax1.set_xlim(0.2, 1000)
        ax1.set_ylim(-0.02, 1.08)
        ax1.legend(loc="center right", fontsize=9.5)
        ax1.grid(True, which="both", linestyle=":", alpha=0.7)

        # Right panel: Fig. 4 — Outer velocity defect law F(eta) vs eta = y / Delta
        defect = turbulent_boundary_layer.defect_law_profile(eta_max=0.8)
        eta = defect["eta"]
        k = turbulent_boundary_layer.KAPPA
        A0 = turbulent_boundary_layer.A0
        ax2 = fig.add_subplot(122)
        ax2.semilogx(eta, defect["F"], "k-", linewidth=2.3, label=r"Defect law Eq. (63)-(65) ($C = 1/44$)")
        eta_log = eta[(eta >= 0.001) & (eta <= 0.15)]
        ax2.semilogx(
            eta_log,
            (1.0 / k) * np.log(eta_log) + A0,
            "r--",
            linewidth=1.8,
            label=rf"Log overlap: $\frac{{1}}{{0.41}}\ln\eta + {A0:.2f}$",
        )
        ax2.set_title(r"Outer Velocity Defect Law $F(\eta) = (U - U_e)/u_*$")
        ax2.set_xlabel(r"$\eta = y / \Delta$  (where $\Delta = U_e \delta^* / u_*$)")
        ax2.set_ylabel(r"$F(\eta)$")
        ax2.set_xlim(1e-3, 0.8)
        ax2.set_ylim(-16, 1.0)
        ax2.legend(loc="lower right", fontsize=9.5)
        ax2.grid(True, which="both", linestyle=":", alpha=0.7)

        fig.tight_layout(rect=[0, 0, 1, 0.92])
        if save:
            _save_fig(fig, "turbulent_wall_stresses_and_defect.png")
        return fig
