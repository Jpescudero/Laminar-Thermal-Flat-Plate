"""Shooting method solver for boundary-value ODEs (Blasius, Falkner-Skan, thermal)."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt


class shooting_method:
    """Solves boundary-value ODEs using the shooting method (secant / Brent)."""

    def __init__(self):
        self.nmax = 200          # Maximum number of secant iterations
        self.eps = 1e-8          # Convergence tolerance on shooting parameter / residual
        self.s = [1e-4, 1.0]     # Initial guesses [s0, s1]
        self.p = -1              # Index of guessed initial condition in y0
        self.q = 0               # Index of target boundary value in y(x_end)
        self.s_guesses = np.linspace(0.0, 2.5, 50)
        self.rtol = 1e-9
        self.atol = 1e-11
        self.non_negative_q = False  # If True, reject trajectories where y[:, q] goes negative

    def _integrate(self, df, x, y0, args_list):
        """Integrate IVP y' = df(y, x, *args) over grid x using RK45."""
        def rhs(t, y):
            if args_list:
                return df(y, t, *args_list)
            return df(y, t)

        # Stop early if solution blows up so shooting can recover gracefully
        def blowup(t, y):
            return 1e4 - np.max(np.abs(y))

        blowup.terminal = True
        blowup.direction = -1

        events = [blowup]
        if self.non_negative_q:
            q_idx = self.q

            def underflow(t, y):
                return y[q_idx] + 1e-2

            underflow.terminal = True
            underflow.direction = -1
            events.append(underflow)

        sol = solve_ivp(
            rhs,
            (float(x[0]), float(x[-1])),
            list(y0),
            method="RK45",
            t_eval=x,
            rtol=self.rtol,
            atol=self.atol,
            events=events,
        )
        if not sol.success or sol.y.shape[1] != len(x):
            # Distinguish overshoot (+inf) vs underflow (-inf) when non_negative_q is set
            if self.non_negative_q and sol.y.shape[1] > 0:
                if len(sol.t_events) > 1 and len(sol.t_events[1]) > 0:
                    return ("underflow", None)
                if sol.y[self.q, -1] > 1.0:
                    return ("overshoot", None)
            return None
        return sol.y.T

    def _residual(self, s_val, df, x, f0, finf, args_list):
        y0 = list(f0)
        y0[self.p] = float(s_val)
        sol = self._integrate(df, x, y0, args_list)
        if sol is None:
            return np.nan
        if isinstance(sol, tuple):
            return -1e3 if sol[0] == "underflow" else 1e3
        return float(sol[-1, self.q] - finf[self.q])

    def plot_error_function(self, df, x, f0, finf, args_list=()):
        phi = [self._residual(s_g, df, x, f0, finf, args_list) for s_g in self.s_guesses]
        fig = plt.figure()
        plt.plot(self.s_guesses, phi)
        plt.axhline(0.0, color="k", linestyle="--", linewidth=0.8)
        plt.title("Error Phi-function for shooting method")
        plt.ylabel("phi(s)")
        plt.xlabel("s")
        plt.grid(visible=True, which="both")
        return fig

    def error_function(self, phi0, phi1, s0, s1):
        if abs(phi1 - phi0) > 1e-15:
            return -phi1 * (s1 - s0) / float(phi1 - phi0)
        return 0.0

    def first_guess(self, df, x, f0, finf, args_list=()):
        return self._residual(self.s[0], df, x, f0, finf, args_list)

    def _find_bracket(self, df, x, f0, finf, args_list, scan_grid):
        """Scan for a sign-change bracket [a, b] where residual is finite."""
        prev_s = None
        prev_r = None
        for s_val in scan_grid:
            r = self._residual(s_val, df, x, f0, finf, args_list)
            if np.isfinite(r):
                if abs(r) <= self.eps:
                    return (s_val, s_val)
                if prev_r is not None and np.sign(r) != np.sign(prev_r):
                    return (prev_s, s_val)
                prev_s = s_val
                prev_r = r
        return None

    def execute(self, df, x, f0, finf, args_list=(), bracket=None):
        """Solve the BVP and return solution array of shape (len(x), len(f0)).

        Uses Brent's method when a sign-changing bracket is found (guaranteed
        convergence for Falkner-Skan, suction/blowing, and linear thermal ODEs),
        falling back to damped secant iterations.
        """
        y0 = list(f0)

        # 1. Try explicit bracket or secant endpoints if they bracket a root
        if bracket is not None:
            a, b = bracket
            ra = self._residual(a, df, x, y0, finf, args_list)
            rb = self._residual(b, df, x, y0, finf, args_list)
            if np.isfinite(ra) and np.isfinite(rb) and np.sign(ra) != np.sign(rb):
                s_star = brentq(
                    self._residual,
                    a,
                    b,
                    args=(df, x, y0, finf, args_list),
                    xtol=self.eps,
                    rtol=self.eps,
                    maxiter=self.nmax,
                )
                y0[self.p] = s_star
                return self._integrate(df, x, y0, args_list)

        # 2. Try initial guesses s[0], s[1] as a bracket first
        r0 = self._residual(self.s[0], df, x, y0, finf, args_list)
        r1 = self._residual(self.s[1], df, x, y0, finf, args_list)
        if np.isfinite(r0) and np.isfinite(r1) and np.sign(r0) != np.sign(r1):
            s_star = brentq(
                self._residual,
                self.s[0],
                self.s[1],
                args=(df, x, y0, finf, args_list),
                xtol=self.eps,
                rtol=self.eps,
                maxiter=self.nmax,
            )
            y0[self.p] = s_star
            return self._integrate(df, x, y0, args_list)

        # 3. Try damped secant from s[0], s[1] if both residuals are finite
        if np.isfinite(r0) and np.isfinite(r1):
            s0, s1 = float(self.s[0]), float(self.s[1])
            phi0, phi1 = r0, r1
            for _ in range(self.nmax):
                if abs(phi1) <= self.eps:
                    y0[self.p] = s1
                    return self._integrate(df, x, y0, args_list)
                ds = self.error_function(phi0, phi1, s0, s1)
                if not np.isfinite(ds) or abs(ds) == 0.0:
                    break
                # Clamp step size to prevent diverging into blow-up region
                ds = float(np.clip(ds, -1.0, 1.0))
                s_next = s1 + ds
                phi_next = self._residual(s_next, df, x, y0, finf, args_list)
                if not np.isfinite(phi_next):
                    break
                s0, phi0 = s1, phi1
                s1, phi1 = s_next, phi_next
                if abs(ds) <= self.eps and abs(phi1) <= 1e-6:
                    y0[self.p] = s1
                    return self._integrate(df, x, y0, args_list)

        # 4. Automatic bracket search (first dense inside [s0, s1], then wider)
        local_lo = min(self.s[0], self.s[1])
        local_hi = max(self.s[0], self.s[1])
        found = self._find_bracket(
            df, x, y0, finf, args_list, np.linspace(local_lo, local_hi, 60)
        )
        if found is None:
            lo = min(local_lo, -5.0)
            hi = max(local_hi, 5.0)
            scan = np.unique(np.concatenate([
                np.linspace(0.0, hi, 80),
                np.linspace(lo, 0.0, 80),
            ]))
            found = self._find_bracket(df, x, y0, finf, args_list, scan)
        if found is None:
            raise RuntimeError(
                f"Shooting method failed to bracket a root in [{local_lo}, {local_hi}]."
            )
        if found[0] == found[1]:
            s_star = found[0]
        else:
            s_star = brentq(
                self._residual,
                found[0],
                found[1],
                args=(df, x, y0, finf, args_list),
                xtol=self.eps,
                rtol=self.eps,
                maxiter=self.nmax,
            )
        y0[self.p] = s_star
        return self._integrate(df, x, y0, args_list)
