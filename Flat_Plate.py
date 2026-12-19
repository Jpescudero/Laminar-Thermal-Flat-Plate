"""Flat plate geometry and computational grid generation."""

import numpy as np


class flat_plate:
    """Represents a flat plate of length L, width w, and surface temperature Tp."""

    def __init__(self, L, Tp, w=1.0):
        self.L = float(L)       # Length of the plate (m)
        self.w = float(w)       # Width of the plate (m)
        self.Tp = float(Tp)     # Plate surface temperature (K)
        self.x, self.y = [], []
        self.X, self.Y = [], []
        self.eta = []
        self.ETA = []

    def grid(self, delta_est, ue, nu, n_x=500, n_y=300, eta_max=10.0):
        """Generate streamwise (x), wall-normal (y), and similarity (eta) grids."""
        # Log-spaced x grid to resolve the leading-edge singularity accurately
        self.x = self.L * np.logspace(-6, 0, n_x + 1)

        # Wall-normal y grid covering both laminar and turbulent thicknesses
        Re_L = ue * self.L / nu
        delta_turb_est = 0.38 * self.L * (Re_L ** (-0.2))
        y_top = max(12.0 * delta_est, 1.5 * delta_turb_est)
        self.y = np.linspace(0.0, y_top, n_y + 1)

        # Similarity variable grid for hydrodynamic boundary layer
        self.eta = np.linspace(0.0, float(eta_max), n_x + 1)

        # 2D physical meshgrid
        self.X, self.Y = np.meshgrid(self.x, self.y)

        # Baseline Blasius similarity coordinate meshgrid (beta = 0)
        self.ETA = np.sqrt(ue / (2.0 * nu * self.X)) * self.Y
