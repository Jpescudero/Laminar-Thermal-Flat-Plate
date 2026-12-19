"""Freestream fluid properties for incompressible air flow over a flat plate."""


class freestream:
    """Represents freestream air flow properties (Sutherland viscosity, ideal gas).

    Parameters
    ----------
    ue : float
        Freestream velocity (m/s).
    L : float
        Characteristic plate length (m).
    P : float, optional
        Freestream static pressure (Pa), default 101325.0.
    T : float, optional
        Freestream static temperature (K), default 300.0.
    Pr : float or None, optional
        Optional override for Prandtl number. If None, computed as cp * mu / k.
    """

    def __init__(self, ue, L, P=101325.0, T=300.0, Pr=None):
        self.ue = float(ue)          # Freestream velocity (m/s)
        self.P = float(P)            # Static pressure (Pa)
        self.T = float(T)            # Static temperature (K)
        self.R = 287.0               # Specific gas constant for air (J/(kg*K))
        self.k = 0.0262              # Air thermal conductivity at ~300 K (W/(m*K))
        self.cp = 1005.0             # Air specific heat at constant pressure (J/(kg*K))
        self.L = float(L)            # Characteristic length (m)

        # Dynamic viscosity via Sutherland's law (Pa*s)
        self.mu = (1.458e-6 * self.T ** 1.5) / (self.T + 110.4)

        # Density via ideal gas law (kg/m^3)
        self.rho = self.P / (self.R * self.T)

        # Kinematic viscosity (m^2/s)
        self.nu = self.mu / self.rho

        # Prandtl number (dimensionless; ~0.708 for air at 300 K)
        self.Pr = float(Pr) if Pr is not None else (self.cp * self.mu / self.k)

        # Plate-length Reynolds number
        self.Re = self.ue * self.L / self.nu

    def print_data(self, delta_est, case=""):
        prefix = f"{case}: " if case else ""
        print(
            f"{prefix}ue = {self.ue:.2f} m/s, "
            f"L = {self.L:.3g} m, "
            f"Re = {self.Re:.3e}, "
            f"Pr = {self.Pr:.3f}, "
            f"delta ~ {delta_est:.5f} m"
        )
