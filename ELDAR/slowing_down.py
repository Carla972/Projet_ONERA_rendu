import sys
sys.path.append("/d/pcaron/Documents/PYTHON_MODULES/")
sys.path.append("D:/pcaron/Documents/ONERA/PYTHON_MODULES/")
# import physics.tools as tools
from scipy.interpolate import interp1d
from scipy.integrate import solve_ivp
import numpy as np


def custom_sampling(rmin, rmax, n, alpha=0.5):
    """
    Échantillonnage entre rmin et rmax avec un paramètre alpha :
    - alpha=0 = linéaire
    - alpha=1 = log
    Valeurs intermédiaires donnent un compromis.
    """
    t = np.linspace(0, 1, n)
    return rmin * (rmax/rmin)**(t**alpha)


def compute_continous_slowing_down(E0_MeV, thickness_mm, energies, dedx, method="RK45"):
    """
    Compute the continous slowing down depending (energy, dedxelec)
    inputs: incident energy, crossed thickness, (energy, dedxelec), method
    output: output energy
    method = [RK45, RK23, DOP853, Radau, BDF, LSODA]
    """
    
    energies = np.insert(energies, 0, 0)
    dedx= np.insert(dedx, 0, 0)
    dedx_interp = interp1d(energies, dedx, kind="linear", bounds_error=False, fill_value=0.0)

    def dEdx(x, E):
        return -dedx_interp(E)  # dE/dx = -S(E)
    
    n_points = 10000
    rmin = 1e-6 # 1 nm
    # range_eval = np.geomspace(rmin, thickness_mm, n_points)
    range_eval = custom_sampling(rmin, thickness_mm*0.99999, n_points, alpha=0.6)

    # intégration de 0 à thickness_mm
    sol = solve_ivp(
        dEdx,
        t_span=(rmin, thickness_mm),
        y0=[E0_MeV],
        method=method,
        t_eval=range_eval,
        dense_output=True,
        rtol=1e-6, atol=1e-9
    )

    e_final = sol.y[0, -1]
    range_profile = sol.t
    e_profile = sol.y[0]
    return max(e_final, 0.0), e_profile, range_profile


if __name__ == "__main__":
    print("slowing down...")