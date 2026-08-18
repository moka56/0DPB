#import fusion_neutron_utils as fnu
from scipy.integrate import solve_ivp as s_ivp
from scipy.constants import k as k_B   #boltzmann constant 
import numpy as np
from matplotlib import pyplot
from dt_reac import dt_reactivity,sigma_v


def P_fus_calc(n_D, n_T, sigma_v, E_fus):      
    """
    Parameters:
    n_D (float): Deuterium number density (m^-3)
    n_T (float): Tritium number density (m^-3)
    sigma_v (float): Fusion cross-section (m^2)
    E_fus (float): Energy released per fusion reaction (J)

    Returns:
    float: Fusion power density (W/m^3)
    """
    # Calculate the fusion reaction rate
    R_fus = n_D * n_T *sigma_v  # reactions per unit volume per second

    # Calculate the fusion power density
    P_fus = R_fus * E_fus  # W/m^3
    return P_fus,R_fus

P_fus=P_fus_calc(1e20, 1e20, dt_reactivity(10)[0],17.6 * 1.60218e-13)[0]
R_fus=P_fus_calc(1e20, 1e20, dt_reactivity(10)[0],17.6 * 1.60218e-13)[1]
print(f"Fusion power density (P_fus): {P_fus} W/m^3")
print(f"Fusion reaction rate (R_fus): {R_fus } m^-3 s^-1")
