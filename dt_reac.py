#import fusion_neutron_utils as fnu
from scipy.integrate import solve_ivp as s_ivp
from scipy.constants import k as k_B   #boltzmann constant 
import numpy as np
from matplotlib import pyplot 
def dt_reactivity(T_keV):
    """
    Bosch-Hale Maxwellian-averaged D-T reactivity.
    Source: Bosch & Hale, Nucl. Fusion 32 (1992) 611, Table VII / Appendix A.

    Parameters:
    T_keV (float or array): ion temperature in keV. Valid for 0.2-100 keV.

    Returns:
    float or array: reactivity <sigma*v> in m^3/s
    """
    C1 = 1.17302e-9
    C2 = 1.51361e-2
    C3 = 7.51886e-2
    C4 = 4.60643e-3
    C5 = 1.35e-2
    C6 = -1.06750e-4
    C7 = 1.366e-5
    B_G = 34.3827        # sqrt(keV), Gamow for D-T (coloumb barrier penetration factor, likelihood of tunnelling through coulomb barrier)
    mrc2 = 1124656.0      # keV
    #turns T into array so can input lots of T values for plotting later, allows for vectorisation
    T = np.asarray(T_keV, dtype=float)

    theta = T / (1 - (T * (C2 + T * (C4 + T * C6))) /
                     (1 + T * (C3 + T * (C5 + T * C7))))
    psi = (B_G**2 / (4 * theta))**(1/3)

    sigma_v_cm3_s = C1 * theta * np.sqrt(psi / (mrc2 * T**3)) * np.exp(-3 * psi)
    sigma_v = sigma_v_cm3_s * 1e-6
    # paper gives cm^3/s - converted to m^3/s for consistency
    # P_fus_calc function (n in m^-3)
    return sigma_v,T
# values for plotting D-T reactivity
dt_reactivity(np.linspace(0.2,100,100))
T_PLOT=dt_reactivity(np.linspace(0.2,100,100))[1]
sigma_v_m3_s_PLOT=dt_reactivity(np.linspace(0.2,100,100))[0]

plt.plot(T_PLOT,sigma_v_m3_s_PLOT)
plt.xlabel("Temperature (keV)")
plt.ylabel("Reactivity sigma_v (m^3/s)")
plt.title("D-T Reactivity")
plt.show()

print(f"Reactivity <sigma*v> at 10 keV: {dt_reactivity(10)[0]} m^3/s")
