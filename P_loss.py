#import fusion_neutron_utils as fnu
from scipy.integrate import solve_ivp as s_ivp
from scipy.constants import k as k_B   #boltzmann constant 
import numpy as np
from matplotlib import pyplot
# loss terms
def P_loss_calc(w,tau_E,n,T):
    w=3/2 * n * k_B * T  # total energy density (J/m^3)

    # Calculate the loss power density
    P_loss = w / tau_E  # w/m^3
    P_loss_brem = 1.69e-38 * n**2 * np.sqrt(T)  # w/m^3
    P_loss_total = P_loss + P_loss_brem  # w/m^3

    return P_loss,P_loss_brem,P_loss_total

P_loss=P_loss_calc(1e20, 1e-22, 1e20, 10 * 1.60218e-19)[0]
P_loss_brem=P_loss_calc(1e20, 1e-22, 1e20, 10 * 1.60218e-19)[1]
P_loss_total=P_loss_calc(1e20, 1e-22, 1e20, 10 * 1.60218e-19)[2]
print(f"Loss power density (P_loss): {P_loss} w/m^3")
print(f"Bremsstrahlung loss (P_loss_brem): {P_loss_brem} w/m^3")
print(f"Total loss power density (P_loss_total): {P_loss_total} w/m^3")

