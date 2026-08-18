from scipy.integrate import solve_ivp as s_ivp
from scipy.constants import k as k_B   #boltzmann constant 
import numpy as np
from matplotlib import pyplot as plt
from dt_reac import dt_reactivity
from P_fus import P_fus_calc
from P_loss import P_loss_calc
n = 1e20        # m^-3, fixed density (simplest case)
n_D =n_T = n / 2    # m^-3, deuterium density
tau_E = 1.0     # s, confinement time
E_fus = 17.6 * 1.60218e-13   # J per D-T reaction
P_aux=0
def dwdt(t,y):
    w = y[0]  # total energy density in J/m^3
    T=2/3*w/((n_D+n_T)) #in joules
    T_keV=T/1.60218e-16 #in keV
    sigma_v=dt_reactivity(T_keV)[0] # reactivity at temperature T
    # Calculate the fusion power density
    P_fus = P_fus_calc(n_D, n_T,sigma_v, E_fus)
    n=n_D+n_T
    # Calculate the loss power density
    P_loss_total = P_loss_calc(w,tau_E,n,T)
    # Calculate the rate of change of total energy density
    dwdt = P_fus + P_aux - P_loss_total  # J/m^3/s

    return [dwdt] #has to be an array for solve_ivp to work

T0_keV=10
W0=3/2 * (n_D+n_T) * T0_keV * 1.60218e-16 #initial total energy density in J/m^3
t_span=(0,1) #time span for the simulation in seconds
t_eval=np.linspace(t_span[0],t_span[1],10) #time points at which to store the computed solution for plotting smoothly

solution=s_ivp(dwdt,t_span,[W0],t_eval=t_eval)
pyplot.plot(solution.t,solution.y[0])
pyplot.xlabel("Time (s)")
pyplot.ylabel("Total Energy Density (J/m^3)")
pyplot.show()