import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate
from calcul_J import J_bar_disk, J_bar_rect, rho_NFW, rho_Iso, rho_Ein
r_sun = 8.33 #kpc
rho_sun = 0.3 # GeV/cm^3
sigma_v = 3*10**(-26) #cm^3/s
m_dm = 1000 #GeV

def delta_omega_rect(b_min, b_max, l_min, l_max): #solid angle in sr
    return 4 * integrate.quad(lambda b: integrate.quad(lambda l: np.cos(b), l_min, l_max)[0], b_min, b_max)[0]

def flux_photons(J_bar, delta_omega, dN_dx): #flux of photons in cm^-2 s^-1
    return (sigma_v / 2) * (rho_sun / m_dm)**2 *(1/m_dm) * J_bar * delta_omega * dN_dx

