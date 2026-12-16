import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate

rho_sun = 0.3 # GeV/cm^3
r_sun = 8.33 #kpc
c = 3.0e10 # cm/s

def rho_NFW(r): #en kpc
    rho_s = 0.184
    r_s = 24.42
    return rho_s * (r_s / r) * (1 + r / r_s)**(-2)

def moment(n, r):
    return integrate.tplquad(lambda v_x, v_y, v_z: f((v_x, v_y, v_z), r)*np.sqrt(v_x**2 + v_y**2 + v_z**2)**n, 0, np.inf, 0, np.inf, 0, np.inf)[0]

def J_factor(theta, model,n):
    r = lambda l: np.sqrt(r_sun**2 + l**2 -2*r_sun*l*np.cos(theta))
    return integrate.quad(lambda l: 1/r_sun * (model(r(l))/rho_sun)**2*moment(n, r(l))/(c**n), 0, 100)[0]


