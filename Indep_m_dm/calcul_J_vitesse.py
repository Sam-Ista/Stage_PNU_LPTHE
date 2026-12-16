import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate

rho_sun = 0.3 # GeV/cm^3
r_sun = 8.33 #kpc

def rho_NFW(r): #en kpc
    rho_s = 0.184
    r_s = 24.42
    return rho_s * (r_s / r) * (1 + r / r_s)**(-2)

def J_factor(theta, model):
    return integrate.quad(lambda l: 1/r_sun * (model(np.sqrt)))



def circular_speed (r, rho_0, r_s):
    


def f(v) : 
