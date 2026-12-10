import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate

rho_sun = 0.3 # GeV/cm^3
r_sun = 8.33 #kpc

def rho_NFW(r): #en kpc
    rho_s = 0.184
    r_s = 24.42
    return rho_s * (r_s / r) * (1 + r / r_s)**(-2)

def rho_Iso(r): #en kpc
    rho_s = 1.387
    r_s = 4.38
    return rho_s / (1 + (r / r_s)**2)

def rho_Ein(r): #en kpc
    rho_s = 0.033
    r_s = 28.44
    alpha = 0.17
    return rho_s * np.exp(-2 / alpha * ((r / r_s)**alpha - 1))

def r(s,theta) : 
    return (r_sun**2 +s**2 - 2*r_sun*s*np.cos(theta))**(1/2)

def J_factor(theta, model): #annihilation J-factor
   return integrate.quad(lambda s: 1/r_sun * (model(r(s, theta))/rho_sun)**2, 0, 100)

def theta(l,b):
    return np.arccos(np.cos(b)*np.cos(l))
    
def J_bar_rect(b_min, b_max, l_min, l_max, model): #annihilation J-bar factor
    return (1 / integrate.quad(lambda b: integrate.quad(lambda l: np.cos(b), l_min, l_max)[0], b_min, b_max)[0]) * integrate.quad(lambda b: integrate.quad(lambda l: np.cos(b) * J_factor(theta(b,l), model=model)[0], l_min, l_max)[0], b_min, b_max)[0]

"""
print(J_bar_rect(0, 15*np.pi/180, 0, 15*np.pi/180, model=rho_NFW))
print(J_bar_rect(0, 15*np.pi/180, 0, 15*np.pi/180, model=rho_Iso))
print(J_bar_rect(0, 15*np.pi/180, 0, 15*np.pi/180, model=rho_Ein))
"""

def J_bar_disk(theta_max, model): #annihilation J-bar factor
    return 1 / integrate.quad(lambda theta: np.sin(theta), 0, theta_max)[0] * integrate.quad(lambda theta: np.sin(theta) * J_factor(theta, model=model)[0], 0, theta_max)[0]

"""
print(J_bar_disk(1*np.pi/180, model=rho_NFW))
print(J_bar_disk(1*np.pi/180, model=rho_Iso))
print(J_bar_disk(1*np.pi/180, model=rho_Ein))
"""

""" 
plt.figure(figsize=(8,6))
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_NFW)[0] for theta in np.linspace(0.1, 180, 100)])
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_Iso)[0] for theta in np.linspace(0.1, 180, 100)])
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_Ein)[0] for theta in np.linspace(0.1, 180, 100)])
plt.xlabel('Angle (degrees)')
plt.ylabel('J-factor')
plt.legend(['NFW', 'Isothermal', 'Einasto'])
plt.savefig('J_factor', dpi=300) 

"""
