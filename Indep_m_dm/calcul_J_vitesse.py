import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate
import pandas as pd
from pathlib import Path
from scipy.interpolate import PchipInterpolator

CM_KPC = 3.0857e21     # cm par kpc
M_KPC  = 3.0857e19     # m par kpc
KG_GEV = 1.78266e-27   # kg par GeV/c^2
G = 6.67430e-11 # m^3/kg/s^2
rho_s, r_s = 0.184, 24.42   # GeV/cm^3, kpc
rho_sun = 0.3 # GeV cm^-3
r_sun = 8.33 #kpc
c = 3.0e8 # m/s

rad = pd.read_csv("vc_r.csv")["r"].to_numpy()
v_c = pd.read_csv("vc_r.csv")["vc"].to_numpy()
vc_interp = PchipInterpolator(rad, v_c, extrapolate=True)

plt.figure(figsize=(8,6))
plt.plot(rad, v_c, label='Simulation', linestyle="solid")
plt.plot(np.linspace(0, 100, 1000), vc_interp(np.linspace(0, 100, 1000)), linestyle="dashed", label='Interpolation')
plt.savefig('extrapolation', dpi=300)

def rho_NFW(r): #en kpc
    return rho_s * (r_s / r) * (1 + r / r_s)**(-2)
'''
def moment(n, r):
    return 
    return integrate.tplquad(lambda v_x, v_y, v_z: 8*f((v_x, v_y, v_z), r)*np.sqrt(v_x**2 + v_y**2 + v_z**2)**n, 0, np.inf, 0, np.inf, 0, np.inf)[0]
'''

def moment(n,r, sim=False):
    if sim:
        if r <= rad[-1]:
            sigma = np.sqrt(2/3) * vc_interp(r) * 1000
            return {0: 1, 2: 1.5 * sigma**2, 4: 3.75 * sigma**4}[n]
        else:
            return 0

    sigma = np.sqrt(2/3) * circular_speed(r)
    return {0: 1, 2: 1.5 * sigma**2, 4: 3.75 * sigma**4}[n]

def J_factor(theta, model,n, sim=False):
    r = lambda l: np.sqrt(r_sun**2 + l**2 -2*r_sun*l*np.cos(theta))
    if sim:
        return integrate.quad(lambda l: (1/r_sun)*(model(r(l))/rho_sun)**2*moment(n, r(l), sim=True)/(c**n), 0, 100)[0]
    return integrate.quad(lambda l: (1/r_sun)*(model(r(l))/rho_sun)**2*moment(n, r(l))/(c**n), 0, 100)[0]


def mass_enclosed(r) : # r en kpc
    #retourne la masse totale de matière noire contenue dans un rayon r (en kpc) pour le profil NFW (masse en GeV)                   # r en kpc -> masse en GeV
    x = r / r_s
    return 4*np.pi*rho_s*(r_s*CM_KPC)**3 * (np.log(1+x) - x/(1+x))

def circular_speed (r):
    #retourne la vitesse circulaire à un rayon r (en kpc) pour le profil NFW (vitesse en m/s)
    return np.sqrt(2* G * mass_enclosed(r) * KG_GEV / (r*M_KPC))

'''
def f(v, r) : 
    sigma_v_rel = np.sqrt(2/3) * circular_speed(r) # vitesse de dispersion en m/s
    N = np.pi**(-3/2) * sigma_v_rel**(-3)
    return N * np.exp(-np.linalg.norm(v)**2 / sigma_v_rel**2)
'''

print(str(J_factor(10*np.pi/180, model=rho_NFW, n=4, sim=True)) + " a")

plt.figure(figsize=(8,6))
plt.semilogy(np.linspace(0, 180, 500), [J_factor(theta*np.pi/180, model=rho_NFW, n=0) for theta in np.linspace(0.01, 180, 500)], label='s-wave')
plt.semilogy(np.linspace(0, 180, 500), [J_factor(theta*np.pi/180, model=rho_NFW, n=2) for theta in np.linspace(0.01, 180, 500)], label='p-wave')
plt.semilogy(np.linspace(0, 180, 500), [J_factor(theta*np.pi/180, model=rho_NFW, n=4) for theta in np.linspace(0.01, 180, 500)], label='d-wave')
plt.semilogy(np.linspace(0, 180, 500), [J_factor(theta*np.pi/180, model=rho_NFW, n=2, sim=True) for theta in np.linspace(0.01, 180, 500)], linestyle="dashed", label='p-wave sim')
plt.semilogy(np.linspace(0, 180, 500), [J_factor(theta*np.pi/180, model=rho_NFW, n=4, sim=True) for theta in np.linspace(0.01, 180, 500)], linestyle="dashed", label='d-wave sim')
plt.xlabel(r"$\theta$ (degrees)")
plt.ylabel(r'J-factor [GeV$^2$ cm$^{-5}$]')
plt.legend()
<<<<<<< HEAD
plt.savefig('J_factor_vitesse_dimension', dpi=300) 

=======
plt.savefig('J_factor_vitesse', dpi=300) 
>>>>>>> 4800d9d609f38fe4fb2bc4c1e25080f181032f32
