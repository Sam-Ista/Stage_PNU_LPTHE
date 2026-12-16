import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate

rho_sun = 0.3 # GeV cm^-3
r_sun = 8.33 #kpc
G = 6.67430e-11 # m^3 kg^-1 s^-2
alpha = 3.0857e21 # 1 kpc en cm
c = 3.0e8 # m/s

def rho_NFW(r): #en kpc
    rho_s = 0.184 # GeV cm^-3
    r_s = 24.42 # kpc
    return rho_s * (r_s / r) * (1 + r / r_s)**(-2)
'''
def moment(n, r):
    return 
    return integrate.tplquad(lambda v_x, v_y, v_z: 8*f((v_x, v_y, v_z), r)*np.sqrt(v_x**2 + v_y**2 + v_z**2)**n, 0, np.inf, 0, np.inf, 0, np.inf)[0]
'''

def moment(n,r):
    sigma = np.sqrt(2/3) * circular_speed(r)
    return {0: 1, 2: 1.5 * sigma**2, 4: 3.75 * sigma**4}[n]

def J_factor(theta, model,n):
    r = lambda l: np.sqrt(r_sun**2 + l**2 -2*r_sun*l*np.cos(theta))
    return integrate.quad(lambda l: 1/r_sun * (model(r(l))/rho_sun)**2*moment(n, r(l))/(c**n), 0, 100)[0]

def mass_enclosed(r) : # r en kpc
    #retourne la masse totale de matière noire contenue dans un rayon r (en kpc) pour le profil NFW (masse en GeV)
    return 4 * np.pi * integrate.quad(lambda r_prime: r_prime**2 * rho_NFW(r_prime), 0, r * alpha)[0]

def circular_speed (r): # r en kpc
    #retourne la vitesse circulaire à un rayon r (en kpc) pour le profil NFW (vitesse en m/s)
    r_meters = r * 3.0857e19 # Convertir kpc en mètres
    mass_kg = mass_enclosed(r) * 1.98847e30 # Convertir masse solaire en kg
    return np.sqrt(2 * G * mass_kg / r_meters)

'''
def f(v, r) : 
    sigma_v_rel = np.sqrt(2/3) * circular_speed(r) # vitesse de dispersion en m/s
    N = np.pi**(-3/2) * sigma_v_rel**(-3)
    return N * np.exp(-np.linalg.norm(v)**2 / sigma_v_rel**2)
'''


plt.figure(figsize=(8,6))
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_NFW, n=0) for theta in np.linspace(0.1, 180, 100)], label='s-wave')
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_NFW, n=2) for theta in np.linspace(0.1, 180, 100)], label='p-wave')
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_NFW, n=4) for theta in np.linspace(0.1, 180, 100)], label='d-wave')
plt.xlabel('Angle (degrees)')
plt.ylabel('J-factor')
plt.legend()
plt.savefig('J_factor_vitesse', dpi=300) 

