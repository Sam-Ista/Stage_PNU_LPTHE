import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate

pho_sun = 0.3 # GeV/cm^3
r_sun = 8.33 #kpc

def rho_NFW(r): #en kpc
    pho_s = 0.184
    r_s = 24.42
    return pho_s * (r_s / r) * (1 + r / r_s)**(-2)

def rho_Iso(r): #en kpc
    pho_s = 1.387
    r_s = 4.38
    return pho_s / (1 + (r / r_s)**2)

def rho_EinA(r): #en kpc
    pho_s = 0.033
    r_s = 28.44
    alpha = 0.17
    return pho_s * np.exp(-2 / alpha * ((r / r_s)**alpha - 1))

def J_factor(theta, model):
    return integrate.quad(lambda s: s/r_sun * model((r_sun**2 +s**2 - 2*r_sun*s*np.cos(theta))**(1/2)), 10**(-3), 200)

print(J_factor(np.pi/4, rho_NFW))

plt.figure(figsize=(8,6))
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_NFW)[0] for theta in np.linspace(0, 180, 100)])
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_Iso)[0] for theta in np.linspace(0, 180, 100)])
plt.semilogy(np.linspace(0, 180, 100), [J_factor(theta*np.pi/180, model=rho_EinA)[0] for theta in np.linspace(0, 180, 100)])
plt.xlabel('Angle (degrees)')
plt.ylabel('J-factor (GeV$^2$/cm$^5$)')
plt.legend(['NFW', 'Isothermal', 'Einasto'])
plt.show()