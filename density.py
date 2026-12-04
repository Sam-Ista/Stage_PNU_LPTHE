import numpy as np
import matplotlib.pyplot as plt

rho_s = [0.184, 0.033, 0.021, 1.387, 0.712, 0.105] #GeV/cm^3
r_s = [24.42, 28.44, 35.24, 4.38, 12.67, 30.28] #kpc
alpha = [0.17, 0.11]

r = np.logspace(-4,2,100) #kpc

rho_NFW = rho_s[0] * (r_s[0]/ r) * (1 + r/r_s[0])**(-2)
rho_EinA = rho_s[1] * np.exp(-2/alpha[0] * ((r/r_s[1])**alpha[0] - 1))
rho_EinB = rho_s[2] * np.exp(-2/alpha[1] * ((r/r_s[2])**alpha[1] - 1))
rho_Iso = rho_s[3]/(1 + (r/r_s[3])**2)
rho_Bur = rho_s[4]/((1 + r/r_s[4]) * (1 + (r/r_s[4])**2))
rho_Moo = rho_s[5] * ((r_s[5]/r)**1.16) * ((1 + r/r_s[5])**(-1.84))

plt.figure(figsize=(8,6))
plt.loglog(r, rho_NFW, label='NFW', color='blue')
plt.loglog(r, rho_EinA, label='Einasto', color='orange')
plt.loglog(r, rho_EinB, label='Einasto B', color='green')
plt.loglog(r, rho_Iso, label='Isothermal', color='red')
plt.loglog(r, rho_Bur, label='Burkert', color='purple')
plt.loglog(r, rho_Moo, label='Moore', color='brown')
plt.legend()
plt.xlabel('Radius (kpc)')
plt.ylabel('$\\rho_{\\rm DM}$ (GeV/cm$^3$)')
plt.savefig('density_profiles.png', dpi=300)


