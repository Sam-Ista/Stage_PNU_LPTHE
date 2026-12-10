import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate
import pandas as pd
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parent.parent))
from Indep_m_dm.calcul_J import J_bar_disk, J_bar_rect, rho_NFW, rho_Iso, rho_Ein

KPC_CM = 3.0857e21   # 1 kpc en cm
r_sun = 8.33 #kpc
rho_sun = 0.3*10**3 # MeV/cm^3
sigma_v = 3*10**(-26) #cm^3/s
m_dm = 1*10**6 #MeV

def delta_omega_rect(b_min, b_max, l_min, l_max): 
    return 4 * (l_max - l_min) * (np.sin(b_max) - np.sin(b_min))

def flux_photons(J_bar, delta_omega, dN_dx, sigmav = sigma_v, mDM = m_dm): #flux of photons in cm^-2 s^-1
    return (sigmav * r_sun * KPC_CM / (8 * np.pi)) * (rho_sun / mDM)**2 * (1/mDM) * J_bar * delta_omega * dN_dx

data = pd.read_csv("resultats_1_TeV.csv") 
x = data["x"].to_numpy()
dN_dx = data["dNdx"].to_numpy()
E = m_dm * x  
b_min, b_max = 0.0, np.radians(15)
l_min, l_max = 0.0, np.radians(15)
J_bar = J_bar_rect(b_min, b_max, l_min, l_max, model=rho_NFW)   
d_omega = delta_omega_rect(b_min, b_max, l_min, l_max)
dPhi_dE = flux_photons(J_bar, d_omega, dN_dx)

data_2 = pd.read_csv("../Indep_m_dm/obs_FERMI.csv", skipinitialspace=True)
E_FERMI = data_2["E"].to_numpy()
E_FERMI_dNdE_FERMI = data_2["E2dNdE"].to_numpy()

plt.figure(figsize=(7, 5))

plt.loglog(E_FERMI, E_FERMI_dNdE_FERMI, 'o', label='FERMI-LAT', markersize=3, color='black')

profils = {"NFW": rho_NFW, "Isotherme": rho_Iso, "Einasto": rho_Ein}

d_omega = delta_omega_rect(b_min, b_max, l_min, l_max)   

for nom, rho in profils.items():
    J_bar = J_bar_rect(b_min, b_max, l_min, l_max, model=rho)
    dPhi_dE = flux_photons(J_bar, d_omega, dN_dx)
    plt.loglog(E, E**2 * dPhi_dE, label=f"{nom} ($\\bar J$ = {J_bar:.3g})")

infos = (
    f"$m_{{\\rm DM}}$ = 10**6 MeV\n"
    f"Canal : $b\\bar b$\n"
    f"Region : $|b|<{np.degrees(b_max):.0f}^\\circ$, $|\\ell|<{np.degrees(l_max):.0f}^\\circ$"
)

ax = plt.gca()
ax.text(0.03, 0.05, infos, transform=ax.transAxes,
        fontsize=9, va="bottom", ha="left",
        bbox=dict(boxstyle="round", facecolor="white", edgecolor="gray", alpha=0.85))

plt.xlabel(r"$E_\gamma$ [MeV]")
plt.xlim(1e3, 1e5)
plt.ylim(1e-8, 1e-2)
plt.ylabel(r"$E_\gamma^2 \frac{d\Phi}{dE_\gamma}$ [MeV cm$^{-2}$ s$^{-1}$]")
plt.legend()
plt.grid(True, which="both", alpha=0.3)
plt.savefig('flux_photons_FERMI', dpi=300) 