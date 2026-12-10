import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate
import pandas as pd
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parent.parent))
from Indep_m_dm.calcul_J import J_bar_disk, J_bar_rect, rho_NFW, rho_Iso, rho_Ein

KPC_CM = 3.0857e21   # 1 kpc en cm
r_sun = 8.33 #kpc
rho_sun = 0.3 # GeV/cm^3
sigma_v = 3*10**(-26) #cm^3/s
m_dm = 1000 #GeV

def delta_omega_rect(b_min, b_max, l_min, l_max): 
    return 4 * (l_max - l_min) * (np.sin(b_max) - np.sin(b_min))

def flux_photons(J_bar, delta_omega, dN_dx): #flux of photons in cm^-2 s^-1
    return (sigma_v * r_sun * KPC_CM / (8 * np.pi)) * (rho_sun / m_dm)**2 * (1/m_dm) * J_bar * delta_omega * dN_dx

data = pd.read_csv("resultats_1_TeV.csv") 
x = data["x"].to_numpy()
dN_dx = data["dNdx"].to_numpy()
E = m_dm * x  
b_min, b_max = 0.0, np.radians(15)
l_min, l_max = 0.0, np.radians(15)
J_bar = J_bar_rect(b_min, b_max, l_min, l_max, model=rho_NFW)   
d_omega = delta_omega_rect(b_min, b_max, l_min, l_max)
dPhi_dE = flux_photons(J_bar, d_omega, dN_dx)

profils = {"NFW": rho_NFW, "Isotherme": rho_Iso, "Einasto": rho_Ein}

d_omega = delta_omega_rect(b_min, b_max, l_min, l_max)   

plt.figure(figsize=(7, 5))
for nom, rho in profils.items():
    J_bar = J_bar_rect(b_min, b_max, l_min, l_max, model=rho)
    dPhi_dE = flux_photons(J_bar, d_omega, dN_dx)
    plt.loglog(x, dPhi_dE, label=f"{nom} ($\\bar J$ = {J_bar:.3g})")

infos = (
    f"$m_{{\\rm DM}}$ = {m_dm} GeV\n"
    f"Canal : $b\\bar b$\n"
    f"Région : $|b|<{np.degrees(b_max):.0f}^\\circ$, $|\\ell|<{np.degrees(l_max):.0f}^\\circ$"
)

ax = plt.gca()
ax.text(0.03, 0.05, infos, transform=ax.transAxes,
        fontsize=9, va="bottom", ha="left",
        bbox=dict(boxstyle="round", facecolor="white", edgecolor="gray", alpha=0.85))

plt.xlabel(r"$x = E_\gamma / m_{\rm DM}$")
plt.ylabel(r"$d\Phi/dE_\gamma$ [GeV$^{-1}$ cm$^{-2}$ s$^{-1}$]")
plt.legend()
plt.grid(True, which="both", alpha=0.3)
plt.savefig('flux_photons', dpi=300) 