import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parent.parent))
from Indep_m_dm.calcul_J import J_bar_disk, J_bar_rect, rho_NFW, rho_Iso, rho_Ein


KPC_CM = 3.0857e21
r_sun = 8.33        # kpc
rho_sun = 0.3*10**3 # MeV/cm^3
sigma_v = 3e-26     # cm^3/s

masses = pd.read_csv("masses.csv")["m_MeV"].to_numpy()
profils = {"NFW": rho_NFW, "Isotherme": rho_Iso, "Einasto": rho_Ein}

b_min, b_max = 0.0, np.radians(15)
l_min, l_max = 0.0, np.radians(15)

def delta_omega_rect(b_min, b_max, l_min, l_max):
    return 4 * (l_max - l_min) * (np.sin(b_max) - np.sin(b_min))

def flux_photons(J_bar, delta_omega, dN_dx, m_dm):
    return (sigma_v * r_sun * KPC_CM / (8 * np.pi)) * (rho_sun / m_dm)**2 \
           * (1 / m_dm) * J_bar * delta_omega * dN_dx

#Indep de m_dm : on calcule J_bar pour chaque profil une seule fois
d_omega = delta_omega_rect(b_min, b_max, l_min, l_max)
J_bars = {}
for nom, rho in profils.items():
    J_bars[nom] = J_bar_rect(b_min, b_max, l_min, l_max, model=rho)

# On trace le flux de photons pour chaque profil et chaque masse
for m in masses:
    data = pd.read_csv(f"resultats_masses/canal_b/resultats_{m}MeV.csv")      # lu une seule fois par masse
    x = data["x"].to_numpy()
    dN_dx = data["dNdx"].to_numpy()
    E = m * x

    plt.figure(figsize=(7, 5))
    for nom in profils:
        dPhi_dE = flux_photons(J_bars[nom], d_omega, dN_dx, m)
        plt.loglog(E, E**2 * dPhi_dE, label=f"{nom} ($\\bar J$ = {J_bars[nom]:.3g})")

    plt.xlabel(r"$E_\gamma$ [MeV]")
    plt.ylabel(r"$E_\gamma^2\, d\Phi/dE_\gamma$ [MeV cm$^{-2}$ s$^{-1}$]")
    plt.title(f"$m_{{\\rm DM}}$ = {m} MeV")
    plt.legend()
    plt.grid(True, which="both", alpha=0.3)
    #plt.savefig(f"flux_m{m}MeV.png", dpi=300)
    plt.close()
