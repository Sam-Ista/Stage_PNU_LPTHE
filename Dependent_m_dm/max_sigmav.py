import numpy as np
import matplotlib.pyplot as plt
import scipy.integrate as integrate
import pandas as pd
import sys
from pathlib import Path
sys.path.append(str(Path(__file__).resolve().parent.parent))
from Indep_m_dm.calcul_J import J_bar_disk, J_bar_rect, rho_NFW, rho_Iso, rho_Ein
from scipy.optimize import minimize_scalar


resultats_masses = Path(__file__).parent / "resultats_masses" / "canal_W"

KPC_CM = 3.0857e21
r_sun = 8.33        # kpc
rho_sun = 0.3*10**3 # MeV/cm^3
sigma_v = 3e-26     # cm^3/s

profils = {"NFW": rho_NFW, "Isotherme": rho_Iso, "Einasto": rho_Ein}

L_m_dm = np.array([])  # liste des masses de DM
L_NFW = np.array([])  # liste des sigmav_max pour le profil NFW
L_Iso = np.array([])  # liste des sigmav_max pour le profil Isotherme
L_Ein = np.array([])  # liste des sigmav_max pour le profil Einasto

def delta_omega_rect(b_min, b_max, l_min, l_max):
    return 4 * (l_max - l_min) * (np.sin(b_max) - np.sin(b_min))

def flux_photons(J_bar, delta_omega, dN_dx, sigmav, m_dm):
    return (sigmav * r_sun * KPC_CM / (8 * np.pi)) * (rho_sun / m_dm)**2 \
           * (1 / m_dm) * J_bar * delta_omega * dN_dx

b_min, b_max = 0.0, np.radians(15)
l_min, l_max = 0.0, np.radians(15)
E_FERMI, E_FERMI_dNdE_FERMI = np.loadtxt("../Indep_m_dm/obs_FERMI.csv", delimiter=',', skiprows=1, usecols=(0, 1), unpack=True)

d_omega = delta_omega_rect(b_min, b_max, l_min, l_max)
J_bars = {}
for nom, rho in profils.items():
    J_bars[nom] = J_bar_rect(b_min, b_max, l_min, l_max, model=rho)

def interpolate_flux(E_grid, E_FERMI, E_FERMI_dNdE_FERMI):
    """
    Interpolates the FERMI flux data onto a given energy grid using log-log interpolation.

    Parameters:
    - E_grid: The energy grid to interpolate onto.
    - E_FERMI: The energy values from FERMI data.
    - E_FERMI_dNdE_FERMI: The corresponding flux values from FERMI data.

    Returns:
    - Interpolated flux values on the specified energy grid.
    """
    return np.exp(np.interp(np.log(E_grid), np.log(E_FERMI), np.log(E_FERMI_dNdE_FERMI)))

#on va realiser cela avec une masse qui diffère c'est à dire en ouvrant chacun des csv de masse différente et en calculant le flux de photons pour chaque profil et chaque masse. Ensuite, on va comparer le flux de photons avec les données de FERMI pour déterminer la valeur maximale de sigmav qui est compatible avec les observations.

for fic in resultats_masses.glob("resultats_*.csv"):
    data = pd.read_csv(fic)
    x = data["x"].to_numpy()
    dN_dx = data["dNdx"].to_numpy()
    m_dm = int(fic.stem.split("_")[1].split("MeV")[0])   # extraire la masse de DM à partir du nom du fichier
    L_m_dm = np.append(L_m_dm, m_dm)  # ajouter la masse à la liste des masses
    E = m_dm * x 

    for nom, rho in profils.items():
        J_bar = J_bars[nom]
        dPhi_dE = flux_photons(J_bar, d_omega, dN_dx, sigma_v, m_dm)

        model_at_FERMI = E_FERMI**2 * interpolate_flux(E_FERMI, E, dPhi_dE)
        A = model_at_FERMI / sigma_v           # modèle par unité de sigmav
        D = E_FERMI_dNdE_FERMI

        ratio = D / A
        i_max = np.argmin(ratio)
        sigmav_max = ratio[i_max]

        if nom == "NFW":
            L_NFW = np.append(L_NFW, sigmav_max)

        elif nom == "Isotherme":
            L_Iso = np.append(L_Iso, sigmav_max)

        elif nom == "Einasto":
            L_Ein = np.append(L_Ein, sigmav_max)

L_tot_NFW = np.sort(np.array(list(zip(L_m_dm, L_NFW))), axis=0) #on trie les masses croissantes
L_tot_Iso = np.sort(np.array(list(zip(L_m_dm, L_Iso))), axis=0)
L_tot_Ein = np.sort(np.array(list(zip(L_m_dm, L_Ein))), axis=0)
plt.figure(figsize=(7, 5))
plt.loglog(L_tot_NFW[:, 0]*10**(-3), L_tot_NFW[:, 1], 'o-', label='NFW', markersize=3)
plt.loglog(L_tot_Iso[:, 0]*10**(-3), L_tot_Iso[:, 1], 's-', label='Isotherme', markersize=3)
plt.loglog(L_tot_Ein[:, 0]*10**(-3), L_tot_Ein[:, 1], '^-', label='Einasto', markersize=3)

infos = (
    f"Canal : " r"$W^+ W^-  $""\n"
    f"Region : $|b|<{np.degrees(b_max):.0f}^\\circ$, $|\\ell|<{np.degrees(l_max):.0f}^\\circ$"
)

ax = plt.gca()
ax.text(0.97, 0.05, infos, transform=ax.transAxes,
        fontsize=9, va="bottom", ha="right", multialignment="left",
        bbox=dict(boxstyle="round", facecolor="white", edgecolor="gray", alpha=0.85))

plt.xlabel(r"$m_{\rm DM}$ [GeV]")
plt.ylabel(r"$\langle \sigma v \rangle_{\rm max}$ [cm$^3$/s]")
plt.legend()
plt.grid(True, which="both", alpha=0.3)
plt.savefig('sigmav_max_comparaison_W', dpi=300)