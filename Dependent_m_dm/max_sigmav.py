from flux_photon_FERMI import *
from scipy.optimize import minimize_scalar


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

for fic

for nom, rho in profils.items():
    J_bar = J_bar_rect(b_min, b_max, l_min, l_max, model=rho)
    dPhi_dE = flux_photons(J_bar, d_omega, dN_dx, sigmav=sigma_v)

    model_at_FERMI = E_FERMI**2 * interpolate_flux(E_FERMI, E, dPhi_dE)
    A = model_at_FERMI / sigma_v           # modèle par unité de sigmav
    D = E_FERMI_dNdE_FERMI

    ratio = D / A
    i_max = np.argmin(ratio)
    sigmav_max = ratio[i_max]

    print(f"{nom}: sigmav_max = {sigmav_max:.3e} (E = {E_FERMI[i_max]:.3e})")

