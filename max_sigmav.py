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
# E_grid : la grille d'énergie utilisée dans flux_photons
# E_FERMI, E_FERMI_dNdE_FERMI : les points de Fermi

for nom, rho in profils.items():
    J_bar = J_bar_rect(b_min, b_max, l_min, l_max, model=rho)
    dPhi_dE = flux_photons(J_bar, d_omega, dN_dx)

    # modèle évalué aux énergies de Fermi (interpolation log-log)
    dPhi_dE_at_FERMI = interpolate_flux(E_FERMI, E, dPhi_dE)

    restriction = E_FERMI**2 * dPhi_dE_at_FERMI
    gap = E_FERMI_dNdE_FERMI - restriction   # écart point par point
    f = lambda sigmav: (E_FERMI_dNdE_FERMI - E_FERMI**2 * interpolate_flux(E_FERMI, E, flux_photons(J_bar, d_omega, dN_dx, sigmav=sigmav)))
    sigmax = np.min(f)

    

    