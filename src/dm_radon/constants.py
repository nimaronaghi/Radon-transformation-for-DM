"""Physical constants and unit conversions (CODATA 2018 / IAU values).

Internal conventions: speeds in km/s, masses in GeV/c^2, recoil energies in
keV, cross sections in cm^2, densities in GeV/cm^3 and rates per tonne-year.
"""

SPEED_OF_LIGHT_KM_S = 299792.458
ATOMIC_MASS_UNIT_GEV = 0.93149410242
PROTON_MASS_GEV = 0.93827208816
HBAR_C_GEV_FM = 0.1973269804

GEV_IN_KG = 1.78266192e-27          # 1 GeV/c^2 in kg
KEV_IN_J = 1.602176634e-16
SECONDS_PER_DAY = 86400.0
DAYS_PER_JULIAN_YEAR = 365.25
KG_PER_TONNE = 1000.0

# Spin-independent rates in events / (tonne yr keV [sr]) are
#   dR/dE       = RATE_UNIT * (rho/m_chi) * sigma_p * A^2 F^2 * eta   / (2    mu_p^2)
#   d2R/dE dOm  = RATE_UNIT * (rho/m_chi) * sigma_p * A^2 F^2 * f_hat / (4 pi mu_p^2)
# with rho/m_chi in cm^-3, sigma_p in cm^2, eta and f_hat in s/km and mu_p in GeV.
# The factor collects cm -> m, km -> m, GeV -> kg, s -> yr and J -> keV.
RATE_UNIT_TONNE_YEAR_KEV = (
    1e6 * 1e-4 * 1e-3                                    # cm^-3, cm^2, s/km -> SI
    / GEV_IN_KG**2                                       # 1/mu^2 in kg^-2
    * KEV_IN_J                                           # per J -> per keV
    * SECONDS_PER_DAY * DAYS_PER_JULIAN_YEAR             # per s -> per yr
    * KG_PER_TONNE                                       # per kg -> per tonne
)
