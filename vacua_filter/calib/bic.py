"""The statistic S = -Delta BIC against flat LambdaCDM, with the parameter-count rule of the register.

Rule: k counts every parameter that is FITTED to the data combination, and every parameter fixed to
a value that was itself IMPORTED FROM cosmological data. A value derived from the geometry, or fixed
by convention, is not counted. The rule exists because a count that rewards importing a fitted
number is not admissible: the recorded model M0 (Omega_Lambda frozen at a Planck value) fits worse
than LambdaCDM and would still win on BIC if its imported constant were free of charge.
"""
import math

N_DATA = {"bao": 13, "sn": 1580, "cmb": 3}
COUNTED = {"fitted", "imported_from_data"}
NOT_COUNTED = {"derived_from_geometry", "fixed_by_convention"}

# flat LambdaCDM on this combination: Omega_m, h, omega_b fitted; the SN offset is profiled (fitted)
LCDM_PARAMETERS = {"Om": "fitted", "h": "fitted", "wb": "fitted", "sn_offset": "fitted"}


def n_data(blocks=N_DATA):
    return sum(blocks.values())


def count(parameters):
    """parameters: {name: status}. Unknown statuses are refused (no silent default)."""
    for name, status in parameters.items():
        if status not in COUNTED | NOT_COUNTED:
            raise ValueError(f"parameter {name!r}: unknown status {status!r}")
    return sum(1 for s in parameters.values() if s in COUNTED)


def delta_bic(chi2_candidate, chi2_lcdm, parameters, lcdm_parameters=LCDM_PARAMETERS, n=None):
    n = n_data() if n is None else n
    return (chi2_candidate - chi2_lcdm) + (count(parameters) - count(lcdm_parameters)) * math.log(n)


def score(chi2_candidate, chi2_lcdm, parameters, lcdm_parameters=LCDM_PARAMETERS, n=None):
    return -delta_bic(chi2_candidate, chi2_lcdm, parameters, lcdm_parameters, n)
