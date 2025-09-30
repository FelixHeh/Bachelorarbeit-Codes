#!/usr/bin/env python
# coding: utf-8
"""

"""

import numpy as np

from CoolProp.CoolProp import PropsSI
from CoolProp.HumidAirProp import HAPropsSI  # Humid Air


def air_density(T,
                #p=101325,
                p=98000,  # Pa at 278 m asl
                model='PropsSI'
                ):
    """
    T: Temperature in K (float or np.array)
    """
    
    T = np.atleast_1d(T)
    
    if model == 'PropsSI':
        if np.isnan(T).all():  # PropsSI() gives ValueError for all-nan arrays
            rho = np.full(len(T), np.nan)
        else:
            rho = PropsSI('Dmass', 'T', T, 'P', p, 'air')
            rho[np.isinf(rho)] = np.nan  # nans in input to PropsSI seem to create inf in output

    elif model == 'HAPropsSI':
        raise NotImplementedError

    elif model == 'ideal gas':
        M = 0.0289652  # kg/mol
        R = 8.3144626  # J/(mol K)
        rho = p * M / (R * T)
    
    #elif model == 'Van-der-Waals-Gas':
        
    
    else:
        assert False


    return rho


def air_cp(T,
           #p=101325,
           p=98000,  # Pa at 278 m asl
           model='PropsSI'
           ):
    """
    T: Temperature in K (float or np.array)
    """
    
    T = np.atleast_1d(T)
    
    #assert T >= 273.15, 'air_cp() - Temperature in Kelvin?'
    assert (T >= 273.15).all(), f'air_cp() - Temperature in Kelvin ({T.min()})?'
    
    if model == 'PropsSI':
        if np.isnan(T).all():  # PropsSI() gives ValueError for all-nan arrays
            cp = np.full(len(T), np.nan)
        else:
            cp = PropsSI('Cpmass', 'T', T, 'P', p, 'air')
            cp[np.isinf(cp)] = np.nan  # nans in input to PropsSI seem to create inf in output

    elif model == 'HAPropsSI':
        raise NotImplementedError

    elif model == 'ideal gas':
        kb = 1.380649e-23  # J/K
        N = 2.079e25  # from Wolfram alpha: 'number of molecules in 1kg air'
        cp = np.full(len(T), 5/2 * kb * N)  # kJ/kgK

    else:
        assert False
        

    return cp




def air_Enthalpy_diff(T1, T2,
                      p=98000,  # Pa at ~278 m asl
                      model='PropsSI',
                      unit='K',):
    """
    Returns the specific enthalpy difference (in J/kg) of air between T1 and T2.
    
    Parameters
    ----------
    T1 : float or array
        Initial temperature in K.
    T2 : float or array
        Final temperature in K.
    p : float
        Pressure in Pa (default 98,000 Pa ~ 278 m asl).
    model : str
        Which model to use: 'PropsSI' or 'ideal gas'.
    unit: str
        K: Kelvin, C: Celsius
    
    Returns
    -------
    float
        Enthalpy difference in J/kg (H(T2) - H(T1)).
    """
    T1 = np.atleast_1d(T1)
    T2= np.atleast_1d(T2)
    
    if not (len(T1) == 1 or len(T2) == 1):
        assert len(T1) == len(T2)
    
    T1_clean = np.array(T1)[~np.isnan(np.array(T1))]
    T2_clean = np.array(T1)[~np.isnan(np.array(T1))]

    if unit == 'K':
        assert (T1_clean >= 273.15).all(), f'air_Enthalpy_diff() - Temperature in Kelvin ({np.array(T1).min()})?'
        assert (T2_clean  >= 273.15).all(), f'air_Enthalpy_diff() - Temperature in Kelvin ({np.array(T2).min()})?'
    
    elif unit == 'C':
        assert (T1_clean >= 0.).all(), f'air_Enthalpy_diff() - Temperature in Celsius ({np.array(T1).min()})?'
        assert (T2_clean  >= 0.).all(), f'air_Enthalpy_diff() - Temperature in Celsius ({np.array(T2).min()})?'
        T1 = np.array(T1).copy() + 273.15  # make sure there is no messing with arrays/dfs outside of this function scope...
        T2 = np.array(T2).copy() + 273.15
    else:
        raise ValueError("unit needs to be 'K' or 'C'")

    # Directly use CoolProp enthalpy (mass basis)
    if model == 'PropsSI':
        if (np.isnan(T1)).all() or (np.isnan(T2)).all():  # PropsSI() gives ValueError for all-nan arrays
            return np.full(max(len(T1), len(T2)), np.nan)
        else:
            h1 = PropsSI('Hmass', 'T', T1, 'P', p, 'air')
            h2 = PropsSI('Hmass', 'T', T2, 'P', p, 'air')
            h1[np.isinf(h1)] = np.nan  # nans in input to PropsSI seem to create inf in output
            h2[np.isinf(h2)] = np.nan
            return h2 - h1

    elif model == 'HAPropsSI':
        raise NotImplementedError("HAPropsSI model not yet implemented.")

    elif model == 'ideal gas':
        cp_ideal = air_cp(model='ideal gas')
        return cp_ideal * (T2 - T1)

    else:
        # Unknown model
        raise AssertionError(f"Unknown model: {model}")





"""


if mat == 'air_h':
    assert RH is not None
    assert 0 <= RH
    assert RH <= 1
    k = HAPropsSI('k', 'T', T, 'P', p, 'RH', RH)  # Mixture thermal conductivity (W/m/K)
    Vha = HAPropsSI('Vha', 'T', T, 'P', p, 'RH', RH)  # Mixture volume per unit humid air (m^3/kg humid air)
    rho = 1/Vha
    cp = HAPropsSI('cp_ha', 'T', T, 'P', p, 'RH', RH)  # Mixture specific heat per unit humid air (J/kg humid air/K)
    
    mu = HAPropsSI('mu', 'T', T, 'P', p, 'RH', RH)  # Mixture viscosity (dynamic) (Pa-s)
    
    beta = PropsSI('isobaric_expansion_coefficient', 'T', T, 'P', p, 'Air')  # beta seems not to be implemented in HAPropsSI... is this a problem?

elif mat == 'air':
    k = PropsSI('conductivity', 'T', T, 'P', p, 'air')
    rho = PropsSI('Dmass', 'T', T, 'P', p, 'air')
    cp = PropsSI('Cpmass', 'T', T, 'P', p, 'air')
    
    mu = PropsSI('viscosity', 'T', T, 'P', p, 'air')  # Mixture viscosity (dynamic) (Pa-s)
    
    beta = PropsSI('isobaric_expansion_coefficient', 'T', T, 'P', p, 'Air')

"""


