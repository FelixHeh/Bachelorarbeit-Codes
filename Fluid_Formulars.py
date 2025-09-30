# -*- coding: utf-8 -*-
"""
Created on Thu Mar 13 11:16:15 2025

@author: Felix_Hehemann
"""

#functions

#reynolds number
def reynolds_number(velocity, dH, visc_kin):
    '''
    Reynolds-Number
    
    Computes the Reynolds number of a streaming fluid with a specific velocity,\n
    in a specific geometry

    Parameters
    ----------
    velocity : int/ float/ array like
        Velocity of the fluid in m/s.
        
    Dh : int/ float/ array like
        Hydraulic Diameter of the geometry in m\n 
        It is calculated by 4*A/U with:\n
        A = Area the Fluid is penetrating
        U = The perimeter of the geometric structure.
    
    visc_kin : int/ float/ array like
        kinematic viscosity.

    Returns
    -------
    re : int/ float/ array like
        Reynolds-number.

    '''
    re = velocity * dH / visc_kin
    return re

#pressure drop after Hagen-Poiseuille
def p_drop_HP(visc_dyn, L, velocity, Dh):
    '''
    Pressuredrop after Hagen-Poiseuille:
        
    Calculates the pressuredrop inside a fluid while passing a thin geometric\n
    structure under laminar flow conditions.
   
    Parameters
    ----------
    visc_dyn : int/ float/ array like 
        Dynamic Viscosity of a fluid in Pa/s.
        
    L : int/ float/ array like
        Length of the geometric structure in m.
        
    velocity : int/float/array like
       Velocity of the fluid in m/s.
       
    Dh : Hydraulic Diameter 
        Hydraulic Diameter of the geometry in m\n 
        It is calculated by 4*A/U with:\n
        A = Area the Fluid is penetrating
        U = The perimeter of the geometric structure.

    Returns
    -------
    p_drop_HP : int/ float/ array like
        Pressure Drop in Pa.

    '''
    p_drop_HP = (32 * visc_dyn * L * velocity) / Dh**2
    return p_drop_HP

# pressuredrop
def p_drop_WD(fD, L, roh, velocity, Dh):
    '''
    Pressuredrop after Darcy-Weisbach
    
    Computes the pressuredrop inside a fluid streaming through a long 
    geometric structure\n
    

    Parameters
    ----------
    fD : int/float/arry like 
        The friction factor is calculated in different ways for different types\n
        of streams. For a laminar flow you can use fD = 64/Re
        
   L : int/float/array like
       Length of the geometric structure in m.
        
    roh : int7float/array like
        Density of a given fluid in kg/m³.
        
    velocity : int/float/array like
       Velocity of the fluid in m/s.
        
   Dh : 
   Hydraulic Diameter of the geometry in m\n 
   It is calculated by 4*A/U with:\n
   A = Area the Fluid is penetrating
   U = The perimeter of the geometric structure.

    Returns
    -------
    p_drop_WD : int/float/array like 
        pressure Drop by streaming through a given geometry in Pa.

    '''
    p_drop_WD = fD * L * (roh/2) * (velocity**2) / Dh
    return p_drop_WD

def p_drop_zeta(zeta, roh, velocity):
    '''

    Parameters
    ----------
    zeta : list
    list of pressure drop coefficants.
    roh : TYPE
        DESCRIPTION.
    velocity : TYPE
        DESCRIPTION.

    Returns
    -------
    None.

    '''
    p_drop = zeta * (roh/2) * velocity**2    
    return p_drop
    
def Zeta_Formstein(Dh):
    '''
    
    Parameters
    ----------
    Dh : int/float/array like 
    Hydraulic Diameter of the geometry in m\n 
    It is calculated by 4*A/U with:\n
    A = Area the Fluid is penetrating
    U = The perimeter of the geometric structure.

    Returns
    -------
    zeta : int/float/array like
    Pressure drop coefficiant of Formsteine.

    '''
    zeta = 1.25 * 10**(-4) * Dh**(-2.07)
    return zeta

    