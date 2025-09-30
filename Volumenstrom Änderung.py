# -*- coding: utf-8 -*-
"""
Created on Fri Sep  5 11:33:08 2025

@author: fel74862
"""

# Umrechnung Volumenströme und Reynoldszahlen bei Temperaturänderungen ideales Gas 

#Moduls
import CoolProp.CoolProp as Cp


# geometry 
A = 0.125 * 0.125 

Dh_in = 0.08
Dh_out = 0.125

# Fluid Values
fluid =  'Air' # input Fluid as string

pressure = 101325  # static pressure of system in Pa  
temperature_in = 273.15 + 20  # K 
temperature_out = 273.15 + 900  # K

density_in = Cp.PropsSI('D', 'P', pressure, 'T', temperature_in, fluid)

density_out = Cp.PropsSI('D', 'P', pressure, 'T', temperature_out, fluid)
print(density_out)
dynamic_viscosity = Cp.PropsSI('V', 'P', pressure, 'T', temperature_out, fluid)

# input massstream
m_in = 1.8e-3 # massstream kg/s  min
# m_in = 5.4e-3 # massstream kg/s  max

V_out = m_in / density_out

print(f'Volumestream out: {V_out * 3600}')

v = V_out / A 
# print(v)

Re_in = density_out * v *Dh_in / dynamic_viscosity
Re_out = density_out * v *Dh_out / dynamic_viscosity

# print(Re_in)
# print(Re_out)

Reynold_factor = Re_in / Re_out 

# print(Reynold_factor)