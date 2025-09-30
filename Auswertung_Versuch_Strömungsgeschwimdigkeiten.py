# -*- coding: utf-8 -*-
"""
Created on Sat Sep  6 16:54:14 2025

@author: fel74862
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    #"font.serif": ["Computer Modern"],
    "font.size": 12,
})

import CoolProp.CoolProp as Cp

dict_streamdata = {'1.1' : [0.48, 0.55, 0.53, 0.55, 0.54, 0.54, 0.54, 0.51, 0.50],
                   '1.2' : [0.59, 0.62, 0.63, 0.63, 0.63, 0.63, 0.61, 0.62, 0.58],
                   '1.3' : [0.68, 0.68, 0.70, 0.72, 0.72, 0.71, 0.71, 0.69, 0.68],
                   '1.4' : [0.74, 0.79, 0.80, 0.80, 0.79, 0.80, 0.79, 0.77, 0.72],
                   '1.5' : [0.83, 0.85, 0.88, 0.89, 0.89, 0.89, 0.89, 0.89, 0.87],
                   '2.1' : [0.97, 1.03, 1.05, 1.05, 1.02, 1.03, 1.02, 1.02, 1.01],
                   '2.2' : [1.07, 1.16, 1.18, 1.19, 1.19, 1.19, 1.18, 1.15, 1.16],
                   '2.3' : [1.21, 1.29, 1.30, 1.33, 1.33, 1.33, 1.34, 1.29, 1.24],
                   '2.4' : [1.33, 1.42, 1.45, 1.47, 1.49, 1.48, 1.48, 1.43, 1.45],
                   '2.5' : [1.52, 1.53, 1.59, 1.60, 1.61, 1.61, 1.61, 1.59, 1.63],
                   '3.1' : [0.86, 0.92, 0.93, 0.96, 0.96, 0.96, 0.97, 0.91, 0.90],
                   '3.2' : [0.94, 0.99, 1.06, 1.07, 1.09, 1.08, 1.06, 1.05, 1.03],
                   '3.3' : [1.11, 1.21, 1.19, 1.22, 1.21, 1.23, 1.21, 1.18, 1.22],
                   '3.4' : [1.17, 1.27, 1.31, 1.33, 1.34, 1.34, 1.36, 1.33, 1.37],
                   '3.5' : [1.38, 1.39, 1.44, 1.47, 1.45, 1.45, 1.46, 1.44, 1.51],
                   }

df_streamdata = pd.DataFrame(dict_streamdata, index=[-32.5, -22.5, -12.5, -2.5, 0, 2.5, 12.5, 22.5, 32.5])

df_sorted = df_streamdata[df_streamdata.mean().sort_values().index] # sorts the coloumns by speed from low to high
xerr_fixed = 1  # mm
yerr_percent = 3 / 100  # 0.3 %

###############################################################################
#Reynolds
# Fluid Data
fluid = 'Air'
temperature = 273.15 + 20  # K 
pressure = 101250  # Pa

density = Cp.PropsSI('D', 'P', pressure, 'T', temperature, fluid) 
dyn_viscosity = Cp.PropsSI('V', 'P', pressure, 'T', temperature, fluid) 

print(density)
print(dyn_viscosity)

# pipe geometry
Dh_pipe = 0.085  # m
A_pipe = (np.pi * Dh_pipe ** 2) /4

Dh_pipe2 = 0.035
A_pipe2 = (np.pi * Dh_pipe2 ** 2) /4

# diffusor geometrie
Dh_diff = 0.125  # m 
A_diff = Dh_diff**2

# compute Reynold

# Dictionary für Ergebnisse
results = {}
for col in df_sorted.columns:
    mean_val = df_sorted[col].mean()
    V = A_pipe * mean_val
    mean_diff = V/A_diff
    mean_pipe2 = V/A_pipe2
    
    Re = (density * mean_val * Dh_pipe) / dyn_viscosity
    Re2 = (density * mean_pipe2 * Dh_pipe2) / dyn_viscosity
    Re_diff = (density * mean_diff * Dh_diff) / dyn_viscosity
    faktor = Re_diff/Re2
    
    results[col] = {"mean speed": mean_val, "Re": Re, 'Re_diff' : Re_diff, 'faktor' : faktor}

# In DataFrame umwandeln
df_results = pd.DataFrame(results).T

print(df_results)
###############################################################################

plt.figure(figsize=(6,4.5))

colors = colors = [
    '#D3D3D3',  # hellgrau
    '#B8B8B8',
    '#9D9D9D',
    '#828282',
    '#676767',
    '#4C4C4C',
    '#3166B0',
    '#2B5CA3',
    '#255496',
    '#1E4A89',
    '#18407C',
    '#12366F',
    '#0B2C62',
    '#062155',
    '#001A4D'   # dunkles Blau
]
i = 0
for col in df_sorted.columns:
    y = df_sorted[col]
    x = df_sorted.index
    yerr = y.abs() * yerr_percent
    xerr = np.full_like(x, xerr_fixed)
    re_value = df_results.loc[col, 'Re']
    plt.errorbar(x, y, yerr=yerr, xerr=xerr,
                 fmt='o',
                 label=f'Re = {re_value:.0f}',
                 capsize=3,
                 color=colors[i])
    i = i+1 

plt.xlabel(r'Abstand zu Rohrachse/mm', fontsize = 12)
plt.ylabel(r'Strömungsgeschwindigkeit/(m/s)', fontsize = 12)
plt.title(r'Strömungsgeschwindigkeiten Messtrecke', fontsize = 12)
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
plt.grid(True)
plt.savefig(r'S:\23502\6\640_hst\645_wks\01_Team\F_Hehemann\04_FLUWS\Teststand\Programme\Abbildungen_Py_Scripts\StrGeschwMessstrecke.pdf', bbox_inches='tight')
plt.show()

###############################################################################

