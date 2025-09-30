# -*- coding: utf-8 -*-
"""
Created on Mon Mar 10 13:02:10 2025

@author: Felix_Hehemann
"""
# moduls
import pandas as pd
import matplotlib.pyplot as plt
plt.rcParams.update({
    "text.usetex": True,
    "font.family": "serif",
    #"font.serif": ["Computer Modern"],
    "font.size": 12,
})

import Fluid_Formulars as FF
import CoolProp.CoolProp as CP 

# VVV Fluid Values VVV


fluid = 'Air' # Fluid input for CoolProp
pressure = 1.01325e5 # Pascal
temperatures = [i+273.15 for i in range(0, 1001, 50)] # Kelvin  
fluid_values = {}

for i in range(len(temperatures)):
    temperature_i = temperatures[i]
    # print(temperatues[i])
    density = CP.PropsSI('D','T', temperature_i,'P', pressure, fluid)
    cp = CP.PropsSI('C','T', temperature_i,'P', pressure, fluid)
    dyn_viscosity =  CP.PropsSI('V','T', temperature_i,'P', pressure, fluid)
    fluid_values.update({temperature_i : [density, cp, dyn_viscosity]})
    
print(fluid_values)
df_fluid_values = pd.DataFrame.from_dict(fluid_values,
                                         orient='index',  # "take keys as index"
                                         columns=['density (kg/m³)', 
                                                  'cp (kJ/kg*K)',
                                                  'dyn. viscosity (Pa*s)']
                                         )

df_fluid_values.index.name = 'temperature (°C)'  # "name index as temperature (°C)"


#VVV Utility Values VVV

# volumestream in m³/h
V_air = [i for i in range(10, 110, 10)]

# constant air temperature from min to max
T_air = [i for i in range(300, 950, 50)]

# number of channels in the storage (geschätzt 27x27 pro Stein a 5x5 Steine)
n = 27*27*5*5
print(n)
# hydraulic diameter in m 
Dh = 0.0017 

# length in m
L = 1

# stone sections
n_stonesections = 4 

# area which the stream is penetrating in m²
A = 0.0017*0.0017*n

# fluid velocity in m/s
velocity = [round(i/(A*3600), 2) for i in V_air]
# for i in V_air:
    # vel_i = round(i/ (A * 3600), 2)
    # velocity.append(vel_i)
print(velocity)

# VVV Calculation of stream parameters VVV 
# Mean values and parameters in temperature range 300°C to 900°C            

# Mean density 
roh_mean = df_fluid_values['density (kg/m³)'].mean() 

# Mean of dynamic viscosity
visc_dyn_mean = df_fluid_values['dyn. viscosity (Pa*s)'].mean()

# Mean of kinematic viscosity
visc_kin_mean = visc_dyn_mean / roh_mean

# Reynolds number for mean values
reynold_mean = [round(FF.reynolds_number(i, Dh, visc_kin_mean), 2) for i in velocity]
# print(reynold_mean)
# friction factor for mean values and laminar flow

fD_mean = [64 / Re if Re != 0 else float('inf') for Re in reynold_mean]
print(f'This is fD_mean {fD_mean}')    
# DataFrame with relevant parameters for the volumestream of the fluid
df_parameters_mean = pd.DataFrame({
    'volumestream': V_air,
    'velocity': velocity,
    'reynold': reynold_mean,
    'friction': fD_mean
    })

print(df_parameters_mean)      

# VVV Values and parameters for specific temperatures VVV
temp_lst = [300 + 273.15, 900 + 273.15]  # Temperatures for calculating the pressure drop

# Dictionary to store DataFrames for each temperature
df_parameters_dict = {}

for temp in temp_lst:
    # Extract density and dynamic viscosity
    rho_spec = df_fluid_values.loc[temp, 'density (kg/m³)']
    visc_dyn_spec = df_fluid_values.loc[temp, 'dyn. viscosity (Pa*s)']
    
    # Compute kinematic viscosity
    visc_kin_spec = visc_dyn_spec / rho_spec

    # Compute Reynolds numbers
    reynold_spec = [round(FF.reynolds_number(i, Dh, visc_kin_spec), 2) for i in velocity]
    
    # Compute friction factor
    fD_spec = [64 / Re if Re != 0 else float('inf') for Re in reynold_spec]
    
    #Compute zeta values
    zeta = FF.Zeta_Formstein(Dh)
    print(f'this is {zeta}')
    
    
    # Create DataFrame for parameters
    df_parameters = pd.DataFrame({
        'volumestream': V_air,
        'velocity': velocity,
        'reynold': reynold_spec,
        'friction': fD_spec
    })
    
    # Calculate pressure drop using Darcy-Weisbach
    df_parameters[f'pres_drop_{temp}'] = FF.p_drop_WD(df_parameters['friction'], 
                                                   L, 
                                                   rho_spec, 
                                                   df_parameters['velocity'], 
                                                   Dh) + n_stonesections * FF.p_drop_zeta(zeta,
                                                                                          rho_spec, 
                                                                                          df_parameters['velocity'])

    # Store DataFrame in dictionary
    df_parameters_dict[temp] = df_parameters
    
    # Print results for each temperature
    print(f'\nResults for {temp}°C:\n{df_parameters}')

# VVV Calculation of pressuredrop (Hagen-Poiseuille for rectangle) VVV
df_parameters_mean['pres_drop_mean'] = FF.p_drop_WD(df_parameters_mean['friction'],
                                                 L, 
                                                 roh_mean, 
                                                 df_parameters['velocity'], 
                                                 Dh) + n_stonesections * FF.p_drop_zeta(zeta,
                                                                                        roh_mean,
                                                                                        df_parameters['velocity'])

# VVV Results VVV
print(f'Folgende Werte ergeben sich bei einer mittleren Dichte von {roh_mean}:\n{df_parameters_mean}')

# Plot results
plt.figure(figsize=(6, 4.5))


# Plot mean values
plt.scatter(df_parameters_mean['volumestream'], df_parameters_mean['pres_drop_mean'], 
            label='Druckverlust bei Mittelwerten', color='navy')
plt.plot(df_parameters_mean['volumestream'], df_parameters_mean['pres_drop_mean'],
         linestyle='-', color="blue", alpha=0.7)

# Diagramm output and design

# Define colors for different temperatures
colors = ['skyblue', 'steelblue', 'slategrey']

# Plot temperature-specific values dynamically
for idx, temp in enumerate(temp_lst):
    color = colors[idx % len(colors)]  # Ensure enough colors
    df = df_parameters_dict[temp]
    
    plt.scatter(df['volumestream'], df[f'pres_drop_{temp}'],
                label=f'Druckverlust bei {round(temp-273.15)} °C', color=color)
    plt.plot(df['volumestream'], df[f'pres_drop_{temp}'],
             linestyle='-', color=color, alpha=0.7)

plt.ylim(0, 300)
plt.xlabel(r"Volumenstrom/(m³/h)")
plt.ylabel(r"Druckverlust/Pa")
plt.xlim(0, V_air[-1]+10)
plt.ylim(0, 300)
plt.xticks(range(0, V_air[-1]+10, 10))
plt.yticks(range(0, 300, 25))
plt.vlines(21.54, 0, 300, color = 'grey')
plt.vlines(64.62, 0, 300, color = 'grey')
plt.annotate(r'V_{t-min}', (18, 200), rotation = 90)
plt.annotate(r'V_{t-max}', (61, 200), rotation = 90)
plt.grid(True)
plt.legend()
plt.savefig(r'S:\23502\6\640_hst\645_wks\01_Team\F_Hehemann\04_FLUWS\Teststand\Programme\Abbildungen_Py_Scripts\PressureDrop.pdf')
plt.show()

