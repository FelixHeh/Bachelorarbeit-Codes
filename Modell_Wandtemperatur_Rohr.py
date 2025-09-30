# -*- coding: utf-8 -*-
"""
Spyder-Editor

Dies ist eine temporäre Skriptdatei.
"""
import matplotlib.pyplot as plt
plt.rc('text', usetex=True)  # Enable LaTeX rendering for text
plt.rc('font', family='serif')  # Use serif font
plt.rc('axes',labelsize=11)
plt.rc('xtick', labelsize=11)
plt.rc('ytick', labelsize=11)
 
import CoolProp.CoolProp as CP
import numpy as np
from scipy.optimize import fsolve, curve_fit
import air_properties as a_p
import pandas as pd

# Functions

## Grashof
def grashof (L, g, beta, Tw, Tamb, rho, dyn_viskosität): 
        b = beta  # isobar coefficient of expansion [1/K]   
        v = dyn_viskosität/rho  # calculation of kinematic viscosity
        
        Gr = g * L**3 * b * (Tw-Tamb)/v**2 
        return Gr 

## Prandtl        
def prandtl (dyn_viskosität, rho, a):
    v =  v = dyn_viskosität/rho  # calculation of kinematic viscosity
    Pr = v/a 
    return Pr
     
## Rayleigh 
def rayleigh (Gr, Pr):
    Ra = Gr * Pr 
    return Ra

## Nusselt ChurchillChu - horizontal round cylinder, free convection 
def NuR_Chur_Chu (Gr, Pr):
    Ra = rayleigh(Gr, Pr)  # calculates rayleigh number 
    
    Nu = (0.60 + (0.387*Ra**(1/6))/((1+(0.559/Pr)**(9/16))**(8/27)))**2 
    return Nu


# Initial Values 
## Heat-Transfer-Fluid Values
fluid = 'Air'
pressure = 98000  # Pa at Freiburg  
T_in =  300  + 273.15 # K
lst_T_init=[T_in]
lst_T_init_degreecelsius = [T_in- 273.15]
T_amb = 293.15  # K
m_init = 0.0054  # kg/s 
L_pipe = 8  #  m - length of pipe
L_knot = 1  # m  length of pipe section for one knot

 ## geometrie of round pipe
d_o = 90 * 10**-3  # outer diameter  
d_i = 85 * 10**-3  # inner diameter

A_knot_o = np.pi * d_o * L_knot # surface 

### calculation for characteristic length 
L_ch = d_o * np.pi / 2 
print(f'your characteristic length is {L_ch}') 

## material properties
epsi_st = 0.69   #0.69  emissiongrade - VDI-Heatatlas p.1188 inconel gewalzt

## constants  
sig_b = 5.67 * 10**-8  # Boltzmann-Constant 
g = 9.81  # gravity-constant

# Initial Walltemperature
TW_init = (T_in + T_amb)/2  # K Schätzwert 
lst_T_w = [TW_init]
lst_T_W_degreecelsius = [TW_init - 273.15]

# Maximum Values for Lab infrastructure
T_max_out = 873.15
T_max_surf = 323.15  

# list for Enthalpie loss
dict_H_lossW = {}

for i in range(0, L_pipe + 1): 
    T_init = lst_T_init[i]  # initial Fluuid temperature
    T_w = lst_T_w[i]  #initial Wall Temperature
    
    ### Initial Enthalpie
    H_in = m_init * CP.PropsSI('H','P',pressure, 'T', T_init , fluid)  
    #print(H_in)

    ### calculation of initial fluid values as MEAN VALUES with using CoolProp
    cp_m_o = CP.PropsSI('C', 'T', (T_w+T_amb)/2, 'P', pressure, fluid)  # [W/m² K] 

    beta_m_o = CP.PropsSI('isobaric_expansion_coefficient', 'T', (T_w+T_amb)/2, 'P', pressure, fluid)  # [1/K] outside
    beta_m_i = CP.PropsSI('isobaric_expansion_coefficient', 'T', (T_init+T_w)/2, 'P', pressure, fluid)  # [1/K] inside

    rho_m_o = CP.PropsSI('D', 'T', (T_w+T_amb)/2, 'P', pressure, fluid)  # density outside [kg/m³]
    rho_m_i = CP.PropsSI('D', 'T', (T_init+T_w)/2, 'P', pressure, fluid)  # density inside [kg/m³]

    dyn_visc_o = CP.PropsSI('VISCOSITY', 'T', (T_w + T_amb)/2, 'P', pressure, fluid)  # dynamic viscosity outside
    dyn_visc_i = CP.PropsSI('VISCOSITY', 'T',  (T_init + T_w)/2 , 'P', pressure, fluid)  # dynamic viscosity inside 

    Lambda_m_o = CP.PropsSI('CONDUCTIVITY', 'T', (T_w + T_amb)/2, 'P', pressure, fluid)  # heat conductivity outside[W/m K]
    Lambda_m_i = CP.PropsSI('CONDUCTIVITY', 'T', (T_init + T_w)/2, 'P', pressure, fluid)  # heat conductivity inside [W/m K]

    a_a_m_o = Lambda_m_o / (rho_m_o * cp_m_o)  # thermalconduction [m²/s]

    #kin_visc_m_o = dyn_visc_o / rho_m_o  # kinematic viscosity outside
    #kin_visc_m_i = dyn_visc_i / rho_m_i  # kinematic viscosity inside

    # modell calculations

    ## Streamparameters
    Nu_i = 3.66  # Nusselt - inside pipe
    Pr_o = prandtl(dyn_visc_o, rho_m_o, a_a_m_o) 
    Gr_o = grashof(L_ch, g, beta_m_o, T_w, T_amb, rho_m_o, dyn_visc_o) # Grashof - outside pipe
    Nu_o = NuR_Chur_Chu(Gr_o, Pr_o)  # Nusselt - outside pipe

    ## Heattransfercoefficient 
    alpha_i = Nu_i * Lambda_m_i / d_o #### ATTENTION - OUTER DIAMETER (OD) ONLY UNSED WHEN DIFF OF OD to ID is very small
    alpha_o =  Nu_o * Lambda_m_o / L_ch

    #print(f'Wärmeübertragungskoeffizient alpha_i: {alpha_i}')
    #print(f'Wärmeübertragungskoeffizient alpha_o: {alpha_o}')

    ## Define the function to find the root
    def f_TW(TW):
        return(-alpha_i - alpha_o) * TW - epsi_st * sig_b * TW **4 + T_init * alpha_i + epsi_st \
            * sig_b * T_amb**4 + alpha_o * T_amb

    
    ### Search for multiple zeroings
    lst_roots = []
    initial_guesses = np.linspace(0, T_init, num=10)  # 10 Startwerte gleichmäßig verteilt

    for guess in initial_guesses:
        root = fsolve(f_TW, guess)
        if root not in lst_roots:  # nur eindeutige Wurzeln speichern
            lst_roots.append(root[0])

    #### Ausgabe der gefundenen Nullstellen
    print("Gefundene Nullstellen:")
    for r in lst_roots:
       print(f'T_W = {r:.2f} K')
        
    # initialise new inputs for next calculation
    T_w_new = lst_roots[0] # take found zeroing as new walltemperature
    lst_T_w.append(T_w_new)
    lst_T_W_degreecelsius.append(T_w_new -273.15)
    
    ## new air parameters using air_properties modul by Moritz Bitterling 
    cp_new_o = CP.PropsSI('C', 'T', (lst_T_w[i+1] + T_amb)/2, 'P', pressure, fluid)  # [W/m² K] 

    beta_new_o = CP.PropsSI('isobaric_expansion_coefficient', 'T', (lst_T_w[i+1] + T_amb)/2, 'P', pressure, fluid)  # [1/K] 
    beta_new_i = CP.PropsSI('isobaric_expansion_coefficient', 'T', (T_init + lst_T_w[i+1])/2, 'P', pressure, fluid)  # [1/K] 

    rho_new_o = a_p.air_density((lst_T_w[i] + T_amb)/2) # density outside mean 
    rho_new_i = a_p.air_density((T_init + lst_T_w[i])/2) # density inside mean

    dyn_visc_new_o = CP.PropsSI('VISCOSITY', 'T', (lst_T_w[i+1] + T_amb)/2, 'P', pressure, fluid)  # dynamic viscosity  

    Lambda_new_o = CP.PropsSI('CONDUCTIVITY', 'T', (lst_T_w[i+1] + T_amb)/2, 'P', pressure, fluid)  # [W/m K]
    Lambda_new_i = CP.PropsSI('CONDUCTIVITY', 'T', (T_init + lst_T_w[i+1])/2, 'P', pressure, fluid)  # [W/m K]

    a_a_new_o = Lambda_new_o / (rho_new_o * cp_new_o)  # thermalconduction [m²/s]
    #kin_visc_new = dyn_visc_new_o / rho_new_o  # kinematic

    ## new stream parameters 
    Pr_o_new = prandtl(dyn_visc_new_o , rho_new_o , a_a_new_o)  # Prandtl - outside pipe 
    Gr_o_new = grashof(L_ch, g, beta_new_o , lst_T_w[i+1] , T_amb, rho_new_o, dyn_visc_new_o) # Grashof - outside pipe
    Nu_o_new = NuR_Chur_Chu(Gr_o_new, Pr_o_new)  # Nusselt - outside pipe

    ## Heat Transfer coefficient 
    alpha_i = Nu_i * Lambda_new_i / d_o
    alpha_o_new =  Nu_o * Lambda_new_o / L_ch  # new Heattransfercoefficient for outside pipe 


    ## Enthalpieloss over wall - calulation on knot 1 using enthalpie stream   
    H_lossW = alpha_o_new  * A_knot_o * (lst_T_w[i+1] - T_amb) + epsi_st * sig_b * A_knot_o * (lst_T_w[i+1]**4-T_amb**4)    # J/s (W)   
    H_loss_i = alpha_i * A_knot_o * (T_init - lst_T_w[i+1])
    
    dict_H_lossW.update({i:(H_lossW, H_loss_i)})
    df_H_loss = pd.DataFrame (dict_H_lossW, ['wall loss', 'inner loss'])
   
    #lst_H_lossW.append(H_lossW)
    ### New Enthalpie
    H_knot_new = H_in - H_lossW  

    ### new initial Temperature 
    T_init_new = CP.PropsSI('T', 'H', H_knot_new/m_init , 'P', pressure, fluid)
   
    lst_T_init.append(T_init_new)  # add new initial Temperature in lst_t_init
    lst_T_init_degreecelsius.append(T_init_new - 273.15)

#Output and display of results

## DataFrame df_H_loss- for comparing Enthalpielosses inside and outside
df_H_loss = pd.DataFrame(dict_H_lossW, ['wall loss', 'inner loss'],[i for i in range(0, L_pipe+1)])
print(df_H_loss)


fig, ax = plt.subplots()

plt.rcParams.update({
    "text.usetex": True,           # LaTeX-Rendering aktivieren
    "font.family": "serif",        # Serifenschrift verwenden
    "font.size": 11,               # Schriftgröße anpassen (z.B. 10pt)
    "axes.labelsize": 10,
    "legend.fontsize": 10,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
})

#plt.scatter(range(0, L_pipe + 1), lst_T_init[0:L_pipe + 1], label=r'$T_{\mathrm{innen}}$', c = 'navy')
#plt.scatter(range(0, L_pipe + 1), lst_T_w[0:L_pipe + 1], label=r'$T_{\mathrm{Wand}}$', c = 'steelblue')

plt.scatter(range(0, L_pipe + 1), lst_T_init_degreecelsius[0:L_pipe + 1], label=r'$T_{\mathrm{innen}}$', c = 'navy')
plt.scatter(range(0, L_pipe + 1), lst_T_W_degreecelsius[0:L_pipe + 1], label=r'$T_{\mathrm{Wand}}$', c = 'steelblue')
plt.plot(range(0, L_pipe +1), [(T_amb -273.15) for i in range(0, L_pipe +1)], label= 'Umgebungstemperatur', c = 'silver')

plt.grid()
plt.ylim(0, 1000) 
plt.xlim(0, L_pipe)
plt.legend()
plt.xlabel(r'Rohrlänge/m', fontsize=11)
plt.ylabel(r'Temperatur/$\mathrm{^\circ C}$', fontsize=11)
#plt.axhline(20, c='silver')  # Umgebungstemperatur
plt.axhline(T_max_out -273.15, c='darkslategrey')      # max Schornsteintemperatur  
plt.axhline(T_max_surf -273.15, c='darkcyan')

#Beschriftung
ax.text(5.8, T_max_out -273.15 + 20 , r'$T_\textrm{max, Schornstein}$', fontsize=11, color='black')
ax.text(5.8, T_max_surf -273.15 + 20 , r'$T_\textrm{max, Oberfläche}$', fontsize=11, color='black')

plt.savefig(f'Rohrwandmodell_ohne_{round(T_in)}.pdf', bbox_inches='tight')
plt.show()
