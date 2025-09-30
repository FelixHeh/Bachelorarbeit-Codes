# -*- coding: utf-8 -*-
"""
Created on Thu Sep  4 18:42:02 2025

@author: flifl
"""

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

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
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt

# Beispiel Testrun
test_id = '1.3'
u_data = df_streamdata[test_id].values
# Radiuswerte (Index des DataFrames), inkl. negativer Werte
r_data = df_streamdata.index.values

# Rohrradius (maximaler absoluter Radius)
R_estimate = np.max(np.abs(r_data))

# Modellfunktion: symmetrisch, nur mit Betrag von r
def turbulent_profile(r, umax, n):
    return umax * (1 - np.abs(r) / R_estimate)**(1 / n)

# Anfangswerte für Fit-Parameter
initial_guess = [u_data.max(), 7]

# Fit durchführen
params, covariance = curve_fit(turbulent_profile, r_data, u_data, p0=initial_guess)

umax_fit, n_fit = params
print(f"Gefittete Parameter für Testlauf {test_id}:")
print(f"umax = {umax_fit:.3f}, n = {n_fit:.3f}")

# Plot mit negativen und positiven Radien
r_fit = np.linspace(-R_estimate, R_estimate, 200)
u_fit = turbulent_profile(r_fit, *params)

plt.scatter(r_data, u_data, label='Messdaten')
plt.plot(r_fit, u_fit, label='Fit', color='red')
plt.xlabel('Radius r')
plt.ylabel('Geschwindigkeit u(r)')
plt.title(f'Turbulentes Strömungsprofil Fit für Testlauf {test_id}')
plt.legend()
plt.show()