# -*- coding: utf-8 -*-
lambda_1 = 0.22  # silcapan
lambda_2 = 0.05  # silcawool bei tm = 400 °C 
lambda_3 = 0.035  # Rockwool 

alpha_min = 8.75  # for air with mean temperature of 35°C 

temp_surface = 50 # maximum surface temperature 
temp_room = 20  # room temperature 
temp_storage = 300 # maximum storage temperature 

q = abs(alpha_min * (temp_room - temp_surface))  #absolute value of q calc with Newton
print(f'das ist q = {q}')
# calculates the thickness of the isolation in m with Fourier
x_1 = round((temp_storage - temp_surface)*lambda_1/ q , 2)
x_2 = round((temp_storage - temp_surface)*lambda_2/ q , 2)
x_3 = round((temp_storage - temp_surface)*lambda_3/ q , 2)

# result
print(x_1, 'm') 
print(x_2, 'm')
print(x_3, 'm')



 


