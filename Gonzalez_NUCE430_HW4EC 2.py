#NUCE 430 - HW 4 by Aiden Gonzalez - EC Problem
import math

#constants
P_th = 2835e6 #thermal power in watts
N_asm = 201 #number of assemblies
N_rods = 195 #number of rods per assembly
Rods_tot = N_rods*N_asm #total number of rods
H = 3.8 #m #active fuel length
theoden = 0.95 #theoretical density 
d_fuel = 9.1e-3 #fuel diameter in meters
t_zr = 0.67e-3 #clad thickness in meters
P_ci = 1000 #Contact pressure in psia
F=2.3 #peaking factor
k_clad = 20 #W/m*K #clad conductivity
h= 30000 #W/m^2*k #coolant heat transfer coefficient
T_f = 588 #K #coolant temperature
gamma = .95 #energy depositin in fuel

#Fuel geometry
r_fuel = d_fuel/2
r_clad_o = r_fuel + t_zr
r_clad_i = r_fuel

#Linear power
q_p_avg = (P_th*gamma)/(Rods_tot*H) #W/m
q_p_max = q_p_avg * F #W/m
print("<q'> = " + str(q_p_avg) + "W/m")
print("q'_max = " + str(q_p_max) + "W/m")

#Guess initial temperatures
T_ci = 500 #K
T_s = 700 #K

tolerance = 1e-6
err = 1.0


alpha = 0.6
T_ci = T_f + q_p_avg/(2*math.pi) *(math.log(r_clad_o/r_clad_i)/k_clad + 1/(r_clad_o*h))

iteration = 0

while err>tolerance: 
    iteration += 1

    #Calculate gas temperature and properties
    T_gas =(T_ci + T_s)/2 #K
    #convert T_gas to Rankine then deg F
    T_gas = T_gas * 9/5

    #He conductivity
    k_gas = 1.314e-4*(T_gas**0.668) #BTU/hr ft deg F

    #gap conductivity
    conversion = 5.678263 #W/m^2 K per BTU/hr ft^2 deg F
    h_gap = ((alpha*P_ci) + k_gas/14.4e-6) * conversion #W/m^2 K

    #Update temperatures
    T_ci_new = T_f + q_p_max/(2*math.pi) * (math.log(r_clad_o/r_clad_i)/k_clad + 1/(r_clad_o*h))
    T_s_new = T_ci_new + q_p_max/(2*math.pi*r_clad_i*h_gap)
    #NOTE: To determine temperatures at max power, simply change q_p_avg to q_p_max in above equations



    error = max(abs(T_s_new - T_s), abs(T_ci_new - T_ci))

    T_s = T_s_new
    T_ci = T_ci_new

    if iteration > 1000:
        print("Did not converge")
        break
print(f"\nIteration {iteration}:")
print(f"T_ci = {T_ci_new} K")
print(f"T_s = {T_s_new} K") 
print(f"Gap heat transfer coefficient h_gap = {h_gap} W/m^2 K")
