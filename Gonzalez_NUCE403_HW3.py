# Gonzalez_NUCE403_HW3.py
#This code is to solve and plot Point kinetic equations with one delayed neutron group using runge-kutta 45 method for different reactivty insertions.
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

#reactor kinetics parameters
beta_total = 0.007
Lambda = 2e-4  # prompt neutron lifetime [s]
lambdas = np.array([0.01272,
                    0.03174,
                    0.11552,
                    0.31086,
                    1.397,
                    3.872
])
betas = np.array([0.092416,
                  0.518016,
                  0.457216,
                  0.989824,
                  0.311296,
                  0.063232])
rho_1=-0.9*beta_total  # step reactivity insertion -$0.9 
rho_2=-0.01*beta_total  # step reactivity insertion -$0.01 cent
rho_3=0 #Step reactivty insertion $0
rho_4=0.01*beta_total  # step reactivity insertion $0.01 cent
rho_5=0.9*beta_total  # step reactivity insertion $0.09 cent

rhos = np.array([rho_1, rho_2, rho_3, rho_4, rho_5])  # step reactivity insertion
labels = ['-$0.09', '-$0.01', '$0.00', '$0.01', '$0.09']

def pke(t, y, rhos, beta_total, Lambda, lambdas, betas):
    n = y[0]
    C = y[1:]
    dn_dt = (rho - beta_total) / Lambda * n + np.sum(lambdas * C)
    print(dn_dt)
    dC_dt = (betas / Lambda) * n - lambdas * C
    return np.concatenate(([dn_dt], dC_dt))
