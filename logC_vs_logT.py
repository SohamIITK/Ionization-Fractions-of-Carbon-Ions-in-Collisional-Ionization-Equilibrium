#!/usr/bin/env python
# coding: utf-8

import numpy as np
import matplotlib.pyplot as plt


xi = np.loadtxt('rate_coeffs_C.txt',usecols=(1,3,5,7,9,11)) # Starts with CI
alpha = np.loadtxt('rate_coeffs_C.txt',usecols=(2,4,6,8,10,12)) #Starts with CII
T = np.loadtxt('rate_coeffs_C.txt',usecols=(0))# Temperature Range
t = len(T) # Temperature range
IF = [] # Ionization Fraction 


for i in range(t):
    xi_T = xi[i]
    xi_T_n = np.append(xi_T, 0)
    alpha_T = alpha[i]
    alpha_T_n = np.insert(alpha_T, 0, 0)
    l = len(xi_T_n)
    A = np.zeros((l, l))
# Matrix A is formed according to the ionization and recombination equillibrium
    for q in range(l - 1):
        A[q, q] = -(xi_T_n[q] + alpha_T_n[q])  # Diagonal elements
        A[q, q + 1] = alpha_T[q]  # Recombination term
        A[q + 1, q] = xi_T[q]  # Ionization term

# Add the normalization row
    A[l - 1, :] = 1
    b = np.zeros(l)
    b[-1] = 1 

# Solving the system of equations
    n = np.linalg.solve(A, b)

# Calculating the IF
    f = np.round(n,5)
    IF.append(f)    
IF = np.array(IF)

# Plotting T and IF
x = np.log(T)
for i in range(l):  
    y = np.log(IF[:, i])  
    plt.plot(x, y, label=f'C$^{{{i}+}}$')  
plt.xlabel('log[T(K)]')
plt.ylabel('log[Ionization Fraction]')
plt.title('Ionization Fraction vs. Temperature')
plt.legend()  
plt.show()





