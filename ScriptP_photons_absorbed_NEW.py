# -*- coding: utf-8 -*-
"""
Created on Thu Jul 17 17:05:55 2025

@author: smarius
This script consists of two parts
1. determination of the quantum yield (qy) from 
the absorbance change
2. use the quantum yield to obtain the relative
occupation of the phytochrome species

The script can be split in two scripts that can be
run independently. Modifications required for splitting
the script are indicated
If other extinction coefficients are to be considered, please
make the changes at the positions indicated by "===>"

"""

import numpy as np

# ================================================================================
# 1st part, calculation of the quantum yield (qy)
# ================================================================================


# detection wavelength 700 nm

NA = 6.023E23
# excited volume in L
V = 3E-3
# wavelength of excitation in m
LEXCI = 660E-9
# slope deltaOD/s
# measured at 700 nm for SaBphP2

DOS = -1.61E-4

h = 6.6E-34
c = 3E8

# power times correction factor in W
# first meas
P = 2.05E-5 * 0.96
# A0 is measured at 660 nm, 3 cm cuvette column
A0 = 1.32

# molar exctinction coefficient
# per mol, per cm at 700 nm
# or in cm**2/mmol
# ===> if you would like a different extinciton at 700 nm, implement here
#EXTCOEF = 55400
EXTCOEF = 80000 

# path length in cm
LP = 1


qy = -NA * V * DOS * h * c/(EXTCOEF *(1-0.51) * LP * P * (1 - 10**(-A0)) * LEXCI)
print(" Quantum Yield %10.1F" %(qy*100),"%")

# ================================================================================
# 2nd part: calculation of the relative species occupation
# ================================================================================

# ==>
# quantum yield from above. When splitting the script, specify separately 
# qy = 0.178

#energy [J] 75 mW for 4 ms
E = 0.075 * 4E-3


# molar extinction coefficient in cm**2/mmol at 660 nm 
# ====> if you would like to change extinction, implement here
#phytoe = 28700
phytoe = 41600 

# focal spot [in mm]
fspot = 3
fradius = fspot/2



# wavelength
lda = 660E-9
h = 6.6E-34
nu = 3E8/lda

EL = h * nu

# number of photons
N = E/EL

# photon density N per cm**2 on a grid with <fspot> diameter
# Energy density in mJ/mm**2 for comparison
# Photon density in photons/cm**2 to be compatible with cross section

# Energy density in per mm**2
edensity = E*1000/(fradius**2 * np.pi)
# Energy density per cm**2
ndensity = N/( (fradius/10)**2 * np.pi)

print("Total energy [J] %10.3E"%E)
print("Energy density [mJ/mm**2] %10.3E"%edensity)
print("Number of photons %10.3E" %N)
print("Photon density = intensity [photons/cm**2] in the focal spot %10.3E"%ndensity)


nabsorbed = np.log(10) * phytoe/6.023E20 * ndensity

abscross = np.log(10) * phytoe/6.023E20
print("Molecular Absorption Cross Section [cm**2] %10.3E" %abscross)
print("Photons absorbed per molecule %10.3E" %nabsorbed)


nprob = 1-((1-qy)**nabsorbed)


#homodimer not activated
prpr = (1-nprob)**2  * 100
pfrpfr = nprob**2 * 100
# two times the probability since pr/pfr or pfr/pr possible
prpfr = 2* ( nprob*(1-nprob) )  * 100

print("Probability for photoactivation %10.3F" %(nprob*100),"%")
print("Probabiliy for the Pr/Pr homodimer %10.3F" %prpr,"%")
print("Probabiliy for the Pr/Pfr heterodimer %10.3F" %prpfr,"%")
print("Probabiliy for the Pfr/Pfr homodimer %10.3F" %pfrpfr,"%")

print(" Sum of probabilities, should be 100%% %10.1F" %(prpr+pfrpfr+prpfr),"%")



