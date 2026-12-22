import math
import numpy as np

h = 0.704
omega_lambda = 0.728
omega_m = 0.272
w_param: float | np.ndarray = -1.0

# Physical constants (CGS unless otherwise stated)
rgas = 8.31425e7
mparsck = 3.085678e24
kparsck = 3.085678e21
solmas = 1.989e33
Lsol = 1.0e44
me = 9.108e-28
mec2_gev = 0.51092111
qe = 4.803e-10
qe_cgs = 4.803250e-10
mp = 1.6726231e-24
g = 6.672e-8
c = 2.99792458e10
k = 8.61e-8
kcgs = 1.380658e-16
hq = 1.05457266e-27
hcgs = 6.6260754e-27
sigmat = 6.653e-25
sigmat_mbarn = 665.3
sigmapp_mbarn = 32
ergproeV = 1.60217733e-12
Jansky = 1.0e-23
watt2erg = 1e7

Tback = 2.73

pi = 4.0 * math.atan(1.0)
fpg = 4.0 * pi * g

GYEAR = 3.14712e16

# Power-law slope: N(E) = N0 * E**(-gam)
gam = 3.5

# P-Madget units
l_unit = 3.085678e21
m_unit = 1.989e43
v_unit = 1e5
t_unit = l_unit / v_unit
e_unit = m_unit * l_unit**2 / t_unit**2

# Solar abundances: dummy, C, N, O, Mg, Si, Fe
zsol = (
    3.3345e-3,
    3.974e-3,
    1.164e-3,
    7.84e-3,
    9.125e-4,
    1.005e-3,
    1.77e-3,
)

# Vine units
l_vine = 1.07998809e22
m_vine = 1.11384e44
v_vine = 26.2e6
t_vine = l_vine / v_vine
e_vine = m_vine * l_vine**2 / t_vine**2

# SLOW centers
x0_slow = (247.980 * 1000, 245.480 * 1000, 255.290 * 1000)
