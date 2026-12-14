import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

rng = np.random.default_rng(0)

speed = 7574.0

alpha = np.deg2rad(rng.uniform(-5, 5))
phi = np.deg2rad(rng.uniform(0, 360))

vz = speed * np.sin(phi)
vperp = speed * np.cos(phi)
vx = vperp * np.cos(alpha)
vy = vperp * np.sin(alpha)

x0, y0, z0 = 0, 0, 0

for t in np.linspace(-0.1, 0.1, 10):
    x = x0 + (vx * t)
    y = y0 + (vy * t)
    z = z0 + (vz * t)
    r = np.sqrt(x**2 + y**2 + z**2)
    print(x, y, z)

