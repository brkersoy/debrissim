import numpy as np
from scipy import stats, signal
import matplotlib.pyplot as plt
import time

t_start = time.perf_counter()

rng = np.random.default_rng()

n_sims = 1000 # debris amount  
t_sim_time = 6000.0
t_step_amount = 60000

R_EARTH = 6371e3 
MU = 3.986e14  

c = 299792458
lambda_gaas = 970e-9
f_gaas = c / lambda_gaas
b_chirp = 100e6
T_ramp = 10e-6
T_tria = 2 * T_ramp 

#simulating a tria(t) function w bandwidth b_chirp and period T_tria

def sat_orbit_param(alt: float, inc: float, theta0_deg: float = 0.0):
  r = R_EARTH + alt
  v = np.sqrt((MU) / (r))
  omega = v / r


  return alt, r, v, omega, np.deg2rad(theta0_deg), np.deg2rad(inc)


def generate_deb(rng, sat_alt: float, n_sims: int):

  deb_alt = rng.normal(loc = sat_alt, scale = 5e3, size = n_sims)
  deb_r = deb_alt + R_EARTH
  deb_v = np.sqrt((MU) / (deb_r))
  deb_inc = np.deg2rad(rng.uniform(0.0, 180.0, size = n_sims))
  deb_theta0 = rng.uniform(0.0, 2 * np.pi, size=n_sims)
  deb_omega = deb_v/deb_r


  d_min = 100e-6
  d_max = 1e-1 #deal w these later

  return deb_alt, deb_r, deb_v, deb_inc, deb_theta0, deb_omega
       
  

def circular_orbit(t, r, v, theta0, inc, omega):
   theta = theta0 + omega * t
   x_2d =  r * np.cos(theta)
   y_2d =  r * np.sin(theta)

   X = x_2d
   Y = y_2d * np.cos(inc)
   Z = y_2d * np.sin(inc)

   vx = - v * np.sin(theta)
   vy = v * np.cos(theta)


   VX = vx
   VY = vy * np.cos(inc)
   VZ = vy * np.sin(inc)

   return X, Y, Z, VX, VY, VZ


alt, r, v, omega, theta0, inc = sat_orbit_param(575e3, 97.6, 0)

deb_alt, deb_r, deb_v, deb_inc, deb_theta0, deb_omega = generate_deb(rng, 575e3, n_sims)

xs, ys, zs = [], [], []
deb_xs, deb_ys, deb_zs = [], [], []
min_dists = []
minVX, minVY, minVZ = [], [], []

ts = np.linspace(0, t_sim_time, t_step_amount)

hits_amount = 0

near_mask = np.abs(deb_r - r) < 100
deb_r  = deb_r[near_mask]
deb_v = deb_v[near_mask]
deb_theta0 = deb_theta0[near_mask]
deb_inc = deb_inc[near_mask]
deb_omega = deb_omega[near_mask]





sat_X, sat_Y, sat_Z, sat_VX, sat_VY, sat_VZ = circular_orbit(ts, r, v, theta0, inc, omega)
sat_pos = np.stack([sat_X, sat_Y, sat_Z], axis=-1)
sat_vel = np.stack([sat_VX, sat_VY, sat_VZ], axis=-1)


x_hat = sat_vel / np.linalg.norm(sat_vel, axis=-1, keepdims=True) #+ram
z_hat = sat_pos / np.linalg.norm(sat_pos, axis=-1, keepdims=True) #towards outer space
y_hat = np.linalg.cross(z_hat, x_hat) 
y_hat = y_hat / np.linalg.norm(y_hat, axis=-1, keepdims=True)

#le loop to calculate sat stuff first. 


#















for i, t in enumerate(ts):
  elapsed = time.perf_counter() - t_start

  if len(deb_r) == 0:
    continue




  deb_X, deb_Y, deb_Z, deb_VX, deb_VY, deb_VZ = circular_orbit(t, deb_r, deb_v, deb_theta0, deb_inc, deb_omega)





  #alr so you have the unit vectors of all axises (axis?). well you do FOR THE SATELLITE.  

  dx = deb_X - sat_X[i]
  dy = deb_Y - sat_Y[i]
  dz = deb_Z - sat_Z[i]

  dist_sq = dx**2 + dy**2 + dz**2
  if not np.any(dist_sq <= 100.0**2):
    continue


  rel_pos = np.stack([dx, dy, dz], axis=-1)

  x_sat = rel_pos @ x_hat[i]
  y_sat = rel_pos @ y_hat[i]
  z_sat = rel_pos @ z_hat[i]

  in_sight = z_sat > 0

  in_view = (
    (z_sat > 0) & (z_sat < 100)
    & (y_sat > -100) & (y_sat < 100)
    & (x_sat > -100) & (x_sat < 100)
  )
  if np.any(in_view): 
    print(in_view)
    hits_amount = hits_amount + 1

  #i am comparing the satellite to every single debris object each time. this is not exactly ideal! woohoo!

  #f_beat = (b_chirp / T_ramp) * (2 * z_sat) / c #rn this assumes R = z_sat, pure z pointing. could implement the option to test different orientations later



print("hit a total of", hits_amount, "times")
print("sim took", elapsed, "seconds")


















