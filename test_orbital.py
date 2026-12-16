import numpy as np
from scipy import stats, signal
import matplotlib.pyplot as plt
import time

t_start = time.perf_counter()

rng = np.random.default_rng(1)

n_sims = 500_000 # debris amount  
t_sim_time = 6000
t_step_amount = 6000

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

  deb_raan = rng.uniform(0.0, 2 * np.pi, size = n_sims)
  return deb_alt, deb_r, deb_v, deb_inc, deb_theta0, deb_omega, deb_raan
       
  

def circular_orbit(t, r, v, theta0, inc, omega, raan = 0.0):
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

   cr, sr = np.cos(raan), np.sin(raan)
   X, Y   = X*cr - Y*sr,   X*sr + Y*cr
   VX, VY = VX*cr - VY*sr, VX*sr + VY*cr

   return X, Y, Z, VX, VY, VZ



alt, r, v, omega, theta0, inc = sat_orbit_param(575e3, 97.6, 0)

deb_alt, deb_r, deb_v, deb_inc, deb_theta0, deb_omega, deb_raan = generate_deb(rng, 575e3, n_sims)


ts = np.linspace(0, t_sim_time, t_step_amount)

hits_amount_z, hits_amount_x = 0, 0

near_mask = np.abs(deb_r - r) < 1000
deb_r  = deb_r[near_mask]
deb_v = deb_v[near_mask]
deb_theta0 = deb_theta0[near_mask]
deb_inc = deb_inc[near_mask]
deb_omega = deb_omega[near_mask]
deb_raan = deb_raan[near_mask]


sat_X, sat_Y, sat_Z, sat_VX, sat_VY, sat_VZ = circular_orbit(ts, r, v, theta0, inc, omega)
sat_pos = np.stack([sat_X, sat_Y, sat_Z], axis=-1) #calculates satellite position vector from center of earth for every ts step +zenith
sat_vel = np.stack([sat_VX, sat_VY, sat_VZ], axis=-1) #calculates satellite velocity vector from the satellite for every step +ram/+x


x_hat = sat_vel / np.linalg.norm(sat_vel, axis=-1, keepdims=True) #unit vector for +ram
z_hat = sat_pos / np.linalg.norm(sat_pos, axis=-1, keepdims=True) #unit vecto for +zenith
y_hat = np.linalg.cross(z_hat, x_hat) 
y_hat = y_hat / np.linalg.norm(y_hat, axis=-1, keepdims=True)

fdop_z_all = []
fdop_x_all = []

for i, t in enumerate(ts):


  if len(deb_r) == 0:
    continue

  dX, dY, dZ, dVX, dVY, dVZ = circular_orbit(
    t, deb_r, deb_v, deb_theta0, deb_inc, deb_omega, deb_raan)


  rel_pos = np.stack([dX - sat_X[i], dY - sat_Y[i], dZ - sat_Z[i]], axis=-1)
  rel_vel = np.stack([dVX - sat_VX[i], dVY - sat_VY[i], dVZ - sat_VZ[i]], axis=-1)

  cand = (rel_pos**2).sum(-1) <= 40e3**2
  #

  if not np.any(cand):
    continue


  p = rel_pos[cand]
  u = rel_vel[cand]
  closest_appr_t = (u * p).sum(-1) / -(u * u).sum(-1) #derivative of (p + u.t)^2

  tau = closest_appr_t[:, None] + np.linspace(-0.1, 0.1, 101)
  pts = p[:, None, :] + u[:, None, :] * tau[:, :, None]

  x_sat = pts @ x_hat[i]
  y_sat = pts @ y_hat[i]
  z_sat = pts @ z_hat[i]


  
  in_view_z = (
    (z_sat > 0) & (z_sat < 1000)
    & (y_sat > -1000) & (y_sat < 1000)
    & (x_sat > -1000) & (x_sat < 1000)
  )

  hit_z = np.any(in_view_z, axis=1)

  if np.any(hit_z):
    v_z = u[hit_z] @ z_hat[i]
    f_dop_z = 2 * v_z / lambda_gaas
    fdop_z_all.extend(np.abs(f_dop_z))


  in_view_x = (
      (z_sat > -1000) & (z_sat < 1000)
      & (y_sat > -1000) & (y_sat < 1000)
      & (x_sat > 0) & (x_sat < 1000)
      
  )

  hit_x = np.any(in_view_x, axis=1)

  if np.any(hit_x):
    v_x = u[hit_x] @ x_hat[i]
    f_dop_x = 2 * v_x / lambda_gaas
    fdop_x_all.extend(np.abs(f_dop_x))
    


  hits_amount_x += np.any(in_view_x, axis=1).sum()

  hits_amount_z += np.any(in_view_z, axis=1).sum()
  

  #f_beat = (b_chirp / T_ramp) * (2 * z_sat) / c #rn this assumes R = z_sat, pure z pointing. could implement the option to test different orientations later


elapsed = time.perf_counter() - t_start
print("hit a total of", hits_amount_z, "times in Z")
print("hit a total of", hits_amount_x, "times in X")
print((np.median(fdop_x_all) / 1e6), "MHz")
print((np.median(fdop_z_all) / 1e6), "MHz")
print("sim took", elapsed, "seconds")


















