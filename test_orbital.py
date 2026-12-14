import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

rng = np.random.default_rng()

n_sims = 100

R_EARTH = 6371e3 
MU = 3.986e14  

def sat_orbit_param(alt: float, inc: float, theta0_deg: float = 0.0):
  r = R_EARTH + alt
  v = np.sqrt((MU) / (r))
  omega = v / r

  d_min = 100e-6
  d_max = 1e-1 #deal w these later

  return alt, r, v, omega, np.deg2rad(theta0_deg), np.deg2rad(inc)


def generate_deb(rng, sat_alt: float, n_sims: int):

  deb_alt = rng.normal(loc = sat_alt, scale = 5e3, size = n_sims)
  deb_r = deb_alt + R_EARTH
  deb_v = np.sqrt((MU) / (deb_r))
  deb_inc = np.deg2rad(rng.uniform(0.0, 180.0, size = n_sims))
  deb_theta0 = rng.uniform(0.0, 2 * np.pi, size=n_sims)
  deb_omega = deb_v/deb_r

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




    #so we gotta check for +z only basically? which in this case would mean deb_Z - sat_Z since debris has to be a bit higher aye?
    #we can also check for +x and +y i think. a trail behind makes no sense. +x is useless but actually... idk why +y wouldnt work?


    #prhaps i can do a 3 tiered check. maybe first get the distance
    #okay, looking wider. there are 100 debris objects. thereare 1000 time steps. you can increase these later but it seems reasonable rn.
    #each debris will have one t index where distance is the lowest AND either one of +x, +y or +z are positive. i think checking for positivity
    #makes more sense at first. 
    #so it could be like (for z) while running from 0 to 1000 (in 5s intervals) check if diffZ is positive, if yes record to list at index whatever. if not record 0
    #so that we have the correct time index. then i could set an arbitrary distance along each axis limit, (say if x <  1km y < 500m or whatever ykwim) then overwrite
    #all the values that do not satisfy this with a 0. i dont think there'd be too many values here anyways so 


sat_X, sat_Y, sat_Z, sat_VX, sat_VY, sat_VZ = circular_orbit(t, r, v, theta0, inc, omega)

deb_X, deb_Y, deb_Z, deb_VX, deb_VY, deb_VZ = circular_orbit(t, deb_r, deb_v, deb_theta0, deb_inc, deb_omega)





sat_pos = np.array([sat_X, sat_Y, sat_Z])
sat_vel = np.array([sat_VX, sat_VY, sat_VZ])

x_hat = sat_vel / np.linalg.norm(sat_vel)
z_hat = sat_pos / np.linalg.norm(sat_pos)
y_hat = np.linalg.cross(z_hat, x_hat) 
y_hat = y_hat / np.linalg.norm(y_hat)

rel_pos = 















