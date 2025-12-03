from scipy.optimize import curve_fit
import numpy as np
from python.scripts.moment_balance import *
import piv_tools
from piv_tools.util import get_params
from tqdm.auto import tqdm

core_bdy_y = -30
exps = [
	("dd07",None),
	("dd08",(15,np.inf)),
	("dd09",(10,np.inf)),
	("dd11",(10,np.inf)),
	("dd12",None),
	("dd13",None),
	("dd15",(10,np.inf)),
	("dd16",(10,np.inf)),
	("dd17",(10,np.inf)),
	("dd18",(10,np.inf)),
	("dd19",(10,np.inf)),
]


centre_x_px = 1920
window_radius_px = 200
xmask = slice(centre_x_px - window_radius_px,centre_x_px+window_radius_px)

exp_params = np.array([get_params(exp_id) for (exp_id,_) in exps])
exp_omega = np.array([params["omega"] for params in exp_params])
exp_Omega_t = np.array([params["Omega_t"] for params in exp_params])


u_mean = np.zeros(len(exps))
u_std = np.zeros(len(exps))
spinup_time = np.zeros(len(exps))


for i, (exp_id,trange) in enumerate(tqdm(exps)):
	ds = piv_tools.get_combined(exp_id)
	ds = piv_tools.calculate_derived(ds)
	U = ds.u.sel(x=xmask).where(ds.y_mm < core_bdy_y)
	mss = ds.exp_time_min
	if trange is not None:
		U = U.sel(frame=((ds.exp_time_min >= trange[0]) & (ds.exp_time_min <= trange[1])))
		mss = mss.sel(frame=((ds.exp_time_min >= trange[0]) & (ds.exp_time_min <= trange[1])))
	u_mean[i] = U.mean()
	u_std[i] = U.std()
	spinup_time[i] = mss.mean()


alpha = -0.253
c = 150
u_solid = lambda omega: omega*c*np.cos(alpha)


def Omega_c_dep_q(omegas,q):
	omega_d,Omega_t = omegas
	Omega_d = omega_d + Omega_t
	return solve_Omega_c(Omega_d,Omega_t,q)

def u_s_dep_q(omegas,q):
	omega_d,Omega_t = omegas
	Omega_c = Omega_c_dep_q(omegas,q)
	omega_c = Omega_c - Omega_t
	return u_solid(omega_c)


def Omega_c_dep_q_simple(omegas,q):
	omega_d,Omega_t = omegas
	Omega_d = omega_d + Omega_t
	return solve_Omega_c_simple(Omega_d,Omega_t,q)

def u_s_dep_q_simple(omegas,q):
	omega_d,Omega_t = omegas
	Omega_c = Omega_c_dep_q_simple(omegas,q)
	omega_c = Omega_c - Omega_t
	return u_solid(omega_c)



omegas = np.vstack((exp_omega.ravel(),exp_Omega_t.ravel()))
popt,pcov = curve_fit(u_s_dep_q,omegas,-u_mean,sigma=u_std)

print(f"Optimised q: {popt[0]:.5f}")
print(f"pcov: {pcov}")

popt_simple,pcov_simple = curve_fit(u_s_dep_q_simple,omegas,-u_mean,sigma=u_std)

print(f"Optimised q (simple): {popt_simple[0]:.5f}")
print(f"pcov (simple): {pcov_simple}")