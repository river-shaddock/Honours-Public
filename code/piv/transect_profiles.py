import piv_tools
from piv_tools.util import get_params
import numpy as np
import matplotlib.pyplot as plt
import xarray as xr
from theory.moment_balance import *
from pathlib import Path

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

disc_ratio = 0.918

alpha = -0.253
c = 150
nu = 1.6e-6


centre_x_px = 1920
window_radius_px = 200
xmask = slice(centre_x_px - window_radius_px,centre_x_px+window_radius_px)

exp_params = np.array([get_params(exp_id) for (exp_id,_) in exps])
exp_omega = np.array([params["omega"] for params in exp_params])
exp_Omega_t = np.array([params["Omega_t"] for params in exp_params])

od = xr.open_dataset(Path("~/honours/swirling flow/oneDisc.nc").expanduser())

fig, axs = plt.subplots(1,len(exps),figsize=(12,4),sharey=True)

for i in range(len(exps)):
	exp_id,trange = exps[i]
	Omega_d = exp_omega[i] + exp_Omega_t[i]
	omega = exp_omega[i]
	Omega_c = solve_Omega_c(Omega_d, exp_Omega_t[i], disc_ratio)
	s = Omega_c / Omega_d

	u_s = lambda f, g: Omega_d * f * (c * np.sin(alpha) + s * np.cos(alpha) * (np.sin(alpha) + np.cos(alpha))) + (
				Omega_d * g - exp_Omega_t[i]) * c * np.cos(alpha)
	zeta2z = lambda zeta: zeta * np.sqrt(nu / Omega_d)

	axs[i].plot(omega * c * np.cos(alpha) - u_s(od.f.sel(s=s, method='nearest'), od.g.sel(s=s, method='nearest')),
	         -zeta2z(od.zeta) * 1000, 'b')
	axs[i].plot(omega * c * np.cos(alpha) - u_s((1 - s) * np.exp(-od.zeta) * np.sin(od.zeta),
	                                         ((1 - s) * np.exp(-od.zeta) * np.cos(od.zeta) + s)),
	         -zeta2z(od.zeta) * 1000, 'r')

	piv_tools.analysis.plot_velocity_profile(axs[i],exp_id,trange,xmask,flip=True,iceRef=True)

	axs[i].set_title(rf"$\Omega_t = {exp_Omega_t[i]}$" "\n" rf"$\omega = {omega}$")


plt.ylim(-30,0)
plt.savefig(Path("../figures/transect_profiles.pdf"),bbox_inches='tight')
plt.show()


