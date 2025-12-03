import numpy as np
from scipy.optimize import fsolve, root_scalar

def gprime0_rodgers_lance_small_s(s):
	e = s-1
	return e + 0.3*e**2 - 0.0475*e**3 + 0.01699*e**4 - 0.00894*e**5

def gprime0_rodgers_lance_large_s(s):
	d = 1/s - 1
	return s**(3/2)*(-d - 0.2*d**2 + 0.0225*d**3 + 0.00380*d**4 - 0.00115*d**5)

def gprime0_rodgers_lance(s):
	if isinstance(s, np.ndarray):
		res = np.zeros(len(s))
		res[s <= 1] = gprime0_rodgers_lance_small_s(s[s <= 1])
		res[s > 1] = gprime0_rodgers_lance_large_s(s[s > 1])
		return res
	elif isinstance(s, float):
		if s <= 1:
			return gprime0_rodgers_lance_small_s(s)
		else:
			return gprime0_rodgers_lance_large_s(s)
	else:
		raise TypeError('gprime0_rodgers_lance only accepts numpy arrays or floats')

def get_zbsol1():
	return np.array([
					[1.0,0.0],
					[0.9,-0.09695077],
					[0.8,-0.1875907],
					[0.7,-0.27156095],
					[0.6,-0.3484340],
					[0.5,-0.4176894],
					[0.4,-0.4786732],
					[0.3,-0.5305306],
					[0.2,-0.5720803],
					[0.15,-0.5884727],
					[0.10,-0.6015528],
					[0.05,-0.6109026],
					[0.0,-0.6159220]
					])


def _solve_Omega_c_scalar(Omega_1,Omega_2,q):
	# solves for Omega_c with scalar input
	# note that q is (R_1 / R_2)^4

	if Omega_2 == 0:
		func = lambda Omega_c: q * (Omega_1 / Omega_c)**(3/2) * gprime0_rodgers_lance(
			Omega_c/Omega_1) / 0.7728853784568712 + 1
	else:
		func = lambda Omega_c: q * (Omega_1 / Omega_2) ** (3 / 2) * gprime0_rodgers_lance(
			Omega_c / Omega_1) / gprime0_rodgers_lance(Omega_c/Omega_2) + 1

	Omega_c = root_scalar(func,bracket=(Omega_2+1e-15,Omega_1-1e-15),method='bisect').root
	return Omega_c



def solve_Omega_c(Omega_d,Omega_t,q):
	if isinstance(Omega_d,float):
		return _solve_Omega_c_scalar(Omega_d,Omega_t,q)
	else:
		Omega_c = np.zeros_like(Omega_t).ravel()
		for i in range(Omega_t.size):
			Omega_c[i] = _solve_Omega_c_scalar(Omega_d.ravel()[i],Omega_t.ravel()[i],q)
		return Omega_c.reshape(Omega_t.shape)

def solve_Omega_c_simple(Omega_d,Omega_t,q):
	return Omega_t - q/(1+q)*(Omega_t - Omega_d)

