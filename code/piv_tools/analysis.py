import numpy as np
import xarray as xr
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess
from scipy.stats import binned_statistic
from pathlib import Path
from .util import get_params, get_brightness, get_boundary_data, get_combined, get_scale_2d, get_homography
from typing import Literal



def compute_nanfraction(ds:xr.Dataset):
	return np.isnan(ds.deltaxs).sum().data / (ds.x.size * ds.y.size * ds.frame.size)

def compute_nanfraction_over_time(ds:xr.Dataset):
	return xr.ufuncs.isnan(ds.deltaxs).sum(dim=("x","y")) / (ds.x.size * ds.y.size)

def process_dark(ds: xr.Dataset, mask_dark=True) -> xr.Dataset:
	b = get_brightness(ds.exp_id)
	params = get_params(ds.exp_id)
	invalid_frames = b.frame[b.brightness < params["brightness_threshold"]]
	ds["valid_frame"] = (~ds.frame.isin(invalid_frames) & ~(ds.frame + params['framegap']).isin(invalid_frames)).astype(bool)
	if mask_dark:
		ds.attrs["dark_fraction"] = 1 - ds.valid_frame.sum().data / ds.valid_frame.size
		ds = ds.load().where(ds.valid_frame.broadcast_like(ds), other=np.nan)
		ds['deltaxs'] = ds.deltaxs.where(ds.valid_frame)
		ds['deltays'] = ds.deltays.where(ds.valid_frame)
		ds['correls_max'] = ds.correls_max.where(ds.valid_frame)
		ds.attrs["valid_frames"] = ds.valid_frame.sum().data

	return ds


def calculate_derived(
		ds:xr.Dataset,
		keep_errors = False,
		keep_deltas = False,
		mask_dark = True,
		bdy_correction = True,
		skip_brightness = False,
		scale_method: Literal["simple","homography"] = "homography" 
) -> xr.Dataset:
	
	params = get_params(ds.exp_id)
	ds.attrs["dt"] = params["framegap"] / 25.0
	ds.attrs["omega"] = params["omega"]

	ds.coords["time"] = ds.frame / 25.0
	ds.coords["exp_time_min"] = ds.time / 60.0 + params["spinup_min"]

	# set values to nan in dark frames
	if not skip_brightness:
		ds = process_dark(ds, mask_dark=mask_dark)

	# add in initial transform
	if 'preproc' in params["topology"]:
		deltax0 = params["topology"]['preproc']['args_init'][0]
		ds['deltaxs'] = ds.deltaxs + deltax0

	if scale_method == 'simple':
		sx, sy = get_scale_2d(params["pivc"])
		ds.attrs["sx"] = sx
		ds.attrs["sy"] = sy
		ds.coords["x_mm"] = ds.x / sx
		if bdy_correction:
			bdy_df = get_boundary_data(ds.exp_id)
			ds["y_mm"] = -(ds.y.expand_dims(dim="frame",axis=1) - bdy_df[bdy_df.frame.isin(ds.frame.data)].bdy_rolling.values[np.newaxis, :]) / sy
		else:
			ds.coords["y_mm"] = -ds.y / sy
		
		ds["u"] = ds.deltaxs / sx / ds.dt
		ds["v"] = -ds.deltays / sy / ds.dt
	
	if scale_method == 'homography':
		H = get_homography(params["pivc"])
		X, Y = np.meshgrid(ds.x, ds.y)
		pts = np.stack([X.ravel(), Y.ravel(), np.ones(X.size)])
		pts_transformed = H @ pts
		pts_transformed /= pts_transformed[2, :]
		x_transformed = pts_transformed[0,:].reshape(X.shape)
		y_transformed = pts_transformed[1,:].reshape(Y.shape)

		ds.coords["x_mm"] = (('y','x'), x_transformed)

		if bdy_correction:
			bdy_df = get_boundary_data(ds.exp_id)

			bdy_ys = np.repeat(bdy_df[bdy_df.frame.isin(ds.frame.data)].bdy_rolling.values[np.newaxis, :], ds.x.size, axis=0)
			bdy_xs = np.repeat(ds.x.data[:, np.newaxis], ds.frame.size, axis=1)
			bdy_pts = np.stack([bdy_xs.ravel(), bdy_ys.ravel(), np.ones_like(bdy_xs).ravel()])

			transformed_bdy = H @ bdy_pts
			transformed_bdy /= transformed_bdy[2,:]

			bdy_y_transformed = transformed_bdy[1,:].reshape(bdy_xs.shape)
			ds.coords["y_mm"] = (('y','x','frame'),-y_transformed[:,:,np.newaxis] + bdy_y_transformed)
		
		else:
			ds.coords["y_mm"] = (('y','x'), -y_transformed)


		# n = X.size,  pts_transformed is (3,n)
		dpts = np.stack((
			ds.deltaxs.data.reshape(X.size, ds.frame.size).T, # (frames, n),
			ds.deltays.data.reshape(X.size, ds.frame.size).T,
			np.zeros((ds.frame.size, X.size)),
		), axis = 1) # (frames, 3, n)
		dpts_transformed = np.einsum('ij,fjn->fin', H, dpts) # (frames, 3, n)

		rho = (H[2,:] @ pts) # (n,)

		u_numerator = rho * dpts_transformed[:,0,:] - pts_transformed[np.newaxis,0,:] * dpts_transformed[:,2,:]  # (frames, n)
		v_numerator = rho * dpts_transformed[:,1,:] - pts_transformed[np.newaxis,1,:] * dpts_transformed[:,2,:]  # (frames, n)

		u = (u_numerator / rho**2 / ds.dt).reshape(ds.frame.size, ds.y.size, ds.x.size).transpose(1,2,0)
		v = (v_numerator / rho**2 / ds.dt).reshape(ds.frame.size, ds.y.size, ds.x.size).transpose(1,2,0)


		ds["u"] = (('y','x','frame'), u)
		ds["v"] = (('y','x','frame'), -v)



	# drop raw deltas data and errors if not needed
	ds = ds.drop_vars(["deltaxs_final","deltays_final"])
	if not keep_deltas:
		ds = ds.drop_vars(["deltaxs","deltays","ixvecs_final","iyvecs_final"])
	if not keep_errors:
		ds = ds.drop_vars(["num_errors"])

	# Correct for frame beating
	if params["framegap"] == 5 and "frame_beat_correction" not in params:
		print(f"{ds.exp_id}: Framegap 5: You probably need to work out the frame beating correction")

	# Frame beating correction is now always nuclear.
	if "frame_beat_correction" in params:
		fbc = params["frame_beat_correction"]
		ds = ds.where((ds.frame - fbc[0]) % fbc[1] != 0,other=np.nan)

	if "correl_threshold" in params:
		correl_threshold = params["correl_threshold"]
		ds["u_th"] = ds.u.where(ds.correls_max > correl_threshold)
		ds["v_th"] = ds.v.where(ds.correls_max > correl_threshold)

	return ds



def correlation_weighted_means(ds):
	u_wm = ds.u.weighted(ds.correls_max.fillna(0)).mean(dim="frame")
	v_wm = ds.v.weighted(ds.correls_max.fillna(0)).mean(dim="frame")
	return u_wm, v_wm



def velocity_profile(U, Y, method="binned",
                     points=50, lowess_args={"frac": 0.15, "delta": 0.3},
                     bins=20) -> tuple[np.ndarray, np.ndarray] | tuple[np.ndarray, np.ndarray, np.ndarray]:

	U = U[Y<0]
	Y = Y[Y<0]

	if method=="lowess":
		yvals = np.linspace(Y.min(), 0, points)
		fit = lowess(U.ravel(), Y.ravel(), **lowess_args)
		uvals = np.interp(yvals, fit[:,0], fit[:,1])
		return uvals, yvals

	elif method=="binned":
		y_cleaned = Y[~np.isnan(U)]
		u_cleaned = U[~np.isnan(U)]

		u_binned, bin_edges, binnum = binned_statistic(y_cleaned, u_cleaned,
		                            statistic="mean", bins=bins, range=(y_cleaned.min(), 0))
		u_binned_std, bin_edges, binnum = binned_statistic(y_cleaned, u_cleaned,
		                            statistic="std", bins=bins, range=(y_cleaned.min(), 0))
		return u_binned, u_binned_std, bin_edges

	else:
		raise ValueError(f"method {method} not implemented")


def velocity_profile_lowess(
	U, Y, points=50, lowess_args={"frac": 0.15, "delta": 0.3}
) -> tuple[np.ndarray, np.ndarray]:
	U = U[Y<=0]
	Y = Y[Y<=0]
	yvals = np.linspace(Y.min(), 0, points)
	fit = lowess(U.ravel(), Y.ravel(), **lowess_args)
	uvals = np.interp(yvals, fit[:,0], fit[:,1])
	return uvals, yvals

def velocity_profile_binned(
	U, Y, bins=20
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
	U = U[Y<=0]
	Y = Y[Y<=0]
	y_cleaned = Y[~np.isnan(U)]
	u_cleaned = U[~np.isnan(U)]
	
	ymin = y_cleaned.min()

	u_binned, bin_edges, binnum = binned_statistic(y_cleaned, u_cleaned,
	                            statistic="mean", bins=bins, range=(ymin, 0.5*(abs(ymin)/bins)))
	u_binned_std, bin_edges, binnum = binned_statistic(y_cleaned, u_cleaned,
	                            statistic="std", bins=bins, range=(ymin, 0.5*(abs(ymin)/bins)))
	u_binned_median, bin_edges, binnum = binned_statistic(y_cleaned, u_cleaned,
	                            statistic="median", bins=bins, range=(ymin, 0.5*(abs(ymin)/bins)))
	
	return u_binned, u_binned_std, u_binned_median, bin_edges


def plot_velocity_profile(ax,exp_id,trange,xmask,flip=False,iceRef=False,linestyle='k--'):
	ds = calculate_derived(get_combined(exp_id))
	if trange is not None:
		U = ds.u.sel(frame=((ds.exp_time_min >= trange[0]) & (ds.exp_time_min <= trange[1])))
		Y = ds.y_mm.sel(frame=((ds.exp_time_min >= trange[0]) & (ds.exp_time_min <= trange[1])))
	else:
		U = ds.u
		Y = ds.y_mm
	U = U.sel(x=xmask).data
	if flip:
		U = -U
	if iceRef:
		U = get_params(exp_id)["omega"]*150*np.cos(-0.253) - U
	Y = np.broadcast_to(Y.data[:, np.newaxis, :], U.shape)
	u_binned, u_binned_std, u_binned_median, y_bin_edges = velocity_profile_binned(U, Y, bins=ds.y.size)
	ax.barh((y_bin_edges[1:] + y_bin_edges[:-1]) / 2, u_binned_std * 2, y_bin_edges[1] - y_bin_edges[0],
	        u_binned - u_binned_std, alpha=0.5, label=r"1$\sigma$")
	ax.plot(u_binned, (y_bin_edges[1:] + y_bin_edges[:-1]) / 2,linestyle, label="Binned mean")


def plot_velocity_profile_simple(
		ax, U, Y, bins=20, 
		std=True, mean=True, median=False,
		meancolor='k', meanstyle='--',meanlabel=None,
		mediancolor='gray', medianstyle=':', medianlabel=None,
		stdcolor=None, stdlabel=None
	):
	u_binned, u_binned_std, u_binned_median, y_bin_edges = velocity_profile_binned(U, Y, bins=bins)
	if std:
		ax.barh((y_bin_edges[1:] + y_bin_edges[:-1]) / 2, u_binned_std * 2, y_bin_edges[1] - y_bin_edges[0],
	        u_binned - u_binned_std, alpha=0.5, label=stdlabel, color=stdcolor)
	if mean:
		ax.plot(u_binned, (y_bin_edges[1:] + y_bin_edges[:-1]) / 2, color=meancolor, linestyle=meanstyle, label=meanlabel)
	if median:
		ax.plot(u_binned_median, (y_bin_edges[1:] + y_bin_edges[:-1]) / 2, color=mediancolor, linestyle=medianstyle, label=medianlabel)



def plot_velocity_profile_lowess(ax, U, Y, points=50, lowess_args={"frac": 0.05, "delta": 0.2}, color='k', linestyle='--', label=None):
	uvals, yvals = velocity_profile_lowess(U, Y, points=points, lowess_args=lowess_args)
	ax.plot(uvals, yvals, color=color, linestyle=linestyle, label=label)