import numpy as np
from fluidimage import create_object_from_file
import xarray as xr
from tqdm.auto import tqdm
from pathlib import Path
from .util import get_params
import os
import json

def combine_piv(exp_id,delete=True):
	print("Preparing to combine piv results")
	params = get_params(exp_id)
	path = Path(params["path"])
	folder = path / params["folder"]
	pivfiles = sorted(folder.glob("piv*"))
	print(f"{len(pivfiles)} piv files found")

	if "multipass" in params["topology"]:
		multipass_number = params["topology"]["multipass"]["number"]
	else:
		topology_defaults = get_params("topology_defaults")
		multipass_number = topology_defaults["multipass"]["number"]
	def get_piv(f):
		if multipass_number == 1:
			return f.piv0
		elif multipass_number == 2:
			return f.piv1
		elif multipass_number == 3:
			return f.piv2
		else:
			raise Exception

	# Calculate grid shape
	print("Calculating grid shape")
	f = get_piv(create_object_from_file(str(pivfiles[1])))
	inc = f.xs[1:] > f.xs[:-1]
	xsize = np.argwhere(~inc)[0, 0] + 1
	ysize = int(f.xs.shape[0] / xsize)
	print(f"{xsize} x {ysize} = {xsize * ysize} = {f.xs.shape[0]}")
	x = f.xs.reshape((ysize, xsize)).mean(axis=0)
	y = f.ys.reshape((ysize, xsize)).mean(axis=1)
	fsize = (len(y), len(x))


	# Set up dataset
	print("Setting up dataset")
	frames = []
	for file in pivfiles:
		couple = file.stem.strip("piv_").split("-")
		frames.append(int(couple[0]))

	ds = xr.Dataset(
		coords={"x": x, "y": y, "frame": frames},
		data_vars={
			"deltaxs": (("y", "x", "frame"), np.full((*fsize, len(frames)), np.nan)),
			"deltays": (("y", "x", "frame"), np.full((*fsize, len(frames)), np.nan)),
			"deltaxs_final": (("y", "x", "frame"), np.full((*fsize, len(frames)), np.nan)),
			"deltays_final": (("y", "x", "frame"), np.full((*fsize, len(frames)), np.nan)),
			"correls_max": (("y", "x", "frame"), np.full((*fsize, len(frames)), np.nan)),
			"num_errors": (("frame",), np.zeros(len(frames), dtype=int)),
			"ixvecs_final": (("y", "x"), f.ixvecs_final.reshape(fsize)),
			"iyvecs_final": (("y", "x"), f.iyvecs_final.reshape(fsize)),
		},
		attrs={
			"error_counts": dict([])
		}
	)

	# Fill in dataset
	for i, file in enumerate(tqdm(pivfiles,desc="Filling in dataset")):
		try:
			p = get_piv(create_object_from_file(str(file)))
			ds.deltaxs[:, :, i] = p.deltaxs.reshape(fsize)
			ds.deltays[:, :, i] = p.deltays.reshape(fsize)
			ds.deltaxs_final[:, :, i] = p.deltaxs_final.reshape(fsize)
			ds.deltays_final[:, :, i] = p.deltays_final.reshape(fsize)
			ds.correls_max[:, :, i] = p.correls_max.reshape(fsize)
			ds.num_errors[i] = len(p.errors.keys())

			for error in list(set(p.errors.values())):
				error_count = sum([err == error for err in p.errors.values()])
				if error in ds.error_counts:
					ds.error_counts[error] += error_count
				else:
					ds.error_counts[error] = error_count

			# print(f"Running NaN fraction {i}: {np.sum(np.isnan(ds.deltaxs.data[:,:,:i])) / ds.deltaxs.data[:,:,:i].size}\n")
		except AttributeError:
			# print("AttributeError with", i)
			continue
		except ValueError:
			print("ValueError with", i)
			continue



	# Save dataset to file
	ds.attrs["error_counts"] = json.dumps(ds.error_counts)
	ds.to_netcdf(folder / "combined_piv.nc")
	print(f"Combined results saved to {folder}/combined_piv.nc")

	nanfraction = np.isnan(ds.deltaxs.data).sum() / ds.deltaxs.data.size
	print(f"NaN fraction = {nanfraction * 100:.2f}%")

	if delete:
		for file in tqdm(pivfiles,desc="Deleting individual files"):
			os.remove(file)

	return ds

