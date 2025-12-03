import yaml
from pathlib import Path
from fluidimage.piv import Topology
import json
import pandas as pd
from imageio.v3 import imread
import xarray as xr
import re
import numpy as np

def get_params(exp_id):
	params_path = Path("~/honours/code/params").expanduser()
	search_results = list(params_path.glob(f"**/{exp_id}.yaml"))
	if len(search_results) != 1:
		raise ValueError(f"Expected one params file for exp_id {exp_id}, found {len(search_results)}")
	with open(search_results[0]) as stream:
		return yaml.safe_load(stream)



def make_topology_params(exp_id,savinghow="recompute"):
	topology_params = Topology.create_default_params()
	topology_defaults = get_params("topology_defaults")
	params = get_params(exp_id)

	topology_params.series.path = f"{params["path"]}/images/frame*"

	for category in topology_defaults:
		for p in topology_defaults[category]:
			if isinstance(topology_defaults[category][p], dict):
				for q in topology_defaults[category][p]:
					topology_params[category][p][q] = topology_defaults[category][p][q]
			else:
				topology_params[category][p] = topology_defaults[category][p]

	for category in params["topology"]:
		for p in params["topology"][category]:
			topology_params[category][p] = params["topology"][category][p]

	topology_params.saving.path = f"{params["path"]}/{params["folder"]}"
	topology_params.saving.how = savinghow

	# if params["subtract_background"]:
	# 	topology_params.preproc.im2im = "piv_tools.preproc.SubtractBackground"
	# 	bgpath = f"{params["path"]}/{params["folder"]}/bg.png"
	# 	topology_params.preproc.args_init = (bgpath,)

	return topology_params


def get_combined(exp_id: str) -> xr.Dataset:
	params = get_params(exp_id)
	ds = xr.open_dataset(Path(params["path"]) / params["folder"] / "combined_piv.nc").assign_attrs(exp_id=exp_id)
	if "error_counts" in ds.attrs:
		ds.attrs["error_counts"] = json.loads(ds.attrs["error_counts"])
	return ds

def get_brightness(exp_id : str) -> pd.DataFrame:
	return pd.read_csv(Path(get_params(exp_id)["path"]) / "brightness.csv", names=["frame", "brightness"])

def get_boundary_data(exp_id):
	return pd.read_csv(Path(get_params(exp_id)["path"]) / "boundary_data.csv")

def get_frame(exp_id, frame):
	params = get_params(exp_id)
	return imread(Path(params["path"]) / "images" / f"frame{frame:05d}.jpg")

def get_frame_cropped(exp_id, frame):
	params = get_params(exp_id)
	im = imread(Path(params["path"]) / "images" / f"frame{frame:05d}.jpg")
	strcrop = params["topology"]["mask"]["strcrop"]
	crop = [int(c) for c in re.split(":|, ", strcrop)]
	return im[crop[0]:crop[1], crop[2]:crop[3]], crop

def get_scale_2d(pivc):
	scales = pd.read_csv(Path("~/honours/code/params/scales_2d.csv").expanduser())
	sc = scales[scales["pivc"] == pivc]
	return sc["sx"].values, sc["sy"].values

def get_homography(pivc):
	return np.loadtxt(Path(f"~/honours/code/params/transforms/{pivc}.csv").expanduser(),delimiter=",")
