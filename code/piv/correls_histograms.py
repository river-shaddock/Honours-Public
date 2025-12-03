import piv_tools
from piv_tools.util import get_params
import numpy as np
import matplotlib.pyplot as plt
import xarray as xr
from theory.moment_balance import *
from pathlib import Path
from tqdm.auto import tqdm


exps = [
	"exp301",
	"exp302",
	"exp303",
	"exp303_B",
	"exp303_C",
	"exp303_D",
	"exp303_E",
]


plt.figure(figsize=(8,6))


for exp_id in tqdm(exps):
	ds = piv_tools.util.get_combined(exp_id)
	# h = ds.correls_max.plot.hist(ax=None,bins=100, density=True, range=(0, 1), histtype="step", label=exp_id, cumulative=True)
	h,xb = np.histogram(ds.correls_max, bins=200, density=False, range=(0, 1))
	plt.plot((xb[1:] + xb[:-1]) / 2, np.cumsum(h[::-1])[::-1]/ds.correls_max.size,label=exp_id)

plt.xlabel("correls_max threshold")
plt.ylabel("fraction of cells")

plt.ylim(0,None)

plt.legend()

plt.savefig("../../figurescorrels_histograms.pdf",bbox_inches="tight")