import os
import piv_tools
from pathlib import Path
import numpy as np

dd_exps = ["dd01","dd02a","dd02b","dd02c","dd03a","dd03b","dd03c","dd04","dd05","dd06a","dd06b","dd06c","dd07","dd08","dd09","dd10","dd11","dd12","dd13"]

for exp_id in dd_exps:
	print(f"Checking {exp_id}")
	try:
		piv_tools.get_params(exp_id)
		print("Params file accessible")
	except Exception as e:
		print("Params file not accessible")

	path = Path(f"/Volumes/sammy/river/piv/{exp_id}")
	if os.path.exists(path / "bdy_data.npz"):
		print("Boundaries computed")
	elif os.path.exists(path / "boundaries.npz"):
		print("Boundaries computed")
		os.rename(path / "boundaries.npz", path / "bdy_data.npz")
	else:
		print("Boundaries not computed")

	if os.path.exists(path / "A"):
		print("Some PIV computed")
	elif os.path.exists(path / "python"):
		print("Some PIV computed")
		os.rename(path / "python", path / "A")
	else:
		print("No PIV computed")

	try:
		params = piv_tools.get_params(exp_id)
		ycutoff = int(params["topology"]["mask"]["strcrop"].split(':')[0])
		bdy_data = np.load(path / "bdy_data.npz")
		popt = bdy_data["popt"]
		y_min = popt[2] - abs(popt[0])
		if ycutoff <= y_min:
			print(f"Boundary contained in domain ({ycutoff} < {y_min:.2f})")
		else:
			print(f"Boundary not contained in domain: recompute PIV with top boundary < {y_min:.2f}")
	except:
		print("Can't check boundary")


	print("")