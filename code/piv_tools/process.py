import os
os.environ["OMP_NUM_THREADS"] = "1"
from fluidimage.piv import Topology
from pathlib import Path
import logging
from .util import get_params, make_topology_params
from .brightness import compute_brightness
from .combine import combine_piv

import argparse


def piv_process(exp_id,nb_max_workers,delete=True):

	print("-"*80)
	print(f"Processing {exp_id}")

	params = get_params(exp_id)
	path = Path(params["path"])
	folder = params["folder"]

	if not os.path.exists(path / folder):
		os.makedirs(path / folder)

	logger = logging.getLogger(__name__)
	logging.basicConfig(filename=path / folder / "process.log",level=logging.INFO, format="%(asctime)s %(message)s",
	                    datefmt="%Y-%m-%d %H:%M:%S")
	logger.info(f"nb_max_workers: {nb_max_workers}")

	if not os.path.isfile(path / "brightness.csv"):
		logger.info("Generating brightness.csv")
		compute_brightness(exp_id)
	else:
		logger.info("Brightness already generated")

	# if params["subtract_background"]:
	# 	if not os.path.isfile(path / folder / "bg.png"):
	# 		logger.info("Generating bg.png")
	# 		generate_bg(exp_id)
	# 	else:
	# 		logger.info("bg.png already generated")

	logger.info("Runing topology")
	params_piv = make_topology_params(exp_id, savinghow="recompute")
	topology = Topology(params_piv, logging_level="debug",nb_max_workers=nb_max_workers)
	topology.compute()

	logger.info("Finished topology, combining files")
	combine_piv(exp_id,delete=delete)

	logger.info("All done")

if __name__ == "__main__":
	parser = argparse.ArgumentParser()
	parser.add_argument("exp_id", nargs="+", help="Experiment ID")
	parser.add_argument("--nb_max_workers", type=int, help="Number of workers to use")
	parser.add_argument("--nodelete",action="store_true",help="If true, do not delete files")
	args = parser.parse_args()

	print("Experiments to process",args.exp_id)

	for exp_id in args.exp_id:
		piv_process(exp_id,args.nb_max_workers,delete=not args.nodelete)

	# OMP_NUM_THREADS=1 python -m piv_tools.process dd17.B dd18.B dd19.B --nb_max_workers 2
	# OMP_NUM_THREADS=1 python -m piv_tools.process exp302_2d_gaussian2 --nb_max_workers 2

	# OMP_NUM_THREADS=1 python -m piv_tools.process exp302_2d_gaussian exp302_2d_gaussian2 exp302_centroid exp302_no_subpix --nb_max_workers 2
# OMP_NUM_THREADS=1 python -m piv_tools.process exp303_150 --nb_max_workers 2 --nodelete

# OMP_NUM_THREADS=1 python -m piv_tools.process --nb_max_workers 2 --nodelete dd07

# OMP_NUM_THREADS=1 python -m piv_tools.process --nb_max_workers 2 dd12_t1 dd12_t2 dd12_t3
