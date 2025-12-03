from imageio.v3 import imread
from tqdm.auto import tqdm
from .util import get_params
from pathlib import Path

def compute_brightness(exp_id):
	params = get_params(exp_id)
	path = Path(params["path"])
	files = sorted((path / "images").glob("frame*"))

	print("Computing brightnesses")
	brightness = {}
	for f in tqdm(files):
		fnum = int(f.stem.strip("frame"))
		brightness[fnum] = imread(f).mean()

	with open(path / "brightness.csv", "w") as b:
		for key,value in sorted(brightness.items()):
			b.write(f"{key},{value}\n")