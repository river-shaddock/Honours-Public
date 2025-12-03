import numpy as np
from PIL import Image
import os
from tqdm.auto import tqdm
from scipy.ndimage import gaussian_filter
from pathlib import Path
from .util import get_params, get_boundary_data
from pathlib import Path

# class SubtractBackground:
# 	def __init__(self,bgpath):
# 		assert os.path.isfile(bgpath), "background file does not exist"
# 		self.bg = np.asarray(Image.open(bgpath),dtype=np.int16)

# 	def calcul(self,tuple_image_path):
# 		path, im = tuple_image_path
# 		return (im.astype(np.int16) - self.bg).clip(0,255).astype(np.uint8)

# def generate_bg(exp_id,sigma=3,skip=10):
# 	print("Generating background image")
# 	params = get_params(exp_id)
# 	path = Path(params["path"])
# 	series = params["topology"]["series"]

# 	if "ind_start" in series and "ind_end" in series:
# 		images = [path / "images" / f"frame{i:05d}.jpg" for i in
# 		          range(series["ind_start"], series["ind_stop"], series["ind_step"])]
# 	else: # do all images
# 		images = list((path / "images").glob("*.jpg"))
# 	bg = None
# 	for img in tqdm(images[::skip]):
# 		im = np.asarray(Image.open(img),dtype=np.float32)
# 		if bg is not None:
# 			bg += gaussian_filter(im, sigma=sigma)
# 		else:
# 			bg = gaussian_filter(im, sigma=sigma)
# 	bg /= len(images[::skip])
# 	bgim = Image.fromarray(np.uint8(np.clip(bg,0, 255)), 'L')
# 	bgim.save(path / params["folder"] / "bg.png")



class Shift:
	def __init__(self,deltax0,start,step):
		if deltax0 % 2 != 0:
			raise ValueError("deltax0 must be even")
		self.deltax0 = deltax0
		self.start = start
		self.step = step

	def calcul(self,tuple_image_path):
		path, im = tuple_image_path
		path = Path(path)
		imnum = int(path.stem.replace("frame",""))
		if (imnum - self.start) % self.step == 0:
			return np.roll(im, int(self.deltax0/2), axis=1)
		else:
			return np.roll(im, -int(self.deltax0/2), axis=1)


class ShiftAndMask:
	def __init__(self,deltax0,start,step,exp_id):
		if deltax0 % 2 != 0:
			raise ValueError("deltax0 must be even")
		self.deltax0 = deltax0
		self.start = start
		self.step = step
		self.bdy_df = get_boundary_data(exp_id)

	def calcul(self,tuple_image_path):
		path, im = tuple_image_path
		path = Path(path)
		fnum = int(path.stem.replace("frame",""))
		bdy_y = self.bdy_df[self.bdy_df.frame == fnum].bdy_rolling.values[0]
		im[:int(bdy_y),:] = 0
		if (fnum - self.start) % self.step == 0:
			return np.roll(im, int(self.deltax0/2), axis=1)
		else:
			return np.roll(im, -int(self.deltax0/2), axis=1)