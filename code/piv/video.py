import os
import cv2
from glob import glob
from tqdm import tqdm
import pandas as pd
from piv_tools import *

exp_id = "exp303"
piv_offset = 0
path = f"/Volumes/sammy/river/piv/{exp_id}"
video_name = f"{path}/video.mp4"


font = cv2.FONT_HERSHEY_SIMPLEX

images = sorted(glob(f"{path}/images/frame*.jpg"))[::2]
frame = cv2.imread(images[0])
height, width, layers = frame.shape

if not os.path.exists(f"{path}/brightness.csv"):
	compute_brightness(exp_id)

brightness = pd.read_csv(f"{path}/brightness.csv",names=["frame","brightness"])

video = cv2.VideoWriter(video_name,cv2.VideoWriter.fourcc(*'mp4v'),30,(width,height))
for image in tqdm(images):
	img = cv2.imread(image)
	framenum = int(os.path.basename(image).strip('frame').strip('.jpg'))
	b = brightness[brightness["frame"] == framenum]["brightness"].values[0]
	if (b < 6) or (b > 200):
		continue
	cv2.putText(img,f"Frame {framenum:05d}",(50,100),font,2,(255,255,255),3,cv2.LINE_AA)
	t = framenum / 25 + piv_offset
	sign = "+" if t >= 0 else "-"
	t_abs = abs(t)
	tm = int(t_abs // 60)
	ts = int(round(t_abs % 60))
	cv2.putText(img, f"t = {sign}{tm:02d}:{ts:02d}", (50, 200),font,2,(255,255,255),3,cv2.LINE_AA)

	video.write(img)

cv2.destroyAllWindows()
video.release()

