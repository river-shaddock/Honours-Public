import matplotlib.pyplot as plt
import matplotlib.animation as animation
import xarray as xr

exp_id = "exp211"
offset_min = -31

ds = xr.open_dataset(f"/Volumes/sammy/river/flir/{exp_id}/experiment_data.nc")

fig, ax = plt.subplots()

im = ax.imshow(ds.Temperature.isel(t=0).values,vmin=-10,vmax=10,cmap='Spectral_r')
cb = fig.colorbar(im, ax=ax, orientation="horizontal",shrink=0.6,label="Temperature (°C)")

ax.set_xticks([])
ax.set_yticks([])
txt = ax.text(0.05, 0.9, f"{offset_min:.1f} min", fontsize=14,transform=ax.transAxes,family='monospace')

fig.tight_layout()


def update(frame):
	im.set_data(ds.Temperature.isel(t=frame).values)
	txt.set_text(f"{ds.t.isel(t=frame).values/60 + offset_min:.1f} min")
	return im, txt

ani = animation.FuncAnimation(fig, update, frames=ds.t.size)

ani.save(f"/Volumes/sammy/river/flir/{exp_id}/anim.mp4", fps=15)
