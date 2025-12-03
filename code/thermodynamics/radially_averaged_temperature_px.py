import xarray as xr
import numpy as np
from pathlib import Path
from tqdm.auto import tqdm
import thermal_utils as tu #type:ignore


exp_ids = [
    "dd08",
    "exp204",
    "exp205",
    "exp206",
    "exp207",
    "exp208",
    "exp209",
    "exp210",
    "exp211",
    "exp212",
    "exp301",
    "exp302",
    "exp303",
    "exp304",
    "exp305",
    "exp306",
    "exp308",
    # "empty01",
    # "thermalcontrol01",
    # "thermalcontrol02"
]

n_bins = 300
bins = np.linspace(0, 150, n_bins+1)
r_bins = 0.5 * (bins[1:] + bins[:-1])


def temp_by_radius(ds):
    X, Y = np.meshgrid(ds.x, ds.y)
    R = np.sqrt(X**2 + Y**2)
    theta = np.arctan2(Y, X)
    mask = ~((theta >= 0) & (theta <= np.pi/2))
    idx = np.argsort(R[mask])
    bin_idx = np.digitize(R[mask][idx], bins)

    temp_binned = np.zeros((ds.t.size, len(bins)-1))
    for i in range(len(ds.t)):
        temp = ds.Temperature.isel(t=i).values[mask][idx]
        for j in range(len(bins)-1):
            mask_bin = bin_idx - 1 == j
            if mask_bin.any():
                temp_binned[i,j] = temp[mask_bin].mean()
            else:
                temp_binned[i,j] = np.nan
                
    return temp_binned
    

for exp_id in tqdm(exp_ids,position=0):

    info = tu.get_exp_info(exp_id)

    ds_exp_up = tu.get_flir_dataset(exp_id, centre='auto_up')
    ds_exp_down = tu.get_flir_dataset(exp_id, centre='auto_down')

    radial_average_temp_up = temp_by_radius(ds_exp_up)
    radial_average_temp_down = temp_by_radius(ds_exp_down)

    ds = xr.Dataset(
        data_vars={
            'up': (['t', 'radius'], radial_average_temp_up),
            'down': (['t', 'radius'], radial_average_temp_down)
        },
        coords={
            't': ds_exp_up.t.values,
            'radius': ('radius', r_bins)
        },
    )

    ds["combined"] = ds.up.copy()
    ds["combined"][ds_exp_up.exp_time_min >= 0,:] = ds.down[ds_exp_up.exp_time_min >= 0,:]

    ds["radius"].attrs['units'] = 'px'
    ds["t"].attrs['units'] = 's'
    for var in ['up', 'down', 'combined']:
        ds[var].attrs['units'] = '°C'

    path = Path(f"/volumes/sammy/river/flir/{exp_id}")

    ds.to_netcdf(path / "00radial_temperature.nc")

    ds_exp_up.close()
    ds_exp_down.close()