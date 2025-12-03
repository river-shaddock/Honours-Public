from pathlib import Path
import xarray as xr
import pandas as pd
import os
import numpy as np

DEFAULT_CENTRE = (151.2, 136) # in px

PERSPEX_RADIUS_PX = 86.25
PERSPEX_RADIUS_WORLD = 239.5  # in mm

SCALE_FACTOR = PERSPEX_RADIUS_WORLD / PERSPEX_RADIUS_PX  # mm/px



def get_flir_dataset(
        exp_id, 
        offset=True, 
        scaled=False, 
        with_time=False, 
        centre=DEFAULT_CENTRE, 
        modify_temp=False,
        scale_factor=None,
        filter_empty=True,
        filter_transitional=True,
    ):
    path = get_path(exp_id)
    ds = xr.open_dataset(path / "experiment_data.nc",chunks={})
    ds.coords['i'] = ('t', np.arange(ds.t.size)+1)
    ds = add_times(ds, exp_id)
    if centre == 'auto_up':
        info = get_exp_info(exp_id)
        centre = (info['centre_x_up'], info['centre_y_up'])
    elif centre == 'auto_down':
        info = get_exp_info(exp_id)
        centre = (info['centre_x_down'], info['centre_y_down'])
    if scaled:
        if scale_factor is None:
            scale_factor = SCALE_FACTOR
        elif scale_factor == 'auto':
            info = get_exp_info(exp_id)
            scale_factor = compute_scale_factor(info)
        ds['x'] = (ds.x - centre[0]) * scale_factor
        ds['y'] = (ds.y - centre[1]) * scale_factor
        ds.attrs['scale_factor'] = scale_factor
    elif offset:
        ds['x'] = ds.x - centre[0]
        ds['y'] = ds.y - centre[1]
    
    if modify_temp:
        factor = 273.15 / (273.15 - 1.15)
        ds['Temperature_orig'] = ds.Temperature.copy()
        # ds['Temperature'] = (ds.Temperature_orig + 273.15) * factor - 273.15
        ds['Temperature'] = ds.Temperature_orig * factor + 273.15 * (factor - 1)

    invalid_indexes = [int(f.stem.replace("pic","")) for f in list((path / '012invalid').glob("pic*.jpg"))]
    if filter_empty:
        invalid_indexes += [int(f.stem.replace("pic","")) for f in list((path / '010empty').glob("pic*.jpg"))]
    if filter_transitional:
        invalid_indexes += [int(f.stem.replace("pic","")) for f in list((path / '011transitional').glob("pic*.jpg"))]
    
    if invalid_indexes:
        if sorted(invalid_indexes)[0] == 0:
            invalid_indexes = sorted(invalid_indexes)[1:]
        # ds = ds.drop_isel(t=np.array(invalid_indexes)-1)
        ds = ds.where(~ds.i.isin(np.array(invalid_indexes)-1), other=np.nan)

    return ds


def get_radial_temperature(
        exp_id, 
        scaled=False, 
        align=False,
        modify_temp=False,  
        scale_factor=None,
        filter_empty=True,
        filter_transitional=True,
        filter_water_occluded=False
    ):
    path = get_path(exp_id)
    ds = xr.open_dataset(path / "00radial_temperature.nc")
    ds.coords['i'] = ('t', np.arange(ds.t.size)+1)
    ds = add_times(ds, exp_id)
    if modify_temp:
        factor = 273.15 / (273.15 - 1.15)
        for var in ['up', 'down', 'combined']:
            ds[var] = (ds[var] + 273.15) * factor - 273.15
    if scaled:
        if scale_factor is None:
            scale_factor = SCALE_FACTOR
        elif scale_factor == 'auto':
            info = get_exp_info(exp_id)
            scale_factor = compute_scale_factor(info)
        ds['radius_px'] = ds.radius
        ds['radius'] = ds.radius * scale_factor
        ds['radius'].attrs['units'] = 'mm'
        if align:
                info = get_exp_info(exp_id)
                r_raised = info['diam_raised'] / 2
                r_lowered = info['diam'] / 2
                temp_up = ds.up[ds.exp_time_min.data < 0,:].data.copy()
                temp_up_ds = xr.DataArray(
                    temp_up,
                    dims=['t','radius'],
                    coords={
                        't': ds.t[ds.exp_time_min < 0].data,
                        'radius': ds.radius.data * r_lowered / r_raised
                    }
                ).interp(radius=ds.radius)
                ds['aligned'] = ds.combined.copy()
                ds['aligned'][ds.exp_time_min.data < 0,:] = temp_up_ds
    

    invalid_indexes = [int(f.stem.replace("pic","")) for f in list((path / '012invalid').glob("pic*.jpg"))]
    if filter_empty:
        invalid_indexes += [int(f.stem.replace("pic","")) for f in list((path / '010empty').glob("pic*.jpg"))]
    if filter_transitional:
        invalid_indexes += [int(f.stem.replace("pic","")) for f in list((path / '011transitional').glob("pic*.jpg"))]
    
    if invalid_indexes:
        if sorted(invalid_indexes)[0] == 0:
            invalid_indexes = sorted(invalid_indexes)[1:]
        
        ds = ds.where(~ds.i.isin(np.array(invalid_indexes)), other=np.nan)

    if filter_water_occluded:
        water_occluded_indexes = [int(f.stem.replace("pic","")) for f in list((path / '013water_occluded').glob("pic*.jpg"))]
        if align:
            ds['aligned'][ds.i.isin(np.array(water_occluded_indexes)).values, ds.radius > info['diam']/2] = np.nan
        else:
            ds = ds.where(~ds.i.isin(np.array(water_occluded_indexes)), other=np.nan)

    return ds


def add_times(ds, exp_id):
    start_time = get_starttime(exp_id)
    exp_table = pd.read_csv("/Users/rivershaddock/Honours/code/params/exp_table.csv")
    dropindex = exp_table['flir drop index'].loc[exp_table.exp_id == exp_id].values[0].astype(int)
    exp_time = pd.to_timedelta(ds.t.values, unit='s') - pd.to_timedelta(ds.t[dropindex-1].values, unit='s')
    ds = ds.assign_coords(
        exp_time=('t', exp_time),
        exp_time_min=('t', exp_time / pd.Timedelta(1,'m')),
        time=('t', start_time + exp_time)
    )
    return ds


def get_path(exp_id):
    return Path(f"/volumes/sammy/river/flir/{exp_id}")

def get_starttime(exp_id):
    path = get_path(exp_id)
    f0 = list(path.glob("**/pic00000.jpg"))[0]
    return pd.to_datetime(
        os.path.getmtime(f0), 
        unit='s', 
        utc=True
    ).tz_convert('Australia/Sydney').tz_localize(None)

def get_exp_time_zero(exp_id):
    path = get_path(exp_id)
    info = get_exp_info(exp_id)
    dropindex = int(info['flir drop index'])
    fdrop = list(path.glob(f"**/pic{dropindex:05d}.jpg"))[0]
    return pd.to_datetime(
        os.path.getmtime(fdrop), 
        unit='s', 
        utc=True
    ).tz_convert('Australia/Sydney').tz_localize(None)


def get_exp_info(exp_id):
    exp_table = pd.read_csv("/Users/rivershaddock/Honours/code/params/exp_table.csv")
    for pos in ['up', 'down']:
        exp_table.loc[pd.isnull(exp_table[f'centre_x_{pos}']), f'centre_x_{pos}'] = DEFAULT_CENTRE[0]
        exp_table.loc[pd.isnull(exp_table[f'centre_y_{pos}']), f'centre_y_{pos}'] = DEFAULT_CENTRE[1]
    info = exp_table.loc[exp_table.exp_id == exp_id].to_dict(orient='records')[0]
    return info


def compute_thickness(info):
    rho_ice = 918 * 1000  # g/m^3
    vol = info['m1'] / rho_ice
    return vol / (np.pi * (info['diam']/2 * 1e-3)**2) * 1000  # in mm

def compute_scale_factor(info):
    thickness = compute_thickness(info)  # in mm
    if pd.isna(thickness):
        thickness = 60
        print(f"Warning: thickness for {info['exp_id']} is NaN, defaulting to {thickness} mm.")
    above_water = thickness - 10
    perspex_radius_px_adj = PERSPEX_RADIUS_PX  + above_water * PERSPEX_RADIUS_PX / 2e3
    return PERSPEX_RADIUS_WORLD / perspex_radius_px_adj  # mm/px


