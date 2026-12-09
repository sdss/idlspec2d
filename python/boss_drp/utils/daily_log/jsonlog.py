from boss_drp import daily_dir
from boss_drp.field import Field

from pathlib import Path


def get_logjson(run2d, field, mjd, mjd1d=None, epoch=False, custom=None, var=False, healpix=None):

    status_dir =  Path(daily_dir) / 'logs'/ 'Status_logs' / f'{run2d}'
    if custom:
        status_dir = status_dir / f'{custom}'
    elif epoch:
        status_dir = status_dir / 'epoch'
    else:
        status_dir = status_dir / 'daily'
    mjd_s = mjd1d if mjd1d is not None else mjd
    mjd_grp = '{:0>3d}XX'.format(int(mjd_s)//100)
    status_dir = status_dir / mjd_grp / mjd_s 
    if healpix:
        field = healpix
    logjson = status_dir / f'status_{field}-{mjd}.json'
    if mjd1d is not None:
        logjson = status_dir / f'status_{field}-{mjd}_{mjd1d}.json'
    return logjson
