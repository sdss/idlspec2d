#!/usr/bin/env python3
import boss_drp
from boss_drp.Config import config
from boss_drp.utils.splog import splog
from boss_drp.utils import (match, load_env)
from boss_drp.field import Field
from boss_drp.utils import jdate
from boss_drp.utils.targetflags_meta import get_TargetingFlags_meta
try:
    import sdssdb
    from boss_drp.database import orm
    nodb=False
except ModuleNotFoundError:
    sdssdb = None
    orm = None
    nodb=True
from sdss_semaphore.targeting import TargetingFlags

import numpy as np
from os import getenv, makedirs
import os.path as ptt
import sys
from astropy.table import Table, vstack
import astropy.time
import argparse
from collections import OrderedDict
from pydl.pydlutils import yanny
from pydl.pydlutils import sdss
from subprocess import getoutput
from datetime import date
from glob import glob
from tqdm import tqdm
import time


maskbitfile = ptt.join(getenv("IDLUTILS_DIR"),"data","sdss","sdssMaskbits.par")
sdss.set_maskbits(maskbits_file=maskbitfile)

idlspec2dVersion = boss_drp.__version__

plan_fill = {'TARGID':-1,      'FMJD_LIST':'', 'CATALOGID_LIST':-1,
             'FIELDS_LIST':-1, 'MJD_LIST':-1,  'EPOCH_COMBINE': -1}
plan_dtyp = {'TARGID':int,      'FMJD_LIST':object, 'CATALOGID_LIST': int,
            'FIELDS_LIST':int,  'MJD_LIST':int ,    'EPOCH_COMBINE': int}


def clean_nones(array):
    if array is not None:
        if isinstance(array, (list, tuple, np.ndarray)):
            array = np.asarray(array).tolist()
            while None in array:
                array.remove(None)
        if isinstance(array,(float,int,str)):
            array= np.asarray(array)
        if len(array) == 0:
            array = None
        else:
            array = np.asarray(array)
    return(array)

def read_SPALL(topdir, run2d, cartons=None, catalogids=None, program=None,
                use_catid=False, use_firstcarton=False, usedb=False, generation='sdss-v'):
    """
    Read in spall file and filter to only preserve targets matching criteria
    """
    splog.log('Reading spAll')
    if ptt.exists(ptt.join(topdir, run2d, 'summary','daily','spAll-'+run2d+'.fits.gz')):
        spAll = Table.read(ptt.join(topdir, run2d, 'summary','daily', 'spAll-'+run2d+'.fits.gz'), 1)
    elif ptt.exists(ptt.join(topdir, run2d, 'spAll-'+run2d+'.fits.gz')):
        spAll = Table.read(ptt.join(topdir, run2d, 'spAll-'+run2d+'.fits.gz'), 1)
    elif ptt.exists(ptt.join(topdir, run2d, 'spAll-'+run2d+'.fits')):
        spAll = Table.read(ptt.join(topdir, run2d, 'spAll-'+run2d+'.fits'), 1)
    else:
        splog.log(ptt.join(topdir, run2d, 'summary','daily','spAll-'+run2d+'.fits')+' is missing')
        exit()
    sel = spAll.copy()
    selected = Table()
    
    program = clean_nones(program)
    cartons = clean_nones(cartons)
    catalogids = clean_nones(catalogids)

    _, _, sem_opts = get_TargetingFlags_meta(survey = generation)

    if program is not None:
        selected = Table()
        for prog in program:
            selected = vstack([selected,sel[np.where(match(np.char.decode(spAll['PROGRAMNAME'].data), prog))[0]]])
        sel = selected.copy()
    if cartons is not None:
        if use_firstcarton:
            selected = Table()
            for carton in cartons:
                selected = vstack([selected,sel[np.where(match(np.char.decode(spAll['FIRSTCARTON'].data), carton))[0]]])
            sel = selected.copy()
        else:
            if nodb:
                splog.info('Reverting to useDB = False')
                usedb = False
            if usedb:
                orm.targetdb.database.set_profile(boss_drp.database_profile)
                CartonToTarget = orm.targetdb.CartonToTarget
                Target = orm.targetdb.Target
                Carton = orm.targetdb.Carton
                selected = Table()
                catids = []
                for carton in tqdm(cartons,desc='Carton',position=1, leave=False, disable=True):
                    carton = carton.replace('*','')
                    tp = CartonToTarget.select(Target.catalogid).join(Carton).switch().join(Target)\
                                       .where(Carton.carton.contains(carton)).dicts() #.limit(1000)
                    for t in tqdm(tp, desc='Carton2targ', position=2, leave=False,disable=True):
                        catids.append(t['catalogid'])
                catids = list(set(catids))
                mask = np.in1d(sel['CATALOGID'].data, catids)
                selected = sel[np.where(mask)]
                sel = selected.copy()
            else:
                check_cartons = []
                flags = TargetingFlags(sel['SDSS5_TARGET_FLAGS'].data, **sem_opts)
                for carton in cartons:
                    idx = np.where(match(flags.all_carton_names,carton))[0]
                    check_cartons.extend(np.asarray(flags.all_carton_names)[idx].tolist())
                masks = None
                for carton in check_cartons:
                    tm = flags.in_carton_name(carton)
                    if masks is None:
                        masks = tm
                    else:
                        masks = [any(tup) for tup in zip(masks, tm)]
                sel = sel[masks]
                selected = sel
    if catalogids is not None:
        selected = Table()
        cid_col = 'CATALOGID' if use_catid is True else 'SDSS_ID'
        for catid in catalogids:
            selected = vstack([selected, sel[np.where(sel[cid_col] == int(catid))[0]]])
    if len(selected) > 0:
        selected['FMJD']=np.char.add(np.char.add(np.char.zfill(selected['FIELD'].data.astype(str),6), '-'),selected['MJD'].astype(str))
    return(selected)


def mjd_filter(spAll, mjd=None, mjdrange = None):
    """
    Filters spAll lines to the mjds and/or mjd range probvided
    """
    selected=Table()
    mjd = clean_nones(mjd)
    if mjdrange == [None, None]:
        mjdrange = None
    if mjd is not None or mjdrange is not None:
        splog.log('Filtering MJDs')

    if mjd is not None:
        for mj in mjd:
            selected = vstack([selected, spAll[np.where(spAll['MJD'] == int(mj))[0]]])
        spAll=selected.copy()

    if mjd is not None: 
        if isinstance(mjd, (list,tuple,np.ndarray)):
            spAll = spAll[np.where(np.isin(spAll['mjd'].data, [int(m) for m in mjd]))[0]]
        else:
            spAll = spAll[np.where(spAll['mjd'].data == int(mjd))[0]]
    if mjdrange is not None:
        if not isinstance(mjdrange[0], (list,tuple)):
            mjdrange = [mjdrange]
        else:
            mask = np.zeros(len(spAll), dtype=bool)
        for lo, hi in mjdrange:
            mask |= (spAll["mjd"] >= lo) & (spAll["mjd"] <= hi)
        spAll = spAll[mask]


    return(spAll)

import numpy as np
from astropy.table import Table

def _pad_variable_length_column(col_values, fill_value, dtype):
    """
    Turn a list of 1D sequences into a 2D padded ndarray.
    """
    values = list(col_values)
    if not values:
        return np.empty((0, 0), dtype=dtype)

    max_len = max(len(np.atleast_1d(v)) for v in values)
    out = np.full((len(values), max_len), fill_value, dtype=dtype)

    for i, v in enumerate(values):
        arr = np.asarray(v, dtype=dtype)
        out[i, :len(arr)] = arr

    return out

def build_plan_numpy(spAll, use_catid=False, coadd_mjdstart=None):
    """
    NumPy-first version of build_plan.

    Optimizations:
      - no astropy sorting/grouping in the hot path
      - one global NumPy lexsort by [cid_col, MJD]
      - contiguous group slicing
      - final Table created once
    """
    splog.log("Building spplan_target")

    cid_col = "CATALOGID" if use_catid else "SDSS_ID"

    # Pull the columns once
    cid_all = np.asarray(spAll[cid_col])
    keep = cid_all != -999
    if not np.any(keep):
        splog.info("No Valid TARGETS")
        return None

    cid = np.asarray(spAll[cid_col])[keep]
    mjd = np.asarray(spAll["MJD"])[keep]
    fmjd = np.asarray(spAll["FMJD"], dtype=object)[keep]
    field = np.asarray(spAll["FIELD"])[keep]

    # Only keep catalog-id columns that actually exist
    catid_cols = [c for c in spAll.colnames if c.startswith("CATALOGID")]

    # Sort once by target id, then by MJD within target
    order = np.lexsort((mjd, cid))
    cid = cid[order]
    mjd = mjd[order]
    fmjd = fmjd[order]
    field = field[order]

    # Group boundaries where the target id changes
    changes = np.flatnonzero(cid[1:] != cid[:-1]) + 1
    starts = np.r_[0, changes]
    stops = np.r_[changes, len(cid)]

    # Pre-extract CATALOGID* arrays once
    catid_arrays = {cc: np.asarray(spAll[cc])[keep][order] for cc in catid_cols}

    targid_list = []
    fmjd_list = []
    fields_list = []
    mjd_list = []
    catalogid_list = []
    epoch_list = []

    for s, e in tqdm(zip(starts, stops), total=len(starts), desc=f"Building {cid_col} Plan", position=2, disable=False):
        catid = cid[s]
        mjds = mjd[s:e]

        # Already sorted by MJD within group because of lexsort
        epoch = mjds[-1]

        if coadd_mjdstart is not None and epoch < int(coadd_mjdstart):
            splog.log(f"Skipping {catid} (EPOCH_COMBINE={epoch} < {coadd_mjdstart})")
            continue

        targid_list.append(catid)
        fmjd_list.append(fmjd[s:e])
        fields_list.append(field[s:e])
        mjd_list.append(mjds)
        epoch_list.append(epoch)

        # Order does not matter, so a set is fine
        catids = {
            x
            for cc in catid_cols
            for x in catid_arrays[cc][s:e]
            if x is not None
        }
        catalogid_list.append(list(catids))

    if not targid_list:
        splog.info("No Valid TARGETS")
        return None

    # Build final table once
    plan = Table(
        {
            "TARGID": targid_list,
            "FMJD_LIST": fmjd_list,
            "FIELDS_LIST": fields_list,
            "MJD_LIST": mjd_list,
            "CATALOGID_LIST": catalogid_list,
            "EPOCH_COMBINE": epoch_list,
        }
    )

    # Pad variable-length list columns once at the end
    for col in ["FMJD_LIST", "FIELDS_LIST", "MJD_LIST", "CATALOGID_LIST"]:
        plan[col] = _pad_variable_length_column(plan[col], plan_fill[col], plan_dtyp[col])

    plan["FMJD_LIST"] = plan["FMJD_LIST"].astype(str)
    plan = mod_epoch(plan)
    return plan

def mod_epoch(plan):
    epochs = np.sort(np.unique(plan['EPOCH_COMBINE'].data))
    EPOCH_COMBINE = plan['EPOCH_COMBINE']
    for i, ec in enumerate(epochs):
        idx = np.where(plan['EPOCH_COMBINE'].data == ec)[0]
        if len(idx) <= 10:
            if i + 1 == len(epochs):
                splog.log(f'Dropping EPOCH_COMBINE={ec}')
                EPOCH_COMBINE[idx] = 0
            else:
                EPOCH_COMBINE[idx] = epochs[i+1]
    plan['EPOCH_COMBINE'] = EPOCH_COMBINE
    idx = np.where(plan['EPOCH_COMBINE'].data != 0)[0]
    plan = plan[idx]
    return(plan)

def write_plan(name, plan, topdir, run2d, run1d, mjd_start, mjd_end, coadd_mjdstart = None,
               clobber=False, rerun1d=False, use_catid=False, obs=None):
    """
    Write plan to file
    """
    cid_col = 'CATALOGID' if use_catid is True else 'SDSS_ID'
    fc = Field(topdir, run2d, name, custom_name=name, custom = True)
    planfile = ptt.join(fc.dir(),'spPlanCustom-'+name+'-'+jdate.astype(str)+'.par')
    makedirs(ptt.dirname(planfile), exist_ok=True)
    plan.meta=OrderedDict({'NAME':             name                   +"  # Name of Custom Coadd",
                           'RUN2D':            run2d                  +"  # Run2d Version",
                           'RUN1D':            run1d                  +"  # Run1d Version",
                           'idlspec2dVersion': idlspec2dVersion       +"  # Version of idlspec2d when building plan file",
                           #'idlutilsVersion':  idlutilsVersion        +"  # Version of idlutils when building plan file",
                           'Rerun_RUN1D':      str(rerun1d)           +"  # 1D anylsis of Custom Coadd",
                           'Date':time.strftime("%m/%d/%Y-%H:%M",time.localtime())+"  # Date of creation",
                           'CreateMJD' :       jdate.astype(str)      +"  # MJD of creation",
                           'MJD_range':  '-'.join([str(mjd_start),str(mjd_end)])    +"  # Range of MJDs available",
                           'TARGID':           cid_col                +"  # TARGID column maps to "+cid_col,
                           'MJD':              jdate.astype(str)      +"  # MJD of Coadd",
                           'N_MJDs':           str(len(np.unique(plan['EPOCH_COMBINE']))) +"  # Number of Unique MJDs"
                           })
    if obs is not None:
        plan.meta['OBS'] = obs.upper()+"  # Observatory of Coadd"
    if coadd_mjdstart is not None:
        plan.meta['MJDSTART'] = coadd_mjdstart +"  # First Coadd MJD to include "
    if ptt.exists(planfile):
        if clobber is False:
            splog.info('WARNING: Will not over-write plan file: ' + ptt.basename(planfile))
            return
        else:
            splog.info('WARNING: Over-writing plan file: ' + ptt.basename(planfile))
    else:
        splog.info('Writing plan file '+ ptt.basename(planfile))
    plan.convert_unicode_to_bytestring()
    yanny.write_table_yanny(plan, planfile,tablename='COADDPLAN', overwrite=clobber)
    return

def CustomCoadd(name, topdir, run2d, run1d, cartons=None, catalogids=None, obs=None,
                clobber=False, logfile=False, mjd=None, mjdrange = None, 
                program=None, rerun1d=False, use_catid=False, use_firstcarton=False,
                coadd_mjdstart = None,usedb=False, generation = 'sdss-v'):
    """
    Run a CustomCoadd Schema
    """
    splog.open(logfile=logfile)
    if logfile is not None: splog.log('Log File '+ptt.basename(logfile)+' opened '+time.ctime())

    if topdir is None: topdir = getenv('BOSS_SPECTRO_REDUX')
    if run2d is None: run2d = getenv('RUN2D')
    if run1d is None: run1d = getenv('RUN1D')

    spAll = read_SPALL(topdir, run2d, cartons=cartons, catalogids=catalogids,
                        program=program, use_catid=use_catid,
                        use_firstcarton = use_firstcarton,
                        usedb = usedb, generation=generation)
    spAll = mjd_filter(spAll, mjd=mjd, mjdrange=mjdrange)
    spAll = zwarn_filter(spAll)
    if obs is not None:
        spAll = obs_filter(spAll, obs)
    if len(spAll) == 0:
        splog.log(f'No Targets matching {name}')
        return


    mjdstart = None
    mjdend = None
    if mjdrange is not None:
        if isinstance(mjdrange[0], (list,tuple)):
            for mjdr in mjdrange:
                if (mjdr[0] is not None) and (mjdstart is None):
                    mjdstart = mjdr[0]
                elif (mjdr[0] is not None):
                    if mjdstart > mjdr[0]:
                        mjdstart = mjdr[0]
                elif mjdr[0] is None:
                    mjdstart = None
                if (mjdr[1] is not None) and (mjdend is None):
                    mjdend = mjdr[1]
                elif (mjdr[1] is not None):
                    if mjdend < mjdr[1]:
                        mjdend = mjdr[1]
                elif mjdr[1] is None:
                    mjdend = None
        else:
            mjdstart, mjdend = mjdrange

    if mjdstart is None:
        mjdstart = np.min(spAll['MJD'].data)
    if mjdend is None:
        mjdend = np.max(spAll['MJD'].data)
    if mjd is not None:
        mjdstart = mjdend = mjd
    plan = build_plan_numpy(spAll, use_catid=use_catid, coadd_mjdstart = coadd_mjdstart)
    if plan is not None:
        write_plan(name, plan, topdir, run2d, run1d, mjdstart, mjdend,clobber=clobber,
                    rerun1d=rerun1d, use_catid=use_catid, obs=obs,
                    coadd_mjdstart=coadd_mjdstart)
                
    splog.close()
    return

def obs_filter(spAll, obs):
    splog.log(f'Filtering to {obs} observations')
    idx = np.where(np.char.upper(spAll['OBS'].data.astype(str)) == obs.upper())[0]
    return(spAll[idx])

def zwarn_filter(spAll):
    splog.log('Filtering with ZWARNING (UNPLUGGED,BAD_TARGET,NODATA)')
    #idx = np.where(spAll['ZWARNING'].data < 128)[0]
    mask = sdss.sdss_flagval('ZWARNING',['UNPLUGGED','BAD_TARGET','NODATA'])
    idx = (spAll['ZWARNING'] & mask) == 0
    return(spAll[idx])


def get_key(fp):
    filename = ptt.splitext(ptt.basename(fp))[0]
    return(int(filename.split('-')[-1]))



def batch():
    """
    Batch Build all Schema provided by the coaddfile
    """

    topdir = config.pipe['general.BOSS_SPECTRO_REDUX']
    run2d = config.pipe['general.RUN2D']
    run1d = config.pipe['general.RUN1D']
    obs = config.pipe['fmjdselect.obs']
    clobber = config.pipe['Clobber.clobber_plan']
    logfile = config.pipe['plan.custom.customplan_logfile']
    coadd_mjdstart = config.pipe['plan.custom.coadd_mjdstart']
    usedb = config.pipe['plan.custom.usedb']
    name = config.pipe['customSettings.custom_name']
    DR = config.pipe['plan.custom.DR']
    use_catid = config.pipe['plan.custom.use_catid']
    use_firstcarton = config.pipe['plan.custom.use_firstcarton']
    coaddfile = config.pipe['customSettings.schema_file']
    if coaddfile is None:
        coaddfile = ptt.join(topdir,run2d,'fields','SDSSV_BHM_COADDS.par')

    if orm is not None:
        if 'sdssv' in coaddfile.lower():
            orm.swap(release='sdss5')
        elif 'sdss6' in coaddfile.lower():
            orm.swap(release='sdss6')
        else:
            usedb = False
    else:
        usedb = False
    COADDS = yanny.read_table_yanny(coaddfile, 'SCHEMA')
    generation = COADDS.meta.get('SDSS_GEN','SDSS-V').lower()
    COADDS.convert_bytestring_to_unicode()

    COADDS = COADDS[np.where(COADDS['ACTIVE'] == 1)[0]]
    
    COADDS['MJD'] = COADDS['MJD'].astype(object)
    MJDs = COADDS['MJD']
    MJDs[np.where(MJDs.data == '')[0]] = None
 
    COADDS['PROGRAM'] = COADDS['PROGRAM'].astype(object)
    PROGRAM = COADDS['PROGRAM']
    PROGRAM[np.where(PROGRAM.data == '')[0]] = None
    
    COADDS['SDSS_ID'] = COADDS['SDSS_ID'].astype(object)
    CATID = COADDS['SDSS_ID']
    CATID[np.where(CATID.data == '')[0]] = None
 
    if name is not None:
        COADDS = COADDS[np.where(match(COADDS['NAME'].data, name))[0]]
        for coadd in COADDS:
            run1Schema(Table(coadd), topdir, run2d, run1d, DR=coadd['DR'], obs=obs,
                       clobber=clobber, logfile=logfile, #use_catid=bool(coadd['USE_CATID']),
                       #use_firstcarton=bool(coadd['USE_FIRSTCARTON']),
                       coadd_mjdstart = coadd_mjdstart, usedb=usedb, generation = generation)
    else:
        run1Schema(COADDS, topdir, run2d, run1d, DR=DR, clobber=clobber,
                   logfile=logfile, _use_catid=use_catid, obs=obs,
                   _use_firstcarton=use_firstcarton, coadd_mjdstart = coadd_mjdstart,
                   usedb=usedb, generation = generation)
    return
    
    
def run1Schema(COADDS, topdir, run2d, run1d, DR=False, clobber=False, logfile=None,
              _use_catid=False, _use_firstcarton=None, obs=None,
              coadd_mjdstart = None, usedb=False, generation = 'sdss-v'):
    """
    Run all Schema provided by the coaddfile
    """
    if DR:
        for coadd in tqdm(COADDS[np.where(COADDS['DR'] == 1)[0]], desc='DR Coadd',position=0, leave=False, disable=True):
            tqdm.write(str(coadd))
            name = coadd['NAME']
            if obs is not None:
                name = name+'_'+obs
            if _use_firstcarton is None:
                use_firstcarton = bool(coadd['USE_FIRSTCARTON'])
            else:
                use_firstcarton = _use_firstcarton
            if _use_catid is None:
                use_catid = bool(coadd['USE_CATID'])
            else:
                use_catid = _use_catid
            CustomCoadd(name, topdir, run2d, run1d, cartons=coadd['CARTON'],
                        catalogids=coadd['SDSS_ID'], logfile=logfile, mjd=None,
                        mjdrange=None, clobber=clobber, obs=obs,
                        rerun1d=coadd['RERUN1D'], use_catid=use_catid,
                        use_firstcarton=use_firstcarton, generation=generation,
                        coadd_mjdstart = coadd_mjdstart, usedb=usedb)
    COADDS = COADDS[np.where(COADDS['DR'] == 0)[0]]
    if len(COADDS) == 0:
        splog.info('No Matching Schema')
        return

    for coadd in tqdm(COADDS, desc='Coadd',position=0, leave=False, disable=True):
        tqdm.write(str(coadd))
        afc = Field(topdir, run2d, '*')
        name = coadd['NAME']
        fc = Field(topdir, run2d, name, custom = True, custom_name=name)
        if _use_firstcarton is None:
            use_firstcarton = bool(coadd['USE_FIRSTCARTON'])
        else:
            use_firstcarton = _use_firstcarton
        if _use_catid is None:
            use_catid = bool(coadd['USE_CATID'])
        else:
            use_catid = _use_catid
        if clean_nones(clean_nones(coadd['MJD'].data)) is None:
            if obs is not None:
                name = name+'_'+obs
            if not clobber:
                frun2ds = glob(ptt.join(fc.dir(),'spPlanCustom-'+name+'-?????.par'))
            else:
                frun2ds = []
            if len(frun2ds) == 0:
                frun2ds = glob(ptt.join(afc.dir(), 'spPlan2d-*.par'))
                mjds = [int(ptt.basename(x).split('-')[-1].split('.')[0]) for x in frun2ds]
                if min(mjds) + coadd['CADENCE'] < max(mjds):
                    mjdstart = min(mjds)
                    mjdend = mjdstart+coadd['CADENCE']
            else:
                mjds = [int(ptt.basename(x).split('-')[-1].split('.')[0]) for x in frun2ds]
                mjdstart = max(mjds)+1
                mjdend = mjdstart+coadd['CADENCE']
            mjdrange = [mjdstart, mjdend]
            if  jdate.astype(int) > mjdend:
                CustomCoadd(name, topdir, run2d, run1d, cartons=coadd['CARTON'], catalogids=coadd['CATID'],
                            logfile=logfile, mjd=None, mjdrange = mjdrange, clobber=clobber,
                            rerun1d=coadd['RERUN1D'], use_catid=use_catid, obs=obs,
                            use_firstcarton=use_firstcarton, generation=generation,
                            coadd_mjdstart = coadd_mjdstart, usedb=usedb)
        else:
            name = coadd['NAME']
            if obs is not None:
                name = name+'_'+obs
            frun2ds = glob(ptt.join(fc.dir(), 'spPlanCustom-'+name+'-?????.par'))
            if not clobber:
                mjds = [int(ptt.basename(x).split('-')[-1].split('.')[0]) for x in frun2ds]
            else:
                mjds = []
            if len(mjds) > 0: continue
            
            mjds = clean_nones(clean_nones(coadd['MJD'].data))
            if mjds is None:
                mjds = []
            if len(mjds) > 0:
                if max(mjds) > jdate.astype(int): continue
            CustomCoadd(name, topdir, run2d, run1d, cartons=coadd['CARTON'], catalogids=coadd['CATID'],
                        logfile=logfile, mjd=coadd['MJD'], mjdrange=None, clobber=clobber,
                        rerun1d=coadd['RERUN1D'], use_catid=use_catid, obs=obs,
                        use_firstcarton=use_firstcarton, generation=generation,
                        coadd_mjdstart = coadd_mjdstart, usedb=usedb)
    return
        

########################
