#!/usr/bin/env python3
from boss_drp import idlspec2d_dir, favicon
from boss_drp.field import field_to_string, Field
from boss_drp.utils import match as wwhere
from boss_drp.utils import (grep, get_lastline, merge_dm,
                            jdate, retry, path_to_html, get_dm)
from boss_drp.utils.merge_dm import to_astropy_hdu
from boss_drp.post import plot_sky_targets, plot_sky_locations
from boss_drp.utils.splog import splog
from boss_drp.summary import summary_names, fieldlist_name
from boss_drp.oplimits import color2hex, oplimits
from boss_drp.utils.parquet.write import write_parquet
from boss_drp.utils.parquet.schema import Schema
from boss_drp.utils.lock import lock, unlock
from boss_drp.field.fieldquality import fieldquality
from boss_drp.field.generations import generations
import os
import os.path as ptt
import numpy as np
from pydl.pydlutils.yanny import yanny, read_table_yanny
from pydl.pydlutils import sdss
from astropy.io import fits
from astropy.table import Table, Column, unique
from glob import glob
import time
import matplotlib
matplotlib.use('agg')
from jinja2 import Template
from pathlib import Path
import pyarrow as pa
import warnings

# this version does not
# - remove partial epochs
# - allow purge of partial
# - check for aborted combines

chunkdata = None
pulic_plate_data = None
spPlatelistMessage =False
try:
    sdss.set_maskbits(maskbits_file=ptt.join(os.getenv("IDLUTILS_DIR"),"data","sdss","sdssMaskbits.par"))
except:
    splog.log('Environmental Varable IDLUTILS_DIR must be set')
    exit()

def getquality(row, dereddened_sn2=False, rawsn2=False):
    field = Field(fieldlist_name.basehtml, row['RUN2D'], row['FIELD'],
                  epoch=fieldlist_name.epoch)
    sfield = field.field_str
    plotsn = ptt.join(field.dir(), 'spSN2d-'+sfield+'-'+str(row['MJD'])+'.pdf')
    if not ptt.exists(plotsn):
        plotsn = plotsn.replace('.pdf','.ps')
    plotsn = ptt.join(ptt.relpath(field.dir(), ptt.dirname(fieldlist_name.name)), ptt.basename(plotsn))
    plotsn = path_to_html(plotsn)
    row['PLOTSN'] = '<a href="'+plotsn+'">SNPLOT</a>'
    row['FIELDQUALITY'] = ''
    
    
    NEXP_B1 = row['NEXP_B1'] if 'NEXP_B1' in row else 0
    NEXP_R1 = row['NEXP_R1'] if 'NEXP_R1' in row else 0
    NEXP_B2 = row['NEXP_B2'] if 'NEXP_B2' in row else 0
    NEXP_R2 = row['NEXP_R2'] if 'NEXP_R2' in row else 0
    
    SN2_G1 = row['SN2_G1'] if 'SN2_G1' in row else 0
    SN2_I1 = row['SN2_I1'] if 'SN2_I1' in row else 0
    SN2_G2 = row['SN2_G2'] if 'SN2_G2' in row else 0
    SN2_I2 = row['SN2_I2'] if 'SN2_I2' in row else 0
 
    dered = True if ('DERED_SN2_G1' in row) or ('DERED_SN2_G2' in row) else False
    DERED_SN2_G1 = row['DERED_SN2_G1'] if 'DERED_SN2_G1' in row else 0
    DERED_SN2_I1 = row['DERED_SN2_I1'] if 'DERED_SN2_I1' in row else 0
    DERED_SN2_G2 = row['DERED_SN2_G2'] if 'DERED_SN2_G2' in row else 0
    DERED_SN2_I2 = row['DERED_SN2_I2'] if 'DERED_SN2_I2' in row else 0

    mag15 = True if ('SN2_G1_15' in row) or (SN2_G2_15 in row) else False
    SN2_G1_15 = row['SN2_G1_15'] if 'SN2_G1_15' in row else 0
    SN2_I1_15 = row['SN2_I1_15'] if 'SN2_I1_15' in row else 0
    SN2_G2_15 = row['SN2_G2_15'] if 'SN2_G2_15' in row else 0
    SN2_I2_15 = row['SN2_I2_15'] if 'SN2_I2_15' in row else 0

    nexps = np.array([NEXP_B1,NEXP_R1,NEXP_B2,NEXP_R2])
    valid = np.where(nexps !=0)[0]
    valid_spb = np.where([NEXP_B1,NEXP_B2])[0]
    valid_spr = np.where([NEXP_R1,NEXP_R2])[0]
    
    if len(valid) != 0:
        nexp_min = min(nexps[valid])
        nexp_max = max(nexps[valid])
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message="All-NaN slice encountered", category=RuntimeWarning)
            fieldsn2 = np.array([SN2_G1,SN2_I1,SN2_G2,SN2_I2])
            row['FIELDSN2'] = np.nanmin(fieldsn2[valid])
            
            deredsn2 = np.array([DERED_SN2_G1,DERED_SN2_I1,DERED_SN2_G2,DERED_SN2_I2])
            if dered:
                row['DEREDSN2'] = np.nanmin(deredsn2[valid])
            else:
                row['DEREDSN2'] = np.nan            

            fieldsn2_15 = np.array([SN2_G1_15, SN2_G2_15, SN2_I1_15, SN2_I2_15])
            if mag15:
                row['MAG15_FIELDSN2'] = np.nanmin(fieldsn2_15[valid])
            else:
                row['MAG15_FIELDSN2'] = np.nan

        sn2b = np.array([SN2_G1,SN2_G2])
        sn2r = np.array([SN2_I1,SN2_I2])
        if dereddened_sn2:
            sn2b = np.array([DERED_SN2_G1,DERED_SN2_G2])
            sn2r = np.array([DERED_SN2_I1,DERED_SN2_I2])
        
        min_sn2_b = min(sn2b[valid_spb]) if len(valid_spb) != 0 else 0
        min_sn2_r = min(sn2r[valid_spr]) if len(valid_spr) != 0 else 0


        sn2b_15 = np.array([SN2_G1_15,SN2_G2_15])
        sn2r_15 = np.array([SN2_I1_15,SN2_I2_15])
        
        min_sn2_b_15 = min(sn2b_15[valid_spb]) if len(valid_spb) != 0 else 0
        min_sn2_r_15 = min(sn2r_15[valid_spr]) if len(valid_spr) != 0 else 0

    else:
        min_sn2_b = min_sn2_r = min_sn2_b_15 = min_sn2_r_15 = 0
    iqual = 2

    
    qualstring = ['bad', 'marginal', 'good']
    if row['FIELDQUALITY'] == '':
        row['FIELDQUALITY'] = qualstring[iqual]

    return(row)

def getoutputs(row, field):
    PLOTS = field.png_dir(row['RUN1D'],row['MJD'], pathbase = fieldlist_name.basehtml)
    PLOTS = ptt.join(ptt.relpath(ptt.dirname(PLOTS), ptt.dirname(fieldlist_name.name)), ptt.basename(PLOTS))
    PLOTS = path_to_html(PLOTS, dir=True)

    DATA  = field.spec_dir(row['MJD'], pathbase = fieldlist_name.basehtml)
    DATA = ptt.join(ptt.relpath(ptt.dirname(DATA), ptt.dirname(fieldlist_name.name)), ptt.basename(DATA))
    DATA = path_to_html(DATA, dir=True)
    
    row['PLOTS'] = '<a href="'+PLOTS+'">PLOTS</a>'
    row['DATA'] = '<a href="'+ DATA+ '">DATA</a>'
    return(row)
    
def get_chunkinfo(row):
    global chunkdata
    if chunkdata is None:
        chunkfile = ptt.join(os.getenv('PLATELIST_DIR'), 'platePlans.par')
        try:
            chunkdata = Table(yanny(chunkfile)['PLATEPLANS'])
        except:
            splog.log('Empty or missing platePlans.par file')
            chunkdata = None
            return(row)
    cinfo = chunkdata[np.where(chunkdata['plateid'] == int(row['FIELD']))[0]][0]
    row['SURVEY'] = cinfo['survey']
    row['PROGRAMNAME'] = cinfo['programname']
    row['CHUNK'] = cinfo['chunk']
    row['FILEID'] = cinfo['tileid']
    row['DESIGNS'] = str(cinfo['designid'])
    row['RACEN'] = cinfo['raCen']
    row['DECCEN'] = cinfo['decCen']
    row['EPOCH'] = cinfo['epoch']
    row['FIELD_CADENCE'] = 'Plates'
    row['CHUNKHTML'] = '<a href="https://platedesign.sdss.org/runs/'+cinfo['chunk']+'/'+cinfo['chunk']+'.html">'+cinfo['chunk']+'</a>'
    return(row)



def read_spec1d(row, field_class):#path, fieldfile):
    spZfile     = ptt.join(field_class.dir(), row['RUN1D'],
                            'spZbest-'+row['FIELD']+'-'+row['MJD']+'.fits')
    spDiag1dlog = ptt.join(field_class.dir(), row['RUN1D'],
                            'spDiag1d-'+row['FIELD']+'-'+row['MJD']+'.log')
    if ptt.exists(spZfile):
        strmjd = str(row['MJD']).strip()
        run2d = row['RUN2D']
        run1d = row['RUN1D']
        
        try:
            zans = Table(fits.getdata(spZfile, 1))
            plug = Table(fits.getdata(field_class.spField,5))
        except:
            zans = None
            plug = None
            pass
        if zans is not None:

            objclass = np.char.strip(np.char.upper(zans['CLASS'].data))
            objtyp = np.char.strip(np.char.upper(plug['OBJTYPE'].data))
            # Use the ZWARNING flag if it exists to identify SKY or UNKNOWN.
            if 'ZWARNING' in zans.columns:
                zwarning = zans['ZWARNING'].data
            else:
                zwarning = np.zeros(len(zans), dtype=int)
            qsky = (zwarning & 1) != 0
            row['N_GALAXY']  = len(np.where((objclass == 'GALAXY')   & (zwarning == 0) & 
                                            (objtyp != 'SPECTROPHOTO_STD') & (objtyp != 'SKY'))[0])
            row['N_QSO']     = len(np.where((objclass == 'QSO')      & (zwarning == 0) &
                                            (objtyp != 'SPECTROPHOTO_STD') & (objtyp != 'SKY'))[0])
            row['N_STAR']    = len(np.where((objclass == 'STAR')     & (zwarning == 0) & 
                                            (objtyp != 'SPECTROPHOTO_STD') & (objtyp != 'SKY'))[0])
            row['N_STD']     = len(np.where((objtyp   == 'SPECTROPHOTO_STD'))[0])
            row['N_UNKNOWN'] = len(np.where(((objclass == 'UNKNOWN') & (objtyp != 'SPECTROPHOTO_STD') & 
                                             (objtyp != 'SKY')) | ((zwarning !=0) & (qsky == 0)))[0])
            row['N_SKY']     = len(np.where((objclass == 'SKY') | (qsky == 1))[0])
            row['STATUS1D']  = 'Done'


                
            
            nobj = len(zans)
            target = np.full(nobj,'', dtype=object)
            if int(row['FIELD']) < 15000:
                if 'PRIMTARGET' in np.char.upper(plug.columns):
                    for i in range(nobj):
                        target[i]+=sdss.sdss_flagname('TARGET', plug['PRIMTARGET'], concat = True)+' '
                if 'BOSS_TARGET1' in np.char.upper(plug.columns):
                    for i in range(nobj):
                        target[i]+=sdss.sdss_flagname('BOSS_TARGET1', plug['BOSS_TARGET1'], concat = True)+' '
                if 'EBOSS_TARGET0' in np.char.upper(plug.columns):
                    for i in range(nobj):
                        target[i]+=sdss.sdss_flagname('EBOSS_TARGET0', plug['EBOSS_TARGET0'], concat = True)+' '
                if 'EBOSS_TARGET1' in np.char.upper(plug.columns):
                    for i in range(nobj):
                        target[i]+=sdss.sdss_flagname('EBOSS_TARGET1', plug['EBOSS_TARGET1'], concat = True)+' '
                if 'EBOSS_TARGET2' in np.char.upper(plug.columns):
                    for i in range(nobj):
                        target[i]+=sdss.sdss_flagname('EBOSS_TARGET2', plug['EBOSS_TARGET2'], concat = True)+' '

            for i in range(nobj):
                if target[i] == '': target[i] = zans['CLASS'][i]
            
            # Objects which shouldn't count against the success statistics
            bad_fiber = (sdss.sdss_flagval('ZWARNING', 'LITTLE_COVERAGE') | 
                         sdss.sdss_flagval('ZWARNING', 'UNPLUGGED') | 
                         sdss.sdss_flagval('ZWARNING', 'BAD_TARGET'))
            
            imain = np.where((wwhere(target,'*GALAXY*') | wwhere(target,'*GALAXY_BIG*') | 
                              wwhere(target,'*GALAXY_BRIGHT_CORE*')) & ((zans['ZWARNING_NOQSO'].data & bad_fiber) == 0))[0]
            nmain = len(imain)
            row['N_TARGET_MAIN'] = nmain
            if nmain > 0:
                row['SUCCESS_MAIN'] = (100.0 * len(np.where((zans[imain]['ZWARNING'].data == 0) & 
                                                            wwhere(zans[imain]['CLASS'].data, 'GALAXY*') | 
                                                            wwhere(zans[imain]['CLASS'].data, 'QSO*')))/ nmain)

            ilrg1 = np.where((wwhere(target,'*GALAXY_RED*') | wwhere(target,'*GALAXY_BIG_II*') | 
                              wwhere(target, '*GAL_LOZ*') | wwhere(target, '*LRG')) & 
                              ((zans['ZWARNING_NOQSO'].data & bad_fiber) == 0))[0]
            nlrg1 = len(ilrg1)
            row['N_TARGET_LRG1'] = nlrg1
            if nlrg1 > 0:
                row['SUCCESS_LRG1'] = 100.0 * len(np.where((zans[ilrg1]['ZWARNING_NOQSO'].data == 0) &
                                                            wwhere(zans[ilrg1]['CLASS'].data, 'GALAXY*')))/ nlrg1

            ilrg2 = np.where((wwhere(target,'*GAL_HIZ*') | wwhere(target,'*GAL_CMASS*')) &
                              ((zans['ZWARNING_NOQSO'].data & bad_fiber) == 0))[0]
            nlrg2 = len(ilrg2)
            row['N_TARGET_LRG2'] = nlrg2
            if nlrg2 > 0:
                row['SUCCESS_LRG2'] = 100.0 * len(np.where((zans[ilrg2]['ZWARNING_NOQSO'].data == 0) &
                                                            wwhere(zans[ilrg2]['CLASS'].data, 'GALAXY*')))/ nlrg2

            ielg = np.where((wwhere(target,'*ELG*')) & ((zans['ZWARNING_NOQSO'].data & bad_fiber) == 0))[0]
            nelg = len(ielg)
            row['N_TARGET_ELG'] = nelg
            if nelg > 0:
                row['SUCCESS_ELG'] = 100.0 * len(np.where((zans[ielg]['ZWARNING_NOQSO'].data == 0) &
                                                           wwhere(zans[ielg]['CLASS'].data, 'GALAXY*')))/ nelg
            
            iqso = np.where((wwhere(target,'*QSO*')) & ((zans['ZWARNING'].data & bad_fiber) == 0))[0]
            nqso = len(iqso)
            row['N_TARGET_QSO'] = nqso
            if nqso > 0:
                row['SUCCESS_QSO'] = 100.0 * len(np.where((zans[iqso]['ZWARNING'].data == 0) & wwhere(zans[iqso]['CLASS'].data, 'QSO*')))/ nqso

            if row['STATUS1D'] == 'Done':
                return(row)

    if ptt.exists(spDiag1dlog):
        lastline = get_lastline(spDiag1dlog)
        if 'Successful completion' in lastline:
            #Case where this 1D log file completed, which is not a case that should ever occur
            row['STATUS1D'] = 'FAILED'
        else:
            #Case where this 1D log file isn't completed
            row['STATUS1D'] = 'RUNNING'
    else:
        row['STATUS1D'] = 'Pending'

    return(row)



def publicdata(row):
    global pulic_plate_data
    global spPlatelistMessage
    if pulic_plate_data is None:
        publicfile = ptt.join(os.getenv('SPECLOG_DIR'), 'opfiles', 'spPlateList.par')
        try:
            pulic_plate_data=read_table_yanny(publicfile,'SPPLATELIST')
            pulic_plate_data.convert_bytestring_to_unicode()
    
            #pulic_plate_data = Table(yanny(publicfile)['SPPLATELIST'])
        except:
            if spPlatelistMessage is False:
                splog.log('Empty of missing spPlateList.par file')
                spPlatelistMessage = True
            pulic_plate_data = None
            return(row)
    try:
        match = pulic_plate_data[np.where((pulic_plate_data['plate'].data == int(row['field'])) & 
                                          (pulic_plate_data['mjd'].data == int(row['mjd'])))[0]]
    except:
        match = []
    if len(match) != 0:
        row['PUBLIC'] = match['public'][0]
        row['PLATEQUALITY'] = match['platequality'][0]
        row['QUALCOMMENTS'] = match['qualcomments'][0]
    return(row)


def get_survey(row, fieldfile):
    # get chunck info
    if int(row['FIELD']) < 16000:
        row = get_chunkinfo(row)
    else:
        if 'FIELD_CADENCE' not in row.keys():
            try:
                fmap = fits.getdata(fieldfile.replace('spField','spfibermap'),-1)
                #f"spfibermap-{row['FIELD']}-{row['MJD']}.fits", -1)
                row['FIELD_CADENCE'] = fmap[0]['FIELDCADENCE']
            except:
                fmap = None
                pass
        else:
            fmap = None
    
        if 'FIELD_CADENCE' in row.keys():
            gen = generations.find_generation(fieldid = int(row['FIELD']), mjd=int(row['MJD']),
                                              obs=row['OBSERVATORY'])
            if 'sdssv' in gen:
                if 'bright' in row['FIELD_CADENCE'].lower():
                    row['SURVEY'] = 'mwm-bhm'
                elif 'dark' in row['FIELD_CADENCE'].lower():
                    row['SURVEY'] = 'bhm-mwm'
                if ('dark_174x8' in row['FIELD_CADENCE'].lower().replace('_no_apogee_skies','') or
                    'dark_100x8' in row['FIELD_CADENCE'].lower().replace('_no_apogee_skies','')):
                    row['PROGRAMNAME'] = 'FPS-RM'
                elif 'PROGRAMNAME' not in row:
                    row['PROGRAMNAME'] = 'FPS'
                    # if 'OBSMODE' in row:
                    #     obsmode = row['OBSMODE']
                    #     if obsmode is not None:
                    #         for mode, name in [('cluster','cluster'),
                    #                         ('mc','mc'),
                    #                         ('dark_faint','DarkFaint'),
                    #                         ('dark_monit','DarkMonit'),
                    #                         ('dark_plane','DarkPlane'),
                    #                         ('bright','bright'),
                    #                         ('rm','rm')]:
                    #             if mode in obsmode.lower():
                    #                 row['PROGRAMNAME'] = f'FPS-{name}'
                    #                 break
                    # elif 'DESIGN_MODE' in row:
                    #     dm = row['DESIGN_MODE']
                    #     if dm is not None:
                    #         for mode, name in [('cluster','cluster'),
                    #                         ('mc','mc'),
                    #                         ('dark_faint','DarkFaint'),
                    #                         ('dark_monit','DarkMonit'),
                    #                         ('dark_plane','DarkPlane'),
                    #                         ('bright','bright'),
                    #                         ('rm','rm')]:
                    #             if mode in dm.lower():
                    #                 row['PROGRAMNAME'] = f'FPS-{name}'
                    #                 break
                
            if 'commissioning' in gen:
                if 'PROGRAMNAME' in row.keys():
                    if row['PROGRAMNAME'] == '':
                        row['PROGRAMNAME']  = 'FPS-COMMISSIONING'
                else:
                    row['PROGRAMNAME']  = 'FPS-COMMISSIONING'
                if 'SURVEY' in row.keys():
                    if row['SURVEY'] == '':
                        row['SURVEY']  = 'Commissioning'
                else:
                    row['SURVEY']  = 'Commissioning'
                if row['FIELD_CADENCE'] == '':
                    row['FIELD_CADENCE'] = 'Commissioning'
                
            if 'sdss6' in gen:
                if 'bright_double' in row['FIELD_CADENCE'].lower():
                    row['SURVEY'] = 'HGE-DUE'
                elif 'bright' in row['FIELD_CADENCE'].lower():
                    row['SURVEY'] = 'DUE-HGE'
                elif 'dark' in row['FIELD_CADENCE'].lower():
                    row['SURVEY'] = 'DUE'
                if ('dark_100x8' in row['FIELD_CADENCE'].lower()):
                    row['PROGRAMNAME'] = 'FPS-RM'
                else:
                    row['PROGRAMNAME'] = 'FPS'     
                    if 'FIELD_CADENCE' in row:
                        fc = row['FIELD_CADENCE']
                        if fc is not None:
                            for mode, name in [('bright_double','HGE'),
                                               ('bright_sparse','YSO'),
                                               ('bright_dense','seismo'),
                                               ('bright_25x','binaries'),
                                               ('bright_12x4','binaries'),
                                               ('bright_40x','clusters'),
                                               ('dark_100x8', 'rm'),
                                               ('bright','bright'),
                                               ('dark_1x4','trigger'),
                                               ('dark','dark')]:
                                if mode in fc:
                                    row['PROGRAMNAME'] = f'FPS-{name}'
                                    break


    if 'DESIGN_VERS' not in row.keys():
        try:
            if fmap is None:
                fmap = fits.getdata(fieldfile.replace('spField','spfibermap'),-1)
            row['DESIGN_VERS'] = fmap[0]['DESIGN_VERS']
        except:
            pass

    return(row)


def get_DesignMode(field_class, row): #path,plan,row):
    designMode = []

    path = field_class.dir()
    if fieldlist_name.epoch:
        path = ptt.join(path,'..')
        
    for plan2d in field_class.plan2d:
        if not ptt.exists(ptt.join(path,plan2d)):
            continue
        yp2d = yanny(ptt.join(path,plan2d))
        hdr = yp2d.new_dict_from_pairs()
        mjd = hdr['MJD']
        field = hdr['fieldname']
        spFibermap = 'spfibermap-'+field_to_string(field)+'-'+str(mjd)+'.fits'
        if ptt.exists(ptt.join(path,spFibermap)):
            try:
              with fits.open(ptt.join(path,spFibermap)) as hdul:
                for i, ext in enumerate(hdul[1].data['EXTNAME']):
                    en = (ext.replace('.par','').replace('plPlugMapM-','')
                                               .replace('confSummaryF-','')
                                               .replace('confSummary-',''))
                    if en in field_class.configIDs:
                        try:
                            designMode.append(hdul[1].data['DESIGN_MODE'][i])
                        except Exception as e:
                            print(e)
                            pass
            except:
              splog.warning(f'Error Reading {ptt.join(path,spFibermap)}')
              pass
    if len(designMode) == 0:
        row['DESIGN_MODE'] = ''
    else:
        designMode = np.unique(np.asarray(designMode))
        if len(designMode) > 1:
            row['DESIGN_MODE'] = 'mixed_mode'
        else:
            row['DESIGN_MODE'] = designMode[0]
    return(row)
        

def get_2d_status(field_class, row):#path,plan,row):

    yplan = yanny(ptt.join(field_class.dir(),field_class.plancomb))
    hdr = yplan.new_dict_from_pairs()
    try:
        row['OBSERVATORY'] = hdr['OBS']
    except:
        if yplan['SPEXP']['name'][0][0].astype(str).split('-')[1] in ['b2','r2']:
            row['OBSERVATORY'] = 'LCO'
        else:
            row['OBSERVATORY'] = 'APO'
    planlist = hdr['planfile2d']
    planlist = planlist.replace("'","").split(' ')
    logfile2d = []  # list of 2d log files that exists
    mjdlist = []
    statusdone = False
    statusrun  = False
    statusmissing = False
    st = []
    if fieldlist_name.epoch:
        path = ptt.join(field_class.dir(),'..')
    else:
        path = field_class.dir()
        
    field_class.plan2d = planlist
    field_class.configIDs = yplan['SPEXP']['mapname'].astype(str)
    for plan2d in planlist:
        if not ptt.exists(ptt.join(path,plan2d)):
            statusmissing = True
            st.append(0)
            continue
        yplan_2d = yanny(ptt.join(path, plan2d))
        hdr_2d = yplan_2d.new_dict_from_pairs()
        mjdlist.append(hdr_2d['MJD'])
        thislogfile = plan2d.replace('spPlan2d', 'spDiag2d').replace('.par','.log')
        if ptt.exists(ptt.join(path,thislogfile)):
            logfile2d.append(thislogfile)
            lastline = get_lastline(ptt.join(path,thislogfile))
            if 'Successful completion' in lastline:
                #case where this 2d log file is completed
                statusdone = True
                st.append(1)
            else:
                #case where this wd log file is not completed
                statusrun = True
                st.append(0)
        else:
            #case where this 2d log file is missing
            statusmissing = True
            st.append(0)
    row['MJDLIST'] = ' '.join(mjdlist)
    if fieldlist_name.epoch:
        if sum(st) >0 and (st[-1] ==1 or int(mjdlist[-1]) < jdate.mjd - 2):
            statusmissing = False
            statusrun = False
        
    if statusmissing:
        row['STATUS2D'] = 'Pending'
    elif statusrun:
        row['STATUS2D'] = 'RUNNING'
    elif statusdone:
        row['STATUS2D'] = 'Done'
    
    if not fieldlist_name.epoch:
        row['EPOCH_TYPE'] = 'Daily'
    elif hdr['MJD'] == hdr['EpochID']:
        row['EPOCH_TYPE'] = 'Complete'
    else:
        try:
            row['EPOCH_TYPE'] = hdr['EpochStatus']
        except:
            row['EPOCH_TYPE'] = 'Unknown'
    return(row)


def get_cols(field_class, Field_list, run2d, run1d, legacy = False, skipcart=None):
    if ptt.exists(field_class.spField):
        thisrun1d = np.unique([ptt.basename(ptt.abspath(x)) for x in glob(ptt.join(ptt.dirname(field_class.spField),'*')+'/')]).tolist()
        for dir_ in ['coadd','extraction','flat_extraction','epoch']:
            if dir_ in thisrun1d:
                thisrun1d.remove(dir_)
        for r1 in thisrun1d:
            row = {}
            if run1d is not None:
                if r1 not in run1d:
                    continue
            row['RUN1D'] = r1
        
            try:
                hdr = fits.getheader(field_class.spField)
            except:
                return get_cols_nospField(field_class, Field_list, run2d, run1d,
                                        legacy = legacy, skipcart=skipcart)
#            hdr = fits.getheader(field_class.spField)

            if skipcart is not None:
                if hdr['CARTID'] in skipcart:
                    continue
            for col in Field_list.columns:
                try:
                    if type(hdr[col]) is str:
                        if len(hdr[col]) == 0: continue
                    row[col] = hdr[col]
                except:
                    continue
            row['RUN2D']         = run2d
            row['N_TOTAL']       = hdr['naxis2']


            for cout, cin, null in [('SN2_G1', 'SPEC1_G', np.nan), ('SN2_R1', 'SPEC1_R', np.nan), ('SN2_I1', 'SPEC1_I', np.nan),
                              ('SN2_G2', 'SPEC2_G', np.nan), ('SN2_R2', 'SPEC2_R', np.nan), ('SN2_I2', 'SPEC2_I', np.nan),
                              ('SN2_G1_15', 'SPEC1_G_15', np.nan), ('SN2_R1_15', 'SPEC1_R_15', np.nan), ('SN2_I1_15', 'SPEC1_I_15', np.nan),
                              ('SN2_G2_15', 'SPEC2_G_15', np.nan), ('SN2_R2_15', 'SPEC2_R_15', np.nan), ('SN2_I2_15', 'SPEC2_I_15', np.nan),
                              ('MOON_FRAC', 'MOONFRAC', np.nan),('FIELD_CADENCE', 'FIELDCAD', ''),('MAPNAME','name',None),
                              ('RACEN', 'RADEG', None), ('DECCEN', 'DECDEG', None), ('EPOCH', 'EQUINOX', None)]:
                try:
                    row[cout] = hdr[cin]
                except:
                    if null is not None:
                        row[cout] = null

            row['STATUSCOMBINE'] = 'Done'

            if legacy:
                row['RACEN']         = hdr['RA']
                row['DECCEN']        = hdr['DEC']
                row['DERED_SN2_G1']  = hdr['SN2EXT1G']
                row['DERED_SN2_R1']  = hdr['SN2EXT1R']
                row['DERED_SN2_I1']  = hdr['SN2EXT1I']
                row['DERED_SN2_G2']  = hdr['SN2EXT2G']
                row['DERED_SN2_R2']  = hdr['SN2EXT2R']
                row['DERED_SN2_I2']  = hdr['SN2EXT2I']

            #get this from the file name since sometimes they are wrong in the file headers
            row['MJD']   = ptt.basename(field_class.spField).replace('.fits','').split('-')[-1]
            row['FIELD'] = ptt.basename(field_class.spField).replace('.fits','').split('-')[-2]
        
            field_class.run2d = row['RUN2D']
            field_class.run1d = row['RUN1D']
            field_class.field = row['FIELD']
            field_class.mjd   = row['MJD']
            field_class.set()
            
            
            


            
            if fieldlist_name.epoch:
                row['STATUS2D'] = 'Done'
            row = get_2d_status(field_class, row)
            row = get_survey(row, field_class.spField)

            row = get_DesignMode(field_class, row)
            if row['STATUS2D'] != 'RUNNING':
                row = read_spec1d(row, field_class)
            elif row['STATUS2D'] != 'Done':
                row['STATUSCOMBINE'] = 'Pending'
                row['STATUS1D'] = 'Pending'
            if row['STATUS1D'] == 'Done':
                row = getoutputs(row, field_class)
            else:
                row['PLOTS'] = ''
                row['DATA']  = ''

            # Determine public data
            row = publicdata(row)
            row = getquality(row)

            for key in list(row.keys()):
                if key not in Field_list.columns:
                    row.pop(key)
            Field_list.add_row(row)
            
        return(Field_list)
    else:
        return get_cols_nospField(field_class, Field_list, run2d, run1d,
                legacy = legacy, skipcart=skipcart)

def best_tile(Field_list):
    splog.log('Checking for best field in each unique tile')
    #----------
    # Decide which fields constitute unique tiles with the required S/N,
    # then set QSURVEY=1.
    # Also insist that PROGNAME='main'.
    Field_list['QSURVEY'] = 0
    # First get the unique list of TILE
    tids = Field_list['TILEID'].data
    surv = np.char.lower(Field_list['SURVEY'].data.astype(str))
    fqual = np.char.lower(Field_list['FIELDQUALITY'].data.astype(str))
    tilelist = np.sort(np.unique(Field_list['TILEID'].data))
    qsurv = Field_list['QSURVEY']
    ibest = None
    indx = None
    for itile in tilelist:
        indx = np.where((tids == itile) &
                        ((fqual == 'good') | (fqual == 'marginal')) &
                        ((surv  == 'bhm-mwm') | (surv  == 'bhm') | (surv  == 'mwm') | (surv  == 'boss')))[0]

        if (len(indx) > 0):
            ibest = np.argmax(Field_list[indx]['FIELDSN2'].data)
            qsurv[indx[ibest]] = 1
    del tids
    del surv
    del fqual
    del tilelist
    del qsurv
    del indx
    try:
        del ibest
    except:
        pass
    return Field_list

    
def get_cols_nospField(field_class, Field_list, run2d, run1d, legacy = False, skipcart=None):
    splog.info(f'{ptt.basename(field_class.spField)} not found, checking intermediate status')
    row={}
    row['RUN2D']         = run2d
    if fieldlist_name.epoch:
        thislogfile = field_class.spField.replace('spField','spPlancombepoch').replace('.fits','.log')
    else:
        thislogfile = field_class.spField.replace('spField','spDiagcomb').replace('.fits','.log')
    if ptt.exists(thislogfile):
        lastline = get_lastline(thislogfile)
        if 'Successful completion' in lastline:
            # case where spcombine completed but we are still missing spfield, 
            # so it must have failed
            row['STATUSCOMBINE'] = 'FAILED'
        else:
            # case where spcombine isn't completed
            abortline =  grep(thislogfile, 'ABORT')
            if abortline:
                row['STATUSCOMBINE'] = 'FAILED'
            else:
                row['STATUSCOMBINE'] = 'RUNNING'
    else:
        # case where spcombine log is missing
        row['STATUSCOMBINE'] = 'Pending'


    row['STATUS1D'] = 'Pending'
    row['DATA'] = ''
    row['PLOTS'] = ''
    row['SN2_G1']        = np.nan
    row['SN2_R1']        = np.nan
    row['SN2_I1']        = np.nan
    row['SN2_G2']        = np.nan
    row['SN2_R2']        = np.nan
    row['SN2_I2']        = np.nan
    row['FBADPIX']       = np.nan
    row['MOON_FRAC']     = np.nan
    row['EXPTIME']       = np.nan
    row['RACEN']         = np.nan
    row['DECCEN']        = np.nan
    row['FIELDSN2']      = np.nan
    row['FIELDQUALITY']  = 'bad'

    #get this from the file name since sometimes they are wrong in the file headers
    row['MJD']   = ptt.basename(field_class.spField).replace('.fits','').split('-')[-1]
    row['FIELD'] = ptt.basename(field_class.spField).replace('.fits','').split('-')[-2]
    row['PLOTSN'] = ''
    
    field_class.run2d = row['RUN2D']
    field_class.run1d = None
    field_class.field = row['FIELD']
    field_class.mjd   = row['MJD']
    field_class.set()
    # Determine public data
    row = publicdata(row)
    row = get_2d_status(field_class, row)
    row = get_survey(row, field_class.spField)
    row = get_DesignMode(field_class, row)

    
    if row['STATUSCOMBINE'] in ['RUNNING']:
        if row['STATUS2D'] == 'RUNNING':
            row['STATUS2D'] = 'FAILED'
            row['STATUSCOMBINE'] = 'Pending'
        else:
            thisrun1d = np.unique([ptt.basename(ptt.abspath(x)) for x in glob(ptt.join(ptt.dirname(field_class.spField),'*')+'/')]).tolist()
            for dir_ in ['coadd','extraction','flat_extraction','epoch']:
                if dir_ in thisrun1d:
                    thisrun1d.remove(dir_)
            for r1 in thisrun1d:
                if run1d is not None:
                    if r1 not in run1d:
                        continue
                    spDiag1dlog = ptt.join(field_class.dir(), r1, 'spDiag1d-'+row['FIELD']+'-'+row['MJD']+'.log')
                    if ptt.exists(spDiag1dlog):
                        row['STATUSCOMBINE'] = 'FAILED'
    elif row['STATUSCOMBINE'] == 'FAILED':
        if row['STATUS2D'] == 'RUNNING':
            row['STATUS2D'] = 'FAILED'
            row['STATUSCOMBINE'] = 'Pending'
            
    #row['RUN2D'] == run2d
        
    for key in list(row.keys()):
        if key not in Field_list.columns:
            row.pop(key)
    Field_list.add_row(row)
    return(Field_list)


def get_key(fp):
    filename = ptt.basename(fp)
    int_part = filename.split('-')[1]
    try:
        return int(int_part)
    except:
        return int(ptt.splitext(int_part)[0])

def fieldlist(create=False, topdir=os.getenv('BOSS_SPECTRO_REDUX'), run2d=[os.getenv('RUN2D')],
              run1d=[os.getenv('RUN1D')], outdir=None, legacy=False, custom=None,
              skipcart=None, basehtml=None, datamodel= None, epoch=False, return_tab=False,
              logfile=None, noplot=False, field=None, mjd=None, debug=False, to_fits = True, 
              abandoned=False, started=False, generation = 'sdss5', **kwrd):

    #This assumes the datamodel for non-SDSSV reductions is passed
    datamodel = get_dm('fieldList_dm.par', path=datamodel, generation=generation)

    if basehtml is None:
        basehtml = topdir if topdir is not None else  os.getenv('BOSS_SPECTRO_REDUX')
    fieldlist_name.basehtml = basehtml


    if run1d is None: 
        run1d = run2d
    if skipcart is not None: 
        skipcart = np.atleast_1d(skipcart).astype(str).tolist()
    run1d = np.atleast_1d(run1d).astype(str).tolist()
    run2d = np.atleast_1d(run2d).astype(str).tolist()
    srun2d = '-'.join(run2d)

    
    fieldlist_name.build(topdir, srun2d, epoch=epoch, custom_name = custom,
                             logfile=logfile, outdir=outdir)
    os.makedirs(fieldlist_name.outdir, exist_ok = True)

    if basehtml is None:
        basehtml = fieldlist_name.outdir
    fieldlist_name.basehtml = basehtml

    # if the create flag not set and the fieldlist file already exists then return the info in that file
    fitsfile = fieldlist_name.name
    if create is True:
        splog.open(logfile = fieldlist_name.logfile, backup=False)
        splog.info(f'Log file {fieldlist_name.logfile} opened '+ time.ctime())

    splog.no_exception = debug
    if ptt.exists(fitsfile) and create is False:
        return(Table(fits.getdata(fitsfile,1)))
    
    Field_list = merge_dm(table=Table(), ext='FIELDLIST', name='FIELDLIST', dm=datamodel).table
    #Field_list = Table(merge_dm(table=Table(), ext = 'FIELDLIST', name = 'FIELDLIST', dm =datamodel).data)
    Field_list.add_column(Column(name='PLOTSN', dtype=object))
    Field_list.add_column(Column(name='DATA', dtype=object))
    Field_list.add_column(Column(name='PLOTS', dtype=object))
    Field_list_cols = Field_list.colnames

    if epoch is not False:
        base = 'spPlancombepoch'
    elif custom is None:
        base = 'spPlancomb'

    field_s = field if field is not None else '*'
    for r2 in run2d:

        field_class = Field(topdir, r2, field_s, epoch=epoch)
        fullfiles = sorted(glob(ptt.join(field_class.dir(), base+'-*.par')), key=get_key)
        nfields = len(fullfiles)
        for ifield, ff in enumerate(fullfiles):
            if (field is not None) and (mjd is not None):
                if f"{field}-{mjd}" not in ff:
                    continue

            field_class.plancomb = ff
            ff = ff.replace('.par','.fits').replace(base, 'spField')
            field_class.spField = ff
            splog.log('Reading '+ff+ f' ({ifield+1}/{nfields})')
            Field_list = get_cols(field_class, Field_list, r2, run1d,legacy=legacy,
                                    skipcart=skipcart)
        del fullfiles
    #TILEID section
    if create:
        if lock(fieldlist_name.parquet, pause=60, niter = 5, logger=splog.log):
            try:
                splog.log(f'Locking {fieldlist_name.parquet} for updating')
                # read in the existing fieldlist and update it with the new info
                if field is not None and mjd is not None:
                    if ptt.exists(fieldlist_name.parquet):
                        Field_list_locked = Table.read(fieldlist_name.parquet)
                        for row in Field_list:
                            idx  = np.where((Field_list_locked['FIELD'] == row['FIELD']) & (Field_list_locked['MJD'] == row['MJD']))[0]
                            if len(idx) > 0:
                                Field_list_locked.remove_rows(idx)
                        for col in Field_list.colnames:
                            if col not in Field_list_locked.colnames:
                                dtype = np.dtype(Field_list[col].dtype)

                                if np.issubdtype(dtype, np.floating):
                                    fill_value = np.nan
                                elif np.issubdtype(dtype, np.integer):
                                    fill_value = -999
                                elif np.issubdtype(dtype, np.bool_):
                                    fill_value = False
                                elif np.issubdtype(dtype, np.str_) or dtype == object:
                                    fill_value = ""
                                else:
                                    splog.error(f"Unsupported dtype: {dtype} for column {col}. dropping this column.")
                                    Field_list.remove_column(col)
                                    Field_list_cols.remove(col)
                                    continue
                                Field_list_locked[col] = np.full(len(Field_list_locked), fill_value, dtype=dtype)
                        for col in Field_list_locked.colnames:
                            if col not in Field_list.colnames:
                                splog.info(f'Removing column {col} from fieldlist')
                                Field_list_locked.remove_column(col)
                                Field_list_cols.remove(col)
                                continue
                            if np.issubdtype(np.dtype(Field_list_locked[col].dtype), np.str_):
                                Field_list_locked.replace_column(col, Field_list_locked[col].astype(object))
                        for row in Field_list:
                            Field_list_locked.add_row({col: row[col] for col in Field_list.colnames})
                        Field_list = Field_list_locked
                        del Field_list_locked
                if 'TILEID' in Field_list.colnames:
                    Field_list = best_tile(Field_list)
                    Field_list = Field_list[Field_list_cols]

                if epoch:
                    if len(Field_list) > 0:
                        if not started:
                            splog.info('Filtering Incomplete (Started) Fields')
                            Field_list = Field_list[Field_list['EPOCH_TYPE'] != 'Started']
                    if len(Field_list) > 0:
                        if not abandoned:
                            splog.info('Filtering Incomplete (Abandoned) Fields')
                            Field_list = Field_list[Field_list['EPOCH_TYPE'] != 'Abandoned']

                write_fieldlist(Field_list, srun2d, datamodel, legacy=legacy, to_fits = to_fits)
                splog.log(f'Unlocking {fieldlist_name.parquet} after writing')
            finally:
                unlock(fieldlist_name.parquet, logger=splog.log)
    elif 'TILEID' in Field_list.colnames:
        Field_list = best_tile(Field_list)
        if (field is not None) and (mjd is not None):
            idx  = np.where((Field_list['FIELD'] == field) & (Field_list['MJD'] == int(mjd)))[0]
            if len(idx) > 0:
                return(Field_list[idx[0]])
 

    if not noplot:
        if not return_tab:
            del Field_list
            Field_list = None
        else:
            Field_list = None
        retry(plot_sky_locations, retries=3, delay=5, logger=splog.log)
        if not ptt.exists(ptt.join(fieldlist_name.outdir,'SDSS2.png')):
            summary_names.set(topdir, srun2d,epoch=epoch, custom=custom)
            retry(plot_sky_targets, retries=3, delay=5, logger=splog.log, nobs=True)
    elif return_tab:
        Field_list = Table.read(fitsfile)
        Field_list.convert_bytestring_to_unicode()
    else:
        Field_list = None
    splog.log('Successful completion of fieldlist at '+ time.ctime())
    if not return_tab:
        splog.close()
    return(Field_list)





def write_fieldlist(Field_list, srun2d, datamodel, legacy=False, to_fits=False):
    cols = {'FIELD':'FIELD','MJD':'MJD','OBSERVATORY':'OBS','PLOTS':'PLOTS','RACEN':'RACEN','DECCEN':'DECCEN',
            'RUN2D':'RUN2D','RUN1D':'RUN1D','DATA':'DATA','FIELDQUALITY':'QUALITY','EXPTIME':'EXPTIME',
            'FIELDSN2':'SN^2','N_GALAXY':'N_gal','N_QSO':'N_QSO','N_STAR':'N_star','N_UNKNOWN':'N_unk',
            'N_SKY':'N_sky','N_STD':'N_std','MOON_FRAC':'MOON_FRAC','SURVEY':'SURVEY','PROGRAMNAME':'PROG',
            'DESIGN_MODE':'DESIGN_MODE',#'DESIGN_VERS':'DESIGN_VERS',
            'FIELD_CADENCE':'FIELD_CADENCE','DESIGNS':'DESIGNS','PUBLIC':'PUBLIC'}
    try:
        html_writer(Field_list, 'fieldlist', srun2d, legacy,
                    order=cols, title = 'SDSS BOSS Spectroscopy {obs} Fields Observed List')
    except:
        time.sleep(60)
        html_writer(Field_list,'fieldlist', srun2d, legacy,
                    order=cols, title = 'SDSS BOSS Spectroscopy {obs} Fields Observed List')
    cols = {'FIELD':'FIELD','MJD':'MJD','OBSERVATORY':'OBS','PLOTS':'PLOTS','RACEN':'RACEN','DECCEN':'DECCEN',
            'RUN2D':'RUN2D','RUN1D':'RUN1D', 'SN2_G1':'SN2_G1','SN2_I1':'SN2_I1','SN2_G2':'SN2_G2',
            'SN2_I2':'SN2_I2','FBADPIX':'Badpix','SUCCESS_QSO':'SUCCESS_QSO','STATUS2D':'2D',
            'STATUSCOMBINE':'Combine','STATUS1D':'1D','PLOTSN':'SNPLOT','MOON_FRAC':'MOON_FRAC',
            'EXPTIME':'EXPTIME','FIELDQUALITY':'QUALITY','FIELD_CADENCE':'FIELD_CADENCE',
            'DESIGN_MODE':'DESIGN_MODE',#'DESIGN_VERS':'DESIGN_VERS',
            'SURVEY':'SURVEY','PROGRAMNAME':'PROG','QUALCOMMENTS':'QUALCOMMENTS'}

    try:
        html_writer(Field_list, 'fieldquality', srun2d, legacy,
                    order=cols, title='SDSS BOSS Spectroscopy {obs} Field Quality List')
    except:
        time.sleep(60)
        html_writer(Field_list,'fieldquality', srun2d, legacy,
                    order=cols, title='SDSS BOSS Spectroscopy {obs} Field Quality List')

    splog.info(f'Writing Parquet File: {fieldlist_name.parquet}')

    flist_schema = Schema()
    flist_schema.yanny_file = datamodel
    base_extra = {'unit':'','fits_type':'A','null':'','arrow_type':pa.string()}
    flist_schema.extra = {'PLOTSN':{'description':'Signal-to-Noise Plots Link (HTML)', **base_extra},
                          'DATA':{'description':'FITS Data Link (HTML)', **base_extra},
                          'PLOTS':{'description':'PNG Plots Link (HTML)', **base_extra}
                          }
    flist_schema.datamodel_arrow_schema('EXT1')
    flist_schema.datamodel_header_metadata('HDR0')

    metadata = {'RUN2D':srun2d,'Date':time.ctime()}
    #Field_list.remove_columns(['PLOTSN','DATA','PLOTS'])
    try:
        write_parquet(Field_list, Path(fieldlist_name.temp(parquet=True)), 
                      None, schema=flist_schema, metadata = metadata)
        os.rename(fieldlist_name.temp(parquet=True), fieldlist_name.parquet)
    except:
        time.sleep(60)
        write_parquet(Field_list, Path(fieldlist_name.temp(parquet=True)), 
                      None, schema=flist_schema, metadata = metadata)
        os.rename(fieldlist_name.temp(parquet=True), fieldlist_name.parquet)

    Field_list.remove_columns(['PLOTSN','DATA','PLOTS'])
    if not to_fits:
        Field_list = None
        return        

    splog.info('Formatting Fits File')
    field_model = to_astropy_hdu(merge_dm(
        table=Field_list,
        ext='FIELDLIST',
        name='FIELDLIST',
        dm=datamodel,
        drop_cols=['PLOTSN', 'DATA', 'PLOTS'],
    ))

    primary_model = to_astropy_hdu(merge_dm(
        ext='Primary',
        hdr=metadata,
        dm=datamodel,
    ))
       
    splog.info('writing: '+fieldlist_name.name)
    hdul = fits.HDUList([hdu, Field_list])
    try:
        hdul.writeto(fieldlist_name.temp(), overwrite=True)
        os.rename(fieldlist_name.temp(), fieldlist_name.name)
    except:
        time.sleep(60)
        hdul.writeto(fieldlist_name.temp(), overwrite=True)
        os.rename(fieldlist_name.temp(), fieldlist_name.name)

    Field_list = None
    hdul = None
    hdu = None
    return

def formatter(value, raw_name, type):
    fval = value
    if type is None:
        return value
    elif type == 'num':
        try:
            fval = float(value)
        except:
            return value
    
    return oplimits.check('SUMMARY', raw_name, '*', fval, html=True, type=type)

def html_format(column, cols_dic):
    raw_name = column.name #cols_dic[column.name]
    type = oplimits.get_type('SUMMARY',raw_name.lower(),'*')
    column = column.apply(formatter,raw_name=raw_name,type=type)
    return(column)

def html_writer(Field_list, name, run2d, legacy, sorts=['field','mjd'], order=None,
                title='SDSS Spectroscopy Fields Observed List', obss=[None, 'LCO','APO']):
    #run2d = run2d.replace('-',',')
    Field_list.convert_bytestring_to_unicode()

    if order is not None:

        fl_pd = Field_list[list(order.keys())].to_pandas()
        fl_pd = fl_pd.rename(columns=order)
    else:
        fl_pd = Field_list.to_pandas()
    
    formats = {'RACEN':2,'DECCEN': 2,'SN2_G1':1,'SN2_I1':1,'SN2_G2':1,'SN2_I2': 1,'SN^2':1,
                 'Badpix':3,'SUCCESS_QSO':1,'MOON_FRAC':1,'EXPTIME':1}
    for key in formats.keys():
        if key in fl_pd.columns:
            if   formats[key] == 1:
                fl_pd[key] = fl_pd[key].map(lambda x: '%.1f' % float(x))
            elif formats[key] == 2:
                fl_pd[key] = fl_pd[key].map(lambda x: '%.2f' % float(x))
            elif formats[key] == 3:
                fl_pd[key] = fl_pd[key].map(lambda x: '%.3f' % float(x))
            if key in ['SN2_G1','SN2_I1','SN2_G2','SN2_I2','Badpix',
                       'MOON_FRAC','RACEN','DECCEN','EXPTIME','SN^2']:
                fl_pd[key] = fl_pd[key].map(lambda x: x.replace('nan',''))

    for i in fl_pd.index:
        if ('SN2_G1' in fl_pd.columns) & ('SN2_G2' in fl_pd.columns):
            sn1 = fl_pd.at[i, 'SN2_G1']
            sn2 = fl_pd.at[i, 'SN2_G2']
            fl_pd.at[i, 'SN2_G1'] = '' if sn2 != '0.0' else fl_pd.at[i, 'SN2_G1']
            fl_pd.at[i, 'SN2_G2'] = '' if sn1 != '0.0' else fl_pd.at[i, 'SN2_G2']
        if ('SN2_I1' in fl_pd.columns) & ('SN2_I2' in fl_pd.columns):
            sn1 = fl_pd.at[i, 'SN2_I1']
            sn2 = fl_pd.at[i, 'SN2_I2']
            fl_pd.at[i, 'SN2_I1'] = '' if sn2 != '0.0' else fl_pd.at[i, 'SN2_I1']
            fl_pd.at[i, 'SN2_I2'] = '' if sn1 != '0.0' else fl_pd.at[i, 'SN2_I2']
            if (fl_pd.at[i, 'SN2_I1'] == '0.0') & (fl_pd.at[i, 'SN2_I2'] == '0.0'):
                if fl_pd.at[i, 'SN2_G2'] == '': fl_pd.at[i, 'SN2_I2'] = ''
                if fl_pd.at[i, 'SN2_G1'] == '': fl_pd.at[i, 'SN2_I1'] = ''
            if (fl_pd.at[i, 'SN2_G1'] == '0.0') & (fl_pd.at[i, 'SN2_G2'] == '0.0'):
                if fl_pd.at[i, 'SN2_I2'] == '': fl_pd.at[i, 'SN2_G2'] = ''
                if fl_pd.at[i, 'SN2_I1'] == '': fl_pd.at[i, 'SN2_G1'] = ''
        if int(fl_pd.at[i,'FIELD']) >= 15000:
            clearcam = '1' if fl_pd.at[i,'OBS'] == 'LCO' else '2'
            for col in [f'SN2_I{clearcam}', f'SN2_G{clearcam}']:
                if col in fl_pd.columns:
                    fl_pd.loc[fl_pd.index[i],col] = fl_pd.loc[fl_pd.index[i],col].replace('0.0', '')


    f2zero_cols = ['N_gal','N_QSO','N_star','N_unk','N_sky','N_std','SUCCESS_QSO']
    if '1D' in fl_pd.columns:
        mask = fl_pd['1D'].ne('Done')
    else:
        mask = fl_pd['DATA'].eq('')

    for col in f2zero_cols:
        if col in fl_pd.columns:
            fl_pd[col] = fl_pd[col].astype(str)

            fl_pd.loc[mask, col] = (
                fl_pd.loc[mask, col]
                .astype(str)
                .str.replace('0', '', regex=False)
            )
            fl_pd.loc[mask, col] = (
                fl_pd.loc[mask, col]
                .astype(str)
                .str.replace('0.0', '', regex=False)
            )

    f2s_cols = ['SN2_G1','SN2_I1','SN2_G2','SN2_I2', 'Badpix', 'SUCCESS_MAIN',
                'SUCCESS_LRG', 'SUCCESS_QSO', "%LRG1", "%LRG2", 'SN^2',
                'MOON_FRAC', 'EXPTIME','RACEN','DECCEN']
    for col in f2s_cols:
        if col in fl_pd.columns:
            fl_pd[[col]] = fl_pd[[col]].fillna('').astype(str)
    fl_pd = fl_pd.apply(html_format, cols_dic=order)

    mjd="{mjd:.3f}".format(mjd=jdate.mjd)
        
    basehtml = ptt.relpath(ptt.join(fieldlist_name.basehtml, run2d),
                           ptt.join(fieldlist_name.outdir, fieldlist_name.name))
    basehtml = path_to_html(fieldlist_name.basehtml, dir=True)

    red = '<b>not </b>' if not legacy else ''
    foot = """
    </body>
    </html>"""

    fl_pd_full = fl_pd.copy()
    fl_pd = None
    for sort in sorts:
        if sort.lower() == 'mjd':
            fl_pd_full = fl_pd_full.sort_values(by=['MJD','FIELD'], ascending = False, key=lambda col: col.astype(int))
        else:
            fl_pd_full = fl_pd_full.sort_values(by=['FIELD','MJD'], key=lambda col: col.astype(int))
        for obs in obss:
            fl_pd = fl_pd_full.copy()
            
            tname = fieldlist_name.html[name+'_mjd'] if sort.lower() == 'mjd' else fieldlist_name.html[name]
            

            if obs is not None:
                fl_pd = fl_pd.loc[fl_pd['OBS'] == obs]
                obsstr = obs.upper()
                fos = '_'+obs.upper()
            else:
                obsstr = ''
                fos = ''
            tname = tname.format(obs=fos)
            
            fl_pd.columns = fl_pd.columns.str.replace('_',' ', regex=False)
            html = fl_pd.to_html(escape=False, render_links=True, index=False)
    

            splog.log(ptt.join(fieldlist_name.outdir,tname))
            template = ptt.join(idlspec2d_dir,'templates','html','fieldlist_template.html')
            
            jinja_data = dict(RUN2D=run2d,date=time.ctime(),MJD=mjd,obs=obsstr,
                            favicon=favicon, basehtml=basehtml,red=red,
                            epoch = fieldlist_name.epoch, 
                            FIELDLIST_TABLE=html, title=title.format(obs=obsstr))
            with open(ptt.join(fieldlist_name.outdir,tname), "w", encoding="utf-8") as output_file:
                with open(template) as template_file:
                    j2_template = Template(template_file.read())
                    output_file.write(j2_template.render(jinja_data))
                

                        

    fl_pd = None
    fl_pd_full = None
    head = head2 = head3 = html = foot = thead2 = None
