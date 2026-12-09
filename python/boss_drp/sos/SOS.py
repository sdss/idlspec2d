#!/usr/bin/env python3
import boss_drp
from boss_drp.utils.splog import splog
from boss_drp.sos import sos_classes, getSOSFileName, filecheck
from boss_drp.sos.sos_classes import SOS_config
from boss_drp.utils import putils, sxpar, retry, HiddenPrints
from boss_drp.utils.hash import create_hash
from boss_drp.sos.sdR_hdrfix import flag_bad
from boss_drp.prep.readfibermaps.readfibermaps import readfibermaps
import boss_drp.sos.cleanup_sos  # This sets up cleanup for the main process
from boss_drp.sos.read_sos import read_SOS #log critical
from boss_drp.sos import mem_monitor as mm
from boss_drp.sos import plot
splog._log.setLevel('DEBUG')
from boss_drp.sos.build_combined_html import build_combine_html
from boss_drp.sos.db.loadSN2Value import loadSN2Values
from boss_drp.sos.licenselock import licenselock
from boss_drp.sos.log2html import log2html
with HiddenPrints():
    from boss_drp.prep.trace.boss_arcs_to_traces import boss_arcs_to_traces

import functools
import builtins
from argparse import ArgumentTypeError
import sys
import subprocess
import time
import os
import re
import glob
import copy
from astropy.io.fits import getheader
import traceback

try:
    import sdssdb
    sdssdb.autoconnect = False
    #from sdssdb.peewee.sdss5db.targetdb import database
    sdssdb.auto_reflect = False
    #from sdssdb.peewee.sdss5db.targetdb import Design
    #from sdssdb.peewee.sdss5db.opsdb import Configuration
    from boss_drp.database import orm
    splog.add_external_handlers(sdssdb.log.name)
except ModuleNotFoundError:
    sdssdb = None
    orm = None

####
class fs_Config:
    """file sequencer Config Info"""

    def __init__(self, cfg):
        self.fitname  = ""
        self.fitdir   = ""
        self.plugname = ""
        self.plugdir  = ""
        self.plugging = ""
        self.flavor   = ""
        self.designMode = ""
        self.run_config = cfg

    def __str__(self):
        return ("fitname:    " + self.fitname + "\n" +
                "fitdir:     " + self.fitdir + "\n" +
                "plugname:   " + self.plugname + "\n" +
                "plugdir:    " + self.plugdir + "\n" +
                "plugging:   " + self.plugging + "\n" +
                "flavor:     " + self.flavor + "\n" +
                "designMode: " + self.designMode + "\n" +
                "------------------------------\n" +
                str(self.run_config));

def updateMJD(workers):
    """Check to see if a new MJD exists"""

    regex = sos_classes.Consts().MJDGlob;
    try:
        MJD = ls(SOS_config.fitsDir, regex)[-1][-5:]
        if (MJD == SOS_config.MJD):
            return

        SOS_config.MJD = MJD[-5:]
        for worker in workers:
            worker.fileCount = 0

        splog.info("Latest updated MJD found to be " + os.path.join(SOS_config.fitsDir, SOS_config.MJD))
    except Exception as e:
        tb_str = traceback.format_exception(type(e), e, e.__traceback__)
        splog.critical("".join(tb_str))
        try:
            MJD = ls(SOS_config.fitsDir, regex)
            splog.critical('Found '+ ','.join(list(map(str, MJD))))
        except:
            pass
        splog.critical("Could not find latest MJD in " + SOS_config.fitsDir)
        splog.critical("GOODBYE!")
        sys.exit(1)

def flavor(cfg):
    """return the flavor of the fits file"""
    fv = sxpar.sxparRetry(os.path.join(cfg.fitdir,cfg.fitname), "flavor", retries = 5, check_fix=True)[0].lower()
    if fv == "arc":
        hart = sxpar.sxparRetry(os.path.join(cfg.fitdir,cfg.fitname), "HARTMANN", retries = 5, check_fix=True)[0].lower()
        if hart in ['right','left']:
            fv='hart'
    return fv

def plugging(cfg):
    """return the plugging of the fits file"""
    return sxpar.sxparRetry(os.path.join(cfg.fitdir,cfg.fitname), "CONFID", retries = 5)[0].lower()


def Mode(cfg):
    start_time = time.time()
    if (sdssdb is not None) and (cfg.run_config.fps is True):
        database = orm.targetdb.database
        Design = orm.targetdb.Design
        Configuration = orm.opsdb.Configuration
        try:
            if (not database.connected) or (not database.execute_sql("SELECT 1")):
                splog.info('connecting to sdssDB')
                try:
                    database.close()
                except:
                    pass
                database.connect()
            with database.atomic():
                dm = Design.select()\
                           .join(Configuration, on=(Configuration.design_id == Design.design_id))\
                           .where(Configuration.configuration_id == cfg.plugging)
                if len(dm) > 0:
                    cfg.designMode = dm[0].design_mode_label
        except Exception as e:
            tb_str = traceback.format_exception(type(e), e, e.__traceback__)
            splog.critical("".join(tb_str))
        finally:
            pass
            #if database.connected:
            #    database.close()
    elif (not cfg.run_config.fps):
        cfg.designMode = 'Plate'
    else:
        cfg.designMode = 'Unknown'
    if cfg.designMode == '':
        cfg.designMode = 'Unknown'
    
    execution_time = time.time() - start_time
    splog.info(f"DB Query time: {execution_time:.6f} seconds")
    return cfg
    
def previousExposure(cfg):
    """return a config for the previous exposure"""

    #    Parse: sdR-b1-00114186.fit.gz
    left  = cfg.fitname[:7]
    right = cfg.fitname[15:]
    exp   = (str(int(cfg.fitname[7:15]) - 1)).zfill(8)

    prevcfg = copy.copy(cfg)
    prevcfg.fitname = left + exp + right
   
    prvfitsExist = os.path.exists(os.path.join(prevcfg.fitdir, prevcfg.fitname))
    if prvfitsExist:
        prevcfg.plugging = plugging(prevcfg)
        prevcfg.flavor = flavor(prevcfg)
    splog.info("previous cfg:\n" + str(prevcfg))
    return prevcfg, prvfitsExist


def rule1(cfg):
    """Handle arc/flat ordering"""
    #    Handle flats -- process, and arc if was previous
    if cfg.flavor == "flat":
        splog.info("Exposure is a flat")
        prevcfg, prvfitsExist = previousExposure(cfg)
        splog.info("Previous exposure exists: " + str(prvfitsExist))
        if prvfitsExist:
            splog.info("Previous Flavor: " + prevcfg.flavor)
            splog.info("Same Plugging: " + str(cfg.plugging == prevcfg.plugging))

        processFile(cfg)
        if prvfitsExist and prevcfg.flavor  == "arc":
            splog.info("Processing previous arc")
            prevcfg = Mode(prevcfg)
            processFile(prevcfg)
        return True
    return False

def logecho(*message, prefix='', file=None, **kwargs):
    """Log a message and optionally print it based on termverbose."""

    # Skip logging/printing if file is sys.stderr
    if file is sys.stderr:
        return

    # Add a prefix if provided
    message = " ".join(str(m) for m in message)
    message = f"{prefix}{message}" if prefix else message
    
    # Log the message
    splog.info(message)
    
    # Conditionally print the message if termverbose is True
    if SOS_config.termverbose:
        builtins.__dict__['print'](message, file=file, **kwargs)

class PrintRedirector:
    def __init__(self, logger_func):
        self.output_list = []
        self.logger_func = logger_func
        self.original_print = builtins.print

    def __enter__(self):
        def redirect_print(*args, **kwargs):
            # Join the arguments into a single string
            message = ' '.join(map(str, args))
            # Append to the output list
            self.output_list.append(message)
            # Call the logger_func with the same message
            self.logger_func(*args, **kwargs)
        builtins.print = redirect_print
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.output_list = []
        builtins.print = self.original_print

####
def processFile(cfg):
    """call sosreduce (and post steps) on the file.  Will exit with error code if the command fails."""    
    
    cmd = ''
    cmd += f", '{cfg.fitname}'"
    cmd += f", indir='{cfg.fitdir}'"
    cmd += f", plugfile='{cfg.plugname}'"
    cmd += f", plugdir='{cfg.plugdir}'"
    outdir = os.path.join(cfg.run_config.sosdir,cfg.run_config.MJD)
    cmd += f", outdir='{outdir}'"
    if (cfg.designMode is not None):
        if len(cfg.designMode.strip()) > 0:
            cmd += f", designMode='{cfg.designMode}'"
    if cfg.run_config.fps:
        cmd += ", /fps"
    if cfg.run_config.nocal:
        cmd += ", /nocal"
    if cfg.run_config.no_reject:
        cmd += ", /noreject"
    #if cfg.run_config.sdssv_sn2:
    cmd += ", /sdssv_sn2" # always calculate
    #elif cfg.run_config.sn2_15:
    cmd += ", /sn2_15"  # always calculate
    if cfg.run_config.forcea2t:
        cmd += ", /forcea2t, /arc2trace"
    elif cfg.run_config.arc2trace:
        cmd += ", /arc2trace"
    if cfg.run_config.utah:
        cmd += ", /no_lock, /no_diskcheck"

    # Below is no longer needed since not doing log2html in idl
#    if cfg.run_config.bright_sn2:
#        cmd += ", /sn2_15, /brightsn2"
#    copydir = os.path.join(cfg.run_config.sosdir,'combined')
#    cmd += f", copydir='{copydir}'"
    
    cmd = f'idl -e "sosreduce{cmd}"'
    prefix = "sosreduce (" + cfg.flavor + "): "
    logecho_wp = functools.partial(logecho, prefix=prefix)

    echo = cfg.run_config.termverbose

    i = 0
    license_crash = False
    error_abort = False
    ff = os.path.join(cfg.fitdir,cfg.fitname)

    while i < 5:
        if i > 0:
            time.sleep(2)
            license_crash = True
            splog.info("Trying again to get idl license")
        logecho("executing: " + cmd)
        excellent, ql = filecheck.excellent(ff, return_quality=True, check_fix=True)
        if not excellent:
            #ql = sxpar.sxparRetry(ff, "QUALITY", retries = 5)[0]
            logecho_wp(f'{ff} is not an excellent exposure ({ql})')
            continue
        else:
            logecho_wp(f'{ff} is an excellent exposure')
        msg = (f"Checking for recent license.lock file before "+
               f"starting {cfg.fitname} reduction due to IDL License")
        licenselock.check(message=msg, logger=logecho_wp)
        rv = putils.runCommand(cmd, echo=echo, prefix=prefix, logCmd=splog.info, limit=10)
        if rv[0] != 0:
            splog.info("\nCommand failed with rc = " + str(rv[0]) + "\n")
            sys.exit(1)
        if 'Failed to acquire license.' not in rv[1]:
            license_crash = False
            if 'ABORT: ' in rv[1]:
                error_abort = True
            break
    licenselock.cleanup(logger=logecho_wp)
    if (not license_crash) and (not error_abort):
        mm_hold = None
        try:
            mm_hold = mm.check(usage=True)
            retry(postProcessFile, retries = 5, delay = 2, logger=splog.info, cfg=cfg, noerr=True)
        finally:
            mm.clean(prv = mm_hold)
    elif error_abort:
        mm_hold = None
        try:
            mm_hold = mm.check(usage=True)
            retry(postProcessFile, retries = 5, delay = 2, logger=splog.info, cfg=cfg, noerr=True, html_only=True)
        finally:
            mm.clean(prv = mm_hold)        

    test = create_hash(os.path.join(cfg.run_config.sosdir,cfg.run_config.MJD))
    if test:
        splog.info("\nsha1sum is locked")
    mm.check(usage=True)
        
def postProcessFile(cfg, html_only=False):
    """call post sos_command commands on the file.  Will exit with error code if the command failts."""
    splog.close_file()
    
    prefix = f"sos_post:log2html ({cfg.flavor}): "
    logecho_wp = functools.partial(logecho, prefix=prefix)
    with PrintRedirector(logecho_wp):
        copydir = os.path.join(cfg.run_config.sosdir,'combined')
        sosdir = os.path.join(cfg.run_config.sosdir,f"{cfg.run_config.MJD}")
        cmd = (f"SOS Tools log2html --mjd {cfg.run_config.MJD} --sosdir {sosdir} "+
               f"--obs {os.getenv('OBSERVATORY')} --copydir {copydir} ")
        if cfg.run_config.fps:
            cmd += "--fps "
        if cfg.run_config.bright_sn2:
            cmd += "--bright "
        if cfg.run_config.sn2_15:
            cmd += "--sn2_15 "
        if cfg.run_config.sdssv_sn2:
            cmd += "--sdssv_sn2 "
        logecho_wp(cmd)

        log2html(cfg.run_config.MJD, sosdir, obs = os.getenv('OBSERVATORY'),
                fps = cfg.run_config.fps, sn2_15 = cfg.run_config.sn2_15,
                bright = cfg.run_config.bright_sn2, copydir=copydir,
                sdssv_sn2 = cfg.run_config.sdssv_sn2)

    if not html_only:
        prefix = "sos_post (" + cfg.flavor + "): "
        logecho_wp = functools.partial(logecho, prefix=prefix)
        if cfg.flavor.lower() != 'science':
            logecho_wp(os.path.join(cfg.fitdir,cfg.fitname)+' is not a science frame')

            if cfg.flavor.lower() == 'arc':
                if (cfg.run_config.arc2trace) or (cfg.run_config.forcea2t):
                    fieldstr = '*'  # config_to_string(cfg.plugging)
                    filec = cfg.fitname.split('-')[1]
                    flatfile = os.path.join(f'{cfg.run_config.sosdir}',f'{cfg.run_config.MJD}',
                            f'tset-{cfg.run_config.MJD}-'+fieldstr+'-*-'+filec+'.fits')
                    flatfiles = glob.glob(flatfile)
                    if len(flatfiles) == 0:
                        logecho_wp(f'No flat files found for {cfg.fitname} in {flatfile}, skipping boss_arcs_to_traces')
                    else:
                        prefix = "sos_post:boss_arcs_to_traces (" + cfg.flavor + "): "
                        logecho_wp = functools.partial(logecho, prefix=prefix)
                        
                        mm_hold = mm.check()
                        tlogfile = os.path.splitext(os.path.splitext(os.path.basename(cfg.fitname))[0])[0]+'.log'
                        tlogfile = os.path.join(f'{cfg.run_config.sosdir}',f'{cfg.run_config.MJD}',
                                'trace',f'{cfg.run_config.MJD}',tlogfile)
                        splog.add_file(tlogfile, mode='w')
                        
                        with PrintRedirector(logecho_wp):
                            cmd = (f"SOS Tools boss_arcs_to_traces --mjd {cfg.run_config.MJD} --no_hash "+
                                    f"--obs {os.getenv('OBSERVATORY').lower()} --cams {cfg.run_config.CCD} "+
                                    f"--vers sos --threads 0 --sosdir {cfg.run_config.sosdir} "+
                                    f"--fitsname {cfg.fitname}")
                            logecho_wp(cmd)
                            os.environ['BOSS_SPECTRO_REDUX'] = os.path.join(cfg.run_config.sosdir,f'{cfg.run_config.MJD}')
                        designMode = 'unknown'
                        if (cfg.designMode is not None):
                            if len(cfg.designMode.strip()) > 0:
                                designMode='{cfg.designMode}'
                        boss_arcs_to_traces(mjd = cfg.run_config.MJD,
                                obs = os.getenv('OBSERVATORY').lower(),
                                cams = cfg.run_config.CCD, vers = 'sos',
                                threads = 0, sosdir = cfg.run_config.sosdir, designMode = designMode,
                                fitsname = cfg.fitname, capture = PrintRedirector, logger=logecho_wp)
                        splog.close_file()
                        mm_hold = mm.check(prv = mm_hold, usage=True)
                    
        else:
            sciE = getSOSFileName(os.path.join(cfg.fitdir,cfg.fitname))
        
            mm_hold = mm.check()
            logecho_wp( os.path.join(cfg.fitdir,cfg.fitname)+' is a science frame')
            
            prefix = "sos_post:loadsn2 (" + cfg.flavor + "): "
            logecho_wp = functools.partial(logecho, prefix=prefix)

            #load SN2 Values to DB
            with PrintRedirector(logecho_wp):
                if not cfg.run_config.nodb:
                    logecho_wp( f'SOS Tools loadsn2 -uv --fits {os.path.join(cfg.run_config.sosdir,cfg.run_config.MJD,sciE)}')
                    loadSN2Values(os.path.join(cfg.run_config.sosdir,cfg.run_config.MJD, sciE),
                                verbose=True, update = True, sdssv_sn2=False)
                else:
                    logecho_wp('No DB load set... skipping loadSN2loadsn2Value')

            mm_hold = mm.check(prv=mm_hold, usage=True)
            prefix = "sos_post:FiberQA (" + cfg.flavor + "): "
            logecho_wp = functools.partial(logecho, prefix=prefix)
            with PrintRedirector(logecho_wp):
                # read SOS
                logecho_wp( f'SOS Tools FiberQA -s {cfg.run_config.sosdir} -m {cfg.run_config.MJD} --no_hash --exp={sciE}')
                read_SOS(cfg.run_config.sosdir, cfg.run_config.MJD, exp=sciE)

            mm_hold = mm.check(prv=mm_hold, usage=True)

    mm_hold = mm.check()
    prefix = "sos_post:build_combined_html (" + cfg.flavor + "): "
    logecho_wp = functools.partial(logecho, prefix=prefix)

    with PrintRedirector(logecho_wp):
        # Build Index
        if cfg.run_config.CCD in ['b1','b2']:
            logecho_wp( f'SOS Tools htmlIndex -s {cfg.run_config.sosdir}')
            build_combine_html(cfg.run_config.sosdir, force=False)

    if not html_only:
        if cfg.flavor.lower() == 'science' and cfg.run_config.plot:
            logecho_wp( f'SOS Tools plot -m {cfg.run_config.MJD} -e {cfg.run_config.exposure} '+
                        f"-o {os.getenv('OBSERVATORY').lower()} --ccd {cfg.run_config.CCD} "+
                        '--ToOs --assigned '+ '--redo ' if cfg.run_config.redo else ''+
                        '--dev ' if cfg.run_config.dev else ''+
                        '--utah ' if cfg.run_config.utah else '')
                       

            plot(cfg.run_config.MJD, cfg.run_config.exposure,
                os.getenv('OBSERVATORY').lower(), cfg.run_config.CCD,
                sos_dir = cfg.run_config.sosdir, mask_end = False, ToOs = True, assigned = True,
                science = False, pdf = False)    

    if not html_only:
        flag_bad(cfg.run_config.MJD, sosdir=cfg.run_config.sosdir, 
                    exposure = cfg.run_config.exposure, obs = os.getenv('OBSERVATORY').upper(),
                    flavor = cfg.flavor.upper(), print_only = (not cfg.run_config.flag_bad))

    #TODO: load ToO SN2 values from log to DB

    mm_hold = mm.check(prv=mm_hold, usage=True)
    return



def sos_filesequencer(fitname, fitpath, plugname, plugpath):
    """
        Checks if processing a flat if there was an arc before the flat,
            then process the after the flat
        Otherwise process the fits file
    """


    config = fs_Config(SOS_config)
    config.fitname  = fitname
    config.fitdir   = fitpath
    config.plugname = plugname
    config.plugdir  = plugpath
    config.plugging = plugging(config)
    config.flavor = flavor(config)
    config = Mode(config)
    #    Rules return true if they processed the file and processing should stop
    #    process rule

    splog.info("Checking Rule 1")
    if not rule1(config):
        splog.info("Passed Rules; let's go!")
        processFile(config)
        
    del config

####
def processNewBOSSFiles(worker, files):
    """  Process new fits files

    Get the plugmap name and then add the appropiate sos command to the
    correctly numbered process list.

    Before the files are processed, they are sorted by name.  We really want the files
    sorted by time, but because of the sequence number, name is the same as time for any
    given camera.

    """

    #   Sort files by name to get into the right time order
    files.sort()
    splog.info("Sorted file list" + str(files))
    if len(files) == 0:
        splog.info('No Files')
    for file in files:
        splog.info("\n+++++++++++++++++++++++++++++++++++++++++++ \nprocessing new file: " + file)

        try:
            hdr = getheader(file)
        except:
            time.sleep(5)
            hdr = getheader(file)
            

        if 'FLAVOR' not in hdr:
            splog.info("Skipping exposure with missing FLAVOR keyword.")
            return
        else:
            flavor = hdr['FLAVOR']

        if 'PLATETYP' in hdr:
            platetype = hdr['PLATETYP'].upper()
        else:
            platetype = 'FPS'

        #- always process bias and darks, regardless of PLATETYP
        #- for other exposure types, only process BOSS and EBOSS exposures
        if flavor in ('bias', 'dark') or platetype in ('BHM', 'BHM&MWM', 'FPS'):
            if flavor.lower() == 'science':
                start_time = time.time()
                splog.info(f'Starting Science {os.path.basename(file)}')

            plugpath = getPlugMap(file)
            mm_hold = mm.check()
            SOS_opts = {'confSummary':plugpath,'ccd':os.path.basename(file).split('-')[1], 'mjd':SOS_config.MJD,
                        'log':True, 'log_dir': os.path.join(SOS_config.sosdir,str(SOS_config.MJD))}
            readfibermaps(topdir=os.path.join(SOS_config.sosdir,str(SOS_config.MJD)), SOS=True, SOS_opts=SOS_opts,
                          logger=splog, clobber=SOS_config.clobber_fibermap)
            mm.check(prv=mm_hold,usage=True)
            qf = os.path.abspath(file)
            fitname  = os.path.basename(qf)
            fitpath = os.path.dirname(qf)

            plugPath = os.path.abspath(plugpath)
            plugname  = os.path.basename(plugPath)
            plugpath = os.path.dirname(plugPath)

            sos_filesequencer(fitname, fitpath, plugname, plugpath)
            
            if flavor.lower() == 'science':
                end_time = time.time()
                execution_time = end_time - start_time
                splog.info(f'Complete Science {os.path.basename(file)}: {execution_time:.6f} seconds')

        else:
            #- Don't crash if hdr is mangled and doesn't have EXPOSURE
            if 'EXPOSURE' in hdr:
                splog.info("Skipping %s exposure %d." % (platetype, hdr['EXPOSURE']))
            else:
                splog.info("Skipping %s exposure." % platetype)
            return
        del hdr

def writeVersionInfo():
    """Write a version string to a file"""

    verFile = os.path.join(SOS_config.controlDir, sos_classes.Consts().versionFile)
    f = open(verFile, "w")
    f.write(time.ctime() + " " + boss_drp.__version__ + "\n")
    f.close()
    splog.info("Version is %s" % boss_drp.__version__)
    splog.info("IDLSPEC2D Module is %s" % os.getenv('IDLSPEC2D_VER'))

####
def getPlugMap(file):
    """
    Returns the fully qualified name of the plugmap file
    """

    speclogDir = SOS_config.plugDir


    try:
        obs = os.environ['OBSERVATORY'].lower()
    except:
        splog.critical('Not running at APO or LCO, set OBS environmental variable to run')
        return ""
    plugmapDir = os.path.join(speclogDir, obs, 'summary_files')

    #   Get plugmap used by file
    try:
        plugmapFullId = sxpar.sxparRetry(file, "CONFID", retries = 5)[0]
    except TypeError as t:
        splog.critical("\nCould not parse " + file + "\n ->" + str(t))
        return ""
    except IndexError:
        splog.critical("\nKeyword CONFID not found in " + file)
        return ""
    try:
        if int(plugmapFullId) == -999:
            plugmapFullId = '0'
    except:
        plugmapFullId = '0'

    try:
        configgrp = '{:0>3d}XXX'.format(int(plugmapFullId)//1000)
        configdir = '{:0>4d}XX'.format(int(plugmapFullId)//100)
        plugmapDir = os.path.join(plugmapDir, configgrp, configdir)
    except:
        configgrp = '{:0>3d}XXX'.format(int(0)//1000)
        configdir = '{:0>4d}XX'.format(int(0)//100)
        plugmapDir = os.path.join(plugmapDir, configgrp, configdir)

    splog.info("Current confSummary directory is " +  plugmapDir)

    #   Parse plugmap name
    plugmapName   = "confSummaryF-" + plugmapFullId + ".par"
    plugParse     = plugmapFullId.split("-")
    plugmapId     = plugmapFullId #plugParse[1]
    splog.debug(file + " uses confSummaryF " + plugmapFullId + " with Id " + plugmapId)
    splog.debug("  full name of confSummaryF file is " + plugmapName)
    splog.debug("confId=" + plugmapId)# + ", pMJD=" + plugmapMJD)

    #   Check if the file exists, if not get it and add it to svn
    plugpath = os.path.join(plugmapDir, plugmapName)
    if os.path.isfile(plugpath):
        splog.info("Found existing confSummaryF file: " + plugpath)
    else:
        plugmapName   = "confSummary-" + plugmapFullId + ".par"
        plugParse     = plugmapFullId.split("-")
        plugmapId     = plugmapFullId #plugParse[1]
        splog.info("No confSummaryF file: " + plugpath)
        splog.debug(file + " uses confSummary " + plugmapFullId + " with Id " + plugmapId)
        splog.debug("  full name of confSummary file is " + plugmapName)
        splog.debug("confId=" + plugmapId)# + ", pMJD=" + plugmapMJD)

        plugpath = os.path.join(plugmapDir, plugmapName)

        if os.path.isfile(plugpath):
            splog.info("Found existing confSummary file: " + plugpath)
        else: splog.critical("Could not get confSummary for Id " + plugmapId)
    return os.path.abspath(plugpath)

def initializePollWorkers(workers):
    """Initialize poll workers with latest file counts"""

    for worker in workers:
        worker.fileCount = len(glob.glob(os.path.join(SOS_config.fitsDir, SOS_config.MJD, worker.glob)))
        splog.debug("\nInitialized PollWorker:\n" +  str(worker))

def initializeMJD():
    """Find the correct MJD to start looking for new files.  If the user specifies an MJD just test
    to see if it exists, otherwise, use the latest MJD."""

    #   First check for user specified
    if SOS_config.MJD != "0":
        path = os.path.join(SOS_config.fitsDir, SOS_config.MJD)
        if not os.path.isdir(path):
            splog.critical("Could not find user specified MJD path: " + path)
            splog.critical("GOODBYE!")
        splog.info("Using user specified MJD " + path)
    else:
        regex = sos_classes.Consts().MJDGlob;
        try:
            splog.debug("Looking for initial MJD in " + SOS_config.fitsDir)
            SOS_config.MJD = ls(SOS_config.fitsDir, regex)[-1][-5:]
            splog.info("Latest initial MJD found to be " + os.path.join(SOS_config.fitsDir, SOS_config.MJD))
        except:
            splog.critical("Could not find the latest MJD path: " + SOS_config.fitsDir)
            splog.critical("GOODBYE!")

def createPollWorkers():
    """Create poll workers"""

    workers = []

    num = 1
    for glob in SOS_config.globs:
        p = sos_classes.PollWorker()
        p.glob = glob
        p.workerNumber = num
        num += 1
        workers.append(p)
        splog.debug("\nnew PollWorker:\n" + str(p))

    return workers


def initializeLogger():
    """Startup logger and set the level"""

    lname = os.path.join(SOS_config.logDir, sos_classes.Consts().logName)
    if SOS_config.iname != "":
        lname += "-" + SOS_config.iname

    return splog.SOSsession(
        name=sos_classes.Consts().logName,
        lname=lname,
        cfg=SOS_config,
        sos=True
    )


def ls(dir, regex="*"):
    """return a name sorted list of files in dir"""

    files = [os.path.join(dir, f) for f in glob.glob(os.path.join(dir,regex))]
    files.sort()

    return files

def lsltr(dir, regex="*"):
    """return a modification-time sorted list of files in dir"""

    files = [os.path.join(dir, f) for f in glob.glob(os.path.join(dir,regex))]
    files.sort(key=lambda tm: os.path.getmtime(tm))
    files1 = [f for f in files if len(os.path.basename(f).split('.'))==3]

    return files1


def redo(workers):
    """Redo the command for files in the specified MJD"""

    #    Get files
    for worker in workers:
        files = lsltr(os.path.join(SOS_config.fitsDir, SOS_config.MJD), worker.glob)
        if SOS_config.exposure != None:
            allfiles = files
            files = []
            #    should only be one, but I do it this way to be sure things are working.
            #   also, I do the numeric check to avoid worrying about leading zeroes.
            for file in allfiles:
                splog.info("Checking exposure number of: " + file)
                exp = re.search("sdR\-..-(\d{8})\.fit.*$", file)
                if exp != None:
                    if int(exp.group(1)) == int(SOS_config.exposure):
                        splog.info("correct exposure number")
                        files.append(file)
        new = len(files)
        splog.info("Found " + str(new) + " files in " +
                  os.path.join(SOS_config.fitsDir, SOS_config.MJD, worker.glob))
        processNewBOSSFiles(worker, files)


def runner(pollWorkers):
    """
    Run the check for fits files and processes it
    """
        #   Create poll workers and initialize file counts
    initializePollWorkers(pollWorkers)
    #   Watch for new files.  Forever...  Unless there are exceptions.  Then
    #   try up to 5 times to get it working.  But mostly...  Forever!
    crashes = 5
    while crashes > 0:
        try:
            watch(pollWorkers)
        except SystemExit:
            raise
        except Exception as e:
            try:
                splog.exception(*sys.exc_info())
            except:
                splog._log.exception(f'{type(e).__name__}: {e}')

            crashes = crashes - 1
            if crashes > 0:
                splog._log.exception("!!! Uncaught exception in watch() !!!  Will Retry  !!!")
                time.sleep(5)
            else:
                splog._log.exception("!!! TOO MANY Uncaught exceptions in watch() !!!")
                raise

def watch(workers):
    """  Watch for new files

    When a new file comes in read the header to look for the plugmap and then check to see
    if the plugmap file exists.  If it doesn't, get the plugmap from the database and put it
    into the proper MJD directory.  Create the proper MJD directory for the plugmap if needed.

    Next, check to see if a newer MJD has been created.  If there are no new files and no new
    MJD then sleep for SOS_config.pollDelay.

    Note that only the latest MJD is ever checked, so once a new MJD is created only that MJD
    will be checked.
    """
    tpause = 0
    vpollDelay = 300
    disconnect = 3600
    spause = 0
    while True:
        pause = True
        #   First check for new files
        for worker in workers:
            files = lsltr(os.path.join(SOS_config.fitsDir, SOS_config.MJD), worker.glob)
            if len(files) != worker.fileCount:
                pause = False
                new = len(files) - worker.fileCount
                splog.info("Found " + str(new) + " new files in " +
                          os.path.join(SOS_config.fitsDir, SOS_config.MJD, worker.glob))
                #   File could get deleted...
                if new > 0:
                    mm_hold = mm.check(usage=True)
                    processNewBOSSFiles(worker, files[-1 * new:])
                    mm_hold = mm.check(prv=mm_hold, usage=True)
                    mm_hold = None
                worker.fileCount = len(files)
                tpause = 0
                spause = 0
                disconnect = 3600

        #   Next check for a new MJD.  Don't wait if there's a new MJD
        if updateMJD(workers):  pause = False

        #   Pause if asked
        if pause:
            if (tpause % vpollDelay == 0) or (tpause / vpollDelay >= 1):
                splog.info(f"Sleeping for {SOS_config.pollDelay} seconds. (outout every {vpollDelay}s)")
                tpause = 0
            if (spause >= disconnect) and (disconnect != -1):
                try:
                    orm.database.close()
                    disconnect = -1
                except:
                    pass
            spause += SOS_config.pollDelay
            tpause += SOS_config.pollDelay
            time.sleep(SOS_config.pollDelay)

def SOS(CCD, exp=None, mjd=None, catchup=False, redoMode=False,systemd=False, nodb=False,
        no_gz=False, no_reject=False, clobber_fibermap=False, sdssv_sn2=False,
        arc2trace=False, forcea2t=False, pause = False, test=False, utah=False,
        termverbose = False, sn2_15=False, bright_sn2=False, unlock = False, plot = False,
        run_flag_bad = False):
    """
    The SOS controller for both manual runs and systemd tasks
    """
    mm.start()

    if pause:
        time.sleep(2)
    try:
        for i, ex in enumerate(exp):
            SOS_config.setup(CCD = CCD, mjd=mjd, exp=ex,
                             redo=redoMode, catchup=catchup, test=test, systemd=systemd,
                             no_gz=no_gz, nodb=nodb, no_reject=no_reject, sdssv_sn2=sdssv_sn2,
                             arc2trace=arc2trace, forcea2t=forcea2t, sn2_15=sn2_15, 
                             clobber_fibermap = clobber_fibermap, utah=utah, bright_sn2=bright_sn2,
                             termverbose=termverbose, plot = plot, run_flag_bad = run_flag_bad)
            boss_drp.sos.cleanup_sos.check(force_unlock=unlock)
            with initializeLogger() as log:
                writeVersionInfo()

                #    Find correct MJD to start on
                initializeMJD()

                #  Swap to the correct database
                orm.swap(MJD = SOS_config.MJD, obs = os.getenv('OBSERVATORY').lower())

                #    Create poll workers and initialize file counts
                pollWorkers = createPollWorkers()
                if SOS_config.catchup or SOS_config.redo: redo(pollWorkers)
                else: runner(pollWorkers)
                #splog.close()
    except KeyboardInterrupt:
        splog.warning(f"SOS for CCD {CCD} interrupted in process {os.getpid()}.")
    except Exception as e:
        tb = traceback.extract_tb(e.__traceback__)[-1]
        splog.warning(
            f"An error occurred in SOS for CCD {CCD}: {e} "
            f"(file: {tb.filename}, line: {tb.lineno})"
        )
    finally:
        boss_drp.sos.cleanup_sos.cleanup()
        splog.close()
        
def parseNumList(string):
    m = re.match(r'(\d+)(?:-(\d+))?$', string)
    # ^ (or use .split('-'). anyway you like.)
    if not m:
        raise ArgumentTypeError("'" + string + "' is not a range of number. Expected forms like '0-5' or '2'.")
    start = m.group(1)
    end = m.group(2) or start
    return list(range(int(start,10), int(end,10)+1))
