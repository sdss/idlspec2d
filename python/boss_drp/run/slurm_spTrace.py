#!/usr/bin/env python3
from boss_drp.prep.spplan.spplan_trace import spplanTrace
from boss_drp.Config import config, update_key, fill_none_with_false
from boss_drp.utils import get_dirs
from boss_drp.utils.merge_ranges import merge_ranges
from boss_drp.utils.splog import splog
from boss_drp.run.queue import Queue
from os import path as ptt

import numpy as np
import datetime


run2d = None
topdir = None

def setup_run(nodes=None, alloc=None, partition=None, nbundle=None, 
              mjd = [], maxjobs=None):
    config.add_config('spTrace')
    fill_none_with_false(config.spTrace_queue)

    config.spTrace_queue.set('nodes',nodes)
    config.spTrace_queue.set('alloc',alloc)
    config.spTrace_queue.set('partition',partition)
    config.spTrace_queue.set('nbundle',nbundle)
    slurmppn = int(config.spTrace_queue.get('max.ppn'))        
    config.spTrace_queue.set('ppn',min(slurmppn,max(len(mjd),4)))
    if maxjobs is None:
        maxjobs = config.spTrace_queue.get('max.jobs')
    if maxjobs is not None:
        if maxjobs < config.spTrace_queue.get('ppn'):
            config.spTrace_queue.set('ppn', maxjobs)
    config.spTrace_queue.set('no_submit', not config.pipe['Stage.run_spTrace'])


def run_spTrace(hartmann = False):
    if config.pipe['fmjdselect.mjdrange'] is not None:
        mjdrange = merge_ranges(config.pipe['fmjdselect.mjdrange'])

        if not config.pipe['Stage.run_spTrace_plan']:
            mjds = get_dirs(ptt.join(config.pipe['general.BOSS_SPECTRO_REDUX'],
                                   config.pipe['general.RUN2D'],'trace'), pattern='?????',
                                   ranges = mjdrange, match = config.pipe['fmjdselect.mjd'])
        else:
            frange = [item for sublist in mjdrange for item in sublist] + [config.pipe['fmjdselect.mjd']]
            if None in frange:
                raise 'Must define upper and lower MJD range limits'
            mjds = list(range(min(frange), max(range)+1))
        mjds = list(map(int, mjds))
    else:
        mjds = config.pipe['fmjdselect.mjd']
    setup_run(mjd=mjds)
    obs = config.pipe['fmjdselect.obs']
    if isinstance(obs, list):
        obs = obs[0]
    queue1 = build(mjds, obs, hartmann=hartmann)
    
def build(mjd, obs, hartmann=False):
    mjd = np.atleast_1d(mjd)
    skip_plan = not config.pipe['Stage.run_spTrace_plan']
    clobber = config.pipe['Clobber.clobber_spTrace']
    debug = config.pipe['reduce.debug']
    saveraw = config.pipe['reduce.saveraw']
    daily = config.pipe['fmjdselect.trace_all_mjds']
    if obs.lower() == 'lco':
        lco = True
    else:
        lco = False
    if len(mjd) > 2:
        mjdstr = f'{np.min(mjd)}-{np.max(mjd)}'
        mjd = mjd.astype(str).tolist()
    else:
        mjd = mjd.astype(str).tolist()
        mjdstr = f'{"_".join(mjd)}'
        
    label = f"{config.pipe['general.RUN2D']}/{obs.upper()}/{mjdstr}/run_spTrace"


    queue1 = None

    if not skip_plan:
        nmjds = spplanTrace(obs = obs,mjd=mjd)
        if nmjds is None:
            splog.info('No Valid MJDs... skipping spTrace')
            return(None, None, None)
    i = 0
    if len(mjd) > 1: nthreads = 0
    elif len(mjd) == 1: nthreads = 2
    else: nthreads = 4
    
    if config.spTrace_queue.get('exclusive') or (config.spTrace_queue.get('mem') == 0):
        update_key(config.spTrace_queue, 'ppn', config.spTrace_queue.get('max.ppn'))


    if (config.spTrace_queue.get('ppn') == config.spTrace_queue.get('max.ppn')): 
        if int(config.spTrace_queue.get('max.ppn'))*int(config.spTrace_queue.get('nodes')) > int(config.spTrace_queue.get('ppn')):
            nthreads = np.floor((int(config.spTrace_queue.get('max.ppn'))-1)*config.spTrace_queue.get('nodes')/len(mjd)).astype(int)
            if nthreads == 1:
                nthreads = 0
        update_key(config.spTrace_queue,'exclusive', True)
        update_key(config.spTrace_queue,'mem', 0)

    for mj in mjd:
        cmdfile =  ptt.join(config.pipe['general.BOSS_SPECTRO_REDUX'],
                            config.pipe['general.RUN2D'],
                            'trace',f'{mj}',f"run_spTrace_{mj}_{obs.upper()}")
        if ptt.exists(cmdfile):
            if not clobber:
                continue

        if not ptt.exists(ptt.join(config.pipe['general.BOSS_SPECTRO_REDUX'],
                                   config.pipe['general.RUN2D'],'trace',f'{mj}')):
            continue
        if not daily:
            if not ptt.exists(ptt.join(config.pipe['general.BOSS_SPECTRO_REDUX'],
                                       config.pipe['general.RUN2D'],'trace',f'{mj}',f"spPlanTrace-{mj}_{obs.upper()}.par")):
                continue
        idl = f'spbuild_traceflat, plan2d="spPlanTrace-{mj}_{obs.upper()}.par"'
        if debug:
            idl = idl +', /debug'
        if saveraw:
            idl = idl +', /saveraw'
        if hartmann:
            idl = idl +', /hart'
        cmd = []
        cmd.append('# Auto-generated batch file '+datetime.datetime.now().strftime("%c"))
        cmd.append("#- Echo commands to make debugging easier")
        cmd.append("set -o verbose")

        script = f"idl -e '{idl}'"
        cmd.append(script)
        if not hartmann:
            cmd.append(f"boss_drp run boss_arcs_to_traces --mjd {mj} --obs {obs.lower()} --vers {config.pipe['general.RUN2D']} --threads {nthreads}")
        with open(cmdfile,'w') as r:
            for c in cmd:
                r.write(c+'\n')
        if i == 0:
            if config.spTrace_queue.get('nodes') > 1:
                label = label.replace('/','_')
            splog.info(config.spTrace_queue.to_str())
            queue1 = Queue(config.spTrace_queue, verbose=True)
            queue1.create(**config.spTrace_queue.to_dict(label))
        queue1.append('bash '+cmdfile,outfile = cmdfile+".o.log",
                                        errfile = cmdfile+".e.log")
        i = i+1
    if len(mjd) == 0 or queue1 is None:
        splog.info('No Valid MJDs... skipping spTrace')
        config.spTrace_queue.set('nosubmit',True)
    if not config.spTrace_queue.get('nosubmit'):
        queue1.commit(hard=True,submit=not config.spTrace_queue.get('no_submit'))
        return(queue1, cmdfile+".o.log", cmdfile+".e.log")
    else:
        return(None, None, None)
