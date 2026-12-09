from boss_drp.utils.splog import splog
from boss_drp.summary import summary_names, fieldlist_name
from boss_drp.field.generations import generations

import matplotlib
matplotlib.use('agg')
import matplotlib.patheffects as PathEffects
from matplotlib import pyplot as plt
from numpy import ma
import numpy as np
import os.path as ptt
from astropy.io import fits
from astropy.table import Table, unique
import pyarrow.dataset as ds
import pyarrow as pa
import warnings
warnings.filterwarnings("ignore", message="All-NaN axis encountered")

def plot_sky_locations():
    splog.info('Producing Field Location Plots')

    if ptt.exists(fieldlist_name.parquet):
        dataset = ds.dataset(fieldlist_name.parquet, format = 'parquet')
        scanner = dataset.scanner(columns=['RACEN','DECCEN','PROGRAMNAME',
                                          'FIELD_CADENCE','FIELD','SURVEY',
                                          'STATUS1D','NEXP','OBSERVATORY'])
        RA = []
        DEC = []
        prog = []
        fcad = []
        fid = []
        fsur = []
        status = []
        nexp = []
        obs = []

        for batch in scanner.to_batches():
            RA.append(batch['RACEN'])
            DEC.append(batch['DECCEN'])
            prog.append(batch['PROGRAMNAME'])
            fcad.append(batch['FIELD_CADENCE'])
            fid.append(batch['FIELD'])
            fsur.append(batch['SURVEY'])
            status.append(batch['STATUS1D'])
            nexp.append(batch['NEXP'])
            obs.append(batch['OBSERVATORY'])

        RA = pa.chunked_array(RA).to_numpy().copy()
        DEC = pa.chunked_array(DEC).to_numpy().copy()
        prog = np.char.upper(pa.chunked_array(prog).to_numpy().copy().astype(str))
        fcad = np.char.lower(pa.chunked_array(fcad).to_numpy().copy().astype(str))
        fid = pa.chunked_array(fid).to_numpy().copy()
        fsur = np.char.lower(pa.chunked_array(fsur).to_numpy().copy().astype(str))
        status = np.char.lower(pa.chunked_array(status).to_numpy().copy().astype(str))
        nexp = pa.chunked_array(nexp).to_numpy().copy()
        obs = np.char.upper(pa.chunked_array(obs).to_numpy().copy().astype(str))

        idx = np.where(np.char.strip(status) == 'done')[0]
        RA = RA[idx]
        DEC = DEC[idx]
        prog = prog[idx]
        fcad = fcad[idx]
        fid = fid[idx]
        fsur = fsur[idx]
        status = status[idx]
        nexp = nexp[idx]
        obs = obs[idx]
        dataset = scanner = None
    else:
        with fits.open(fieldlist_name.name, memmap=True) as hdul:
            flist = hdul[1].data
            idx = np.where(np.char.strip(flist['STATUS1D'].data) == 'Done')[0]

            RA   = flist['RACEN'][idx]
            DEC  = flist['DECCEN'][idx]
            prog = np.char.upper(flist['PROGRAMNAME'][idx])
            fcad = np.char.lower(flist['FIELD_CADENCE'][idx])
            fid  = flist['FIELD'][idx]
            fsur = np.char.lower(flist['SURVEY'][idx])
            status = np.char.lower(flist['STATUS1D'][idx])
            obs = np.char.upper(flist['OBSERVATORY'][idx])
            nexp = flist['NEXP'][idx]
            flist = None
# plot the RA/DEC in an area-preserving projection
# convert coordinates to degrees
    RA *= np.pi / 180
    DEC *= np.pi / 180
    phi = np.linspace(0, 2.*np.pi, 36)  #36 points
    r = np.radians(1.5)
    
    gen = []
    for i in range(len(fid)):
        gen.append(generations.find_generation(fieldid=int(fid[i]),latest=True))

    fig, ax = plt.subplots(figsize=(9.5*1.0,5.5*1.0), layout='constrained', subplot_kw={'projection': 'mollweide'})
    plt.grid(True)
    plt.title('SDSS plate/field locations')
    used_colors = []
    for i in range(0, len(RA)):
        
        if RA[i] < np.pi:
            x = RA[i] + r*np.cos(phi)
        else:
            x = RA[i] + r*np.cos(phi)-2*np.pi
        y = DEC[i] + r*np.sin(phi)
        if 'dark' in fcad[i].lower():
            label = 'FPS DARK'
            color = 'blue'
            C0 = 1
        elif 'bright' in fcad[i]:
            label = 'FPS BRIGHT'
            color = 'orange'
            C1 = 1
        elif 'plate' in fcad[i]:
            label = 'PLATE' 
            color = 'green'
            C2 = 1
        else:
            label = 'MANUAL'
            color='saddlebrown'
            C3 = 1
        if color in used_colors:
            label = None
        else:
            used_colors.append(color)
        ax.plot(x, y, color = color, label = label, alpha=.5)

    plt.legend(loc=1,fontsize=10)
    xlab = ['14h','16h','18h','20h','22h','0h','2h','4h','6h','8h','10h']
    txt = ax.set_xticklabels(xlab)
    for t in txt:
        t.set_path_effects([PathEffects.withStroke(linewidth=1, foreground='w')])
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSSc_s.png'),dpi=50,bbox_inches='tight')
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSSc.png'),dpi=500,bbox_inches='tight')
    plt.close()

####################################################################################
    fig, ax = plt.subplots(figsize=(9.5*1.0,5.5*1.0), layout='constrained', subplot_kw={'projection': 'mollweide'})
    plt.grid(True)
    plt.title('SDSS plate/field locations')
    used_colors = []
    colors = plt.get_cmap('tab20').colors
    colors = colors[::2] + colors[1::2]
    for i in range(0, len(RA)):


        rf = np.deg2rad(2.0 if obs[i] == 'APO' else 1.3)/2

        ra, dec = RA[i], DEC[i]

        y = np.arcsin(
            np.sin(dec)*np.cos(rf)
            + np.cos(dec)*np.sin(rf)*np.cos(phi)
        )

        x = ra + np.arctan2(
            np.sin(phi)*np.sin(rf)*np.cos(dec),
            np.cos(rf) - np.sin(dec)*np.sin(y)
        )

        # Wrap RA to [-pi, pi]
        x = (x + np.pi) % (2*np.pi) - np.pi

        # Prevent lines crossing the Mollweide boundary
        jumps = np.where(np.abs(np.diff(x)) > np.pi)[0] + 1
        x = np.insert(x, jumps, np.nan)
        y = np.insert(y, jumps, np.nan)


        if gen[i] == 'sdssv':
            if 'RM' in prog[i].upper():
                label = 'RM'
                color = colors[0]#'blue'
                zorder=5
            elif 'MWM' in prog[i].upper():
                label = 'MWM' 
                color = colors[1]#'red'
                zorder=4
            elif 'AQMES-Medium'.upper() in prog[i].upper():
                label = 'AQMES-Medium'
                color = colors[2]#'pink'
                zorder=4
            elif 'AQMES-Wide'.upper() in prog[i].upper():
                label = 'AQMES-Wide'
                color = colors[3]#'orange'
                zorder=4
            elif 'AQMES-Bonus'.upper() in prog[i].upper():
                label = 'AQMES-Bonus'
                color = colors[4]#'magenta'
                zorder=4
            elif 'eFEDS'.upper() in prog[i].upper():
                label = 'eFEDS'
                color = colors[5]#'green'
                zorder=4
            elif 'OFFSET'.upper() in prog[i].upper():
                label = 'OFFSET'
                color = colors[6]#'black'
                zorder=3
            elif 'mwm-bhm' in fsur[i].lower():
                label = 'MWM-BHM FPS'
                color = colors[7]#'navy'
                zorder=2
            elif 'bhm-mwm' in fsur[i].lower():
                label = 'BHM-MWM FPS'
                color = colors[8]#'lightcoral'
                zorder=2
            else:
                label = None
                color = colors[9]#'saddlebrown'
                zorder = 2
        elif gen[i] == 'sdss6':
            if 'RM' in prog[i].upper():
                label = 'DUE Rhythm RM'
                zorder=6   
                color = colors[10]
            elif 'HGE' in prog[i].upper():
                label = 'HGE-DUE'
                color = colors[11]
            elif 'YSO' in prog[i].upper():
                label = 'DUE YSO'
                zorder=5
                color = colors[12]
            elif 'SEISMO' in prog[i].upper():
                label = 'DUE Seismo'
                zorder=5
                color = color[13]
            elif 'BINARIES' in prog[i].upper():
                label = 'DUE Binaries'
                zorder=5
                color = color[14]
            elif 'CLUSTERS' in prog[i].upper():
                label = 'DUE Clusters'
                zorder=5
                color = color[15]
            elif 'TRIGGER' in prog[i].upper():
                label = 'DUE Trigger/Scope'
                zorder=3
                color = color[16]
            elif 'HGE-DUE' in fsur[i]:
                label = 'HGE-DUE FPS'
                zorder=2
                color = color[17]
            elif 'DUE-HGE' in fsur[i]:
                label = 'DUE-HGE FPS'
                zorder=2
                color = color[18]
            elif 'DUE' in fsur[i]:
                label = 'DUE FPS'
                zorder=2
                color = color[19]
        else:
            label = None
            color = colors[9]
            zorder = 2
            
        if color in used_colors:
            label = None
        else:
            used_colors.append(color)
        ax.plot(x,y, color=color, label = label, zorder=zorder, lw=.9)
    plt.legend(loc=1,fontsize=10)
    ax.xaxis.set_zorder(10)
    ax.yaxis.set_zorder(10)
    xlab = ['14h','16h','18h','20h','22h','0h','2h','4h','6h','8h','10h']
    txt = ax.set_xticklabels(xlab)
    for t in txt:
        t.set_path_effects([PathEffects.withStroke(linewidth=1, foreground='w')])
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSS_s.png'),dpi=50,bbox_inches='tight')
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSS.png'),dpi=500,bbox_inches='tight')
    plt.close()

####################################################################################
    allpointings = Table()
    if len(idx) == 0:
        allpointings['RA'] = [np.nan]
        allpointings['DEC'] = [np.nan]
        allpointings['Nexp'] = [np.nan]
    else:
        allpointings['RA']  = RA * 180/np.pi
        allpointings['DEC'] = DEC * 180/np.pi
        allpointings['Nexp'] = nexp
        RA   = DEC = prog = fcad = fsur = status = None
        
    pointings = unique(allpointings, keys=['RA','DEC'])
    pointings.add_column(0, name='Nobs')
    pointings['Nexp'] = 0

    pointings.add_column(0.0, name='x')
    pointings.add_column(0.0, name='y')
    for row in pointings:
        idx = np.where((allpointings['RA'].data == row['RA']) &
                       (allpointings['DEC'].data == row['DEC']))[0]
        row['Nobs'] = len(idx)
        row['Nexp'] = np.sum(allpointings[idx]['Nexp'].data)
        if row['RA']*np.pi / 180 < np.pi:
            row['x'] = row['RA']*np.pi / 180
        else:
            row['x'] = row['RA']*np.pi / 180 - 2*np.pi
        row['y'] = row['DEC']*np.pi / 180
                
    
    fig, ax = plt.subplots(figsize=(9.5*1.0,5.5*1.25),layout='constrained', subplot_kw={'projection': 'mollweide'})
    with np.errstate(invalid="ignore"):
        plt.scatter(pointings['x'].data, pointings['y'].data, s=30,
                    c=pointings['Nobs'].data, marker= 'x',
                    cmap=plt.cm.jet,alpha=.5)

    plt.grid(True)
    plt.title('SDSS field locations')
    cb = plt.colorbar(location='bottom')
        
    xlab = ['14h','16h','18h','20h','22h','0h','2h','4h','6h','8h','10h']
    txt = ax.set_xticklabels(xlab)
    for t in txt:
        t.set_path_effects([PathEffects.withStroke(linewidth=1, foreground='w')])
    cb.set_label('Number of Field-MJD ')
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSS3.png'),dpi=500,bbox_inches='tight')
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSS3_s.png'),dpi=50,bbox_inches='tight')
    plt.close()

####################################################################################
def plot_sky_targets(nobs=False, maxn=1000):
    splog.info('Producing Observed Target Density Plots')
    RA1 = None
    if not nobs:
        if not ptt.exists(ptt.join(fieldlist_name.outdir,'SDSS2.png')):
            RA1  = np.asarray([np.nan])
            DEC1 = np.asarray([np.nan])
            Nobs = np.zeros_like(DEC1)

    if RA1 is None:
        if ptt.exists(summary_names.spAllfile_parquet):
               
            dataset = ds.dataset(summary_names.spAllfile_parquet, format="parquet")

            scanner = dataset.scanner(columns=['RACAT', 'DECCAT', 'NSPECOBS'])

            RA_chunks = []
            DEC_chunks = []
            Nobs_chunks = []

            for batch in scanner.to_batches():
                RA_chunks.append(batch['RACAT'])
                DEC_chunks.append(batch['DECCAT'])
                Nobs_chunks.append(batch['NSPECOBS'])

            RA1  = pa.chunked_array(RA_chunks).to_numpy().copy()
            DEC1 = pa.chunked_array(DEC_chunks).to_numpy().copy()
            Nobs = pa.chunked_array(Nobs_chunks).to_numpy().copy()

        elif ptt.exists(summary_names.spAllfile):
            with fits.open(summary_names.spAllfile,memmap=True) as hdul:
                table_data = hdul[1].data
                RA1  = table_data.field('RACAT')
                DEC1 = table_data.field('DECCAT')
                Nobs = table_data.field('NSPECOBS')
                table_data = None
            if len(RA1) == 0:
                RA1 =np.asarray([np.nan])
                DEC1=np.asarray([np.nan])
                Nobs=np.zeros_like(DEC1)
        else:
            RA1  = np.asarray([np.nan])
            DEC1 = np.asarray([np.nan])
            Nobs = np.zeros_like(DEC1)
            
    RA1 *= np.pi / 180
    DEC1 *= np.pi / 180
    for i in range(0, len(RA1)):
        if RA1[i] >= np.pi:
            RA1[i]=RA1[i]-2*np.pi

    fig, ax = plt.subplots(figsize=(9.5*1.0,5.5*1.25),layout='constrained', subplot_kw={'projection': 'mollweide'})
    
    idx = np.argsort(Nobs)
    maxn = np.nanmax(ma.where(Nobs < np.min([maxn, max(Nobs)]), Nobs, np.nan))
    with np.errstate(invalid="ignore"):
        plt.scatter(RA1[idx], DEC1[idx], s=.05, c=Nobs[idx], cmap=plt.cm.jet,
                    edgecolors='none', linewidths=0, vmin = 1, vmax = maxn)
    plt.grid(True)
    plt.title('SDSS Observed Targets')
    cb = plt.colorbar(location='bottom')
    xlab = ['14h','16h','18h','20h','22h','0h','2h','4h','6h','8h','10h']
    txt = ax.set_xticklabels(xlab)
    for t in txt:
        t.set_path_effects([PathEffects.withStroke(linewidth=1, foreground='w')])
    cb.set_label('Nobs')
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSS2_s.png'),dpi=50,bbox_inches='tight')
    plt.savefig(ptt.join(fieldlist_name.outdir,'SDSS2.png'),dpi=500,bbox_inches='tight')
    plt.close()
