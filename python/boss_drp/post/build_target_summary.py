import re

from boss_drp.summary import Summary_names, summary_names, fieldlist_name
from boss_drp.post.fieldmerge import build_custom_fieldlist
from boss_drp.post.specprimary import specprimary
from boss_drp.field import fieldgroup
from boss_drp.utils.splog import splog
from boss_drp.utils import jdate, get_dm
from boss_drp.utils.targetflags_meta import hdr2ver

# Replace the default tqdm with a term/fileIO smart version
import boss_drp.utils.parquet.stream
from boss_drp.utils.tqdm import progress 
boss_drp.utils.parquet.stream.tqdm = progress

from boss_drp.utils.parquet.stack import stack_all_parquet
from boss_drp.utils.parquet.to_fits import parquet_to_fits
from boss_drp.utils.parquet.write import write_parquet
from boss_drp.utils.parquet.table import build_table_from_fits
from boss_drp.utils.parquet.schema import Schema
from boss_drp.post.fieldmerge_tools.spAll2lite import spAll_toLite
from boss_drp.post import get_Targeting_file, TargetFlagsUpdater
from boss_drp.post import plot_sky_targets, plot_sky_locations
from boss_drp.utils.parse import parse

import json
import hashlib
import time
from datetime import date, timedelta, datetime
from pathlib import Path
import numpy as np
import os
from functools import partial
import textwrap
import shutil
import inspect
import json
import re

import pyarrow.parquet as pq
import pyarrow.dataset as ds


# import pandas as pd
from astropy.io import fits
from astropy.time import Time


def clean_wrap(text, prefix='', pad=0, width = 100):
    total_prefix_len = len(prefix) #+ pad

    return prefix + textwrap.fill(
        text,
        width=width - pad # - total_prefix_len,
        #subsequent_indent=' ' * total_prefix_len
    )

# ----------------------------
# Hashing utility
# ----------------------------
def file_md5(path, chunk_size=8_388_608):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(chunk_size), b""):
            h.update(chunk)
    return h.hexdigest()

def compute_hashes(fits_files):
    return {str(f): file_md5(f) for f in fits_files}

spAll_schema = Schema()
spLine_schema = Schema()
spLite_schema = Schema()
spAll_freeze_schema = Schema()


def get_max_mjd_by_sdss_id(dataset, batch_size=200_000):
    max_mjd = {}
    max_count = {}

    scanner = dataset.scanner(
        columns=["SDSS_ID", "MJD"],
        batch_size=batch_size,
    )

    for batch in scanner.to_batches():
        sdss_ids = batch["SDSS_ID"].to_pylist()
        mjds = batch["MJD"].to_pylist()

        for sdss_id, mjd in zip(sdss_ids, mjds):
            if sdss_id is None or mjd is None:
                continue

            if sdss_id not in max_mjd:
                # First row we've seen for this SDSS_ID
                max_mjd[sdss_id] = mjd
                max_count[sdss_id] = 1

            elif mjd > max_mjd[sdss_id]:
                # New maximum: all previous max rows are no longer valid
                max_mjd[sdss_id] = mjd
                max_count[sdss_id] = 1

            elif mjd == max_mjd[sdss_id]:
                # Another row tied for the maximum
                max_count[sdss_id] += 1
         
    total_output_rows = sum(max_count.values())
    return max_mjd, max_count, total_output_rows

# --------------------------
# Clean Functions
# --------------------------
def clean_lite_schema(dataset, schema):
    columns = {name: ds.field(name) for name in dataset.schema.names}
    for col in schema.mapping['spAllColumn'].tolist():
        columns.pop(col)
    for col in schema.mapping['spLiteColumn'].tolist():
        columns[f'{col}'] = columns.pop(f'{col}_LITE')
    for col in list(columns.keys()):
        if col not in schema.column_meta.keys():
            columns.pop(col)
    return columns

# --------------------------
# Modifier Functions
# --------------------------
def filter_latest(dataset, parquet_files=None, hdr={}, batch_size=200_000, **kwrds):
    splog.info("Finding latest MJD for each SDSS_ID...")
    max_mjd, max_count, latest_rows = get_max_mjd_by_sdss_id( dataset, batch_size=batch_size)
    splog.info(f"Found {len(max_mjd):,} unique SDSS_IDs")

    specprimary.set_latest_info(max_mjd, max_count)
    total_rows = latest_rows
    for key in hdr.keys():
        if key == 'Nobj':
            hdr[key] = total_rows
        if key == 'Nlines':
            hdr[key] = len(dataset.names)

    _hdr = hdr2ver(hdr)
    for key in _hdr.keys():
        bv =  hdr.get(key, None)
        if bv is not None:
            bv = bv.strip()
            if bv == '':
                splog.info(f'Determining {key} from frozen/daily files')
                bv = set()
                for fp in parquet_files:
                    pf = pq.ParquetFile(fp)
                    bv1 = pf.schema_arrow.metadata.get(key.encode(),None)
                    if bv1 is not None:
                        bv.add(int(bv1))
                hdr[key] = str(max(bv))

    return hdr, max_mjd

def compute_specPrim(dataset, parquet_files=None, schema=None, hdr={}, **kwrds):
    specprimary.compute(dataset, schema)
    hdr, _ = hdr_mod(dataset, parquet_files=parquet_files, hdr=hdr)
    return hdr, None

def filter_specPrim(dataset, parquet_files=None, hdr={}, schema=None, batch_size=200_000, *args, **kwrds):
    hdr, max_mjd = filter_latest(dataset, parquet_files=parquet_files, hdr=hdr, schema=schema, batch_size=batch_size)
    specprimary.compute(dataset, schema)
    return hdr, max_mjd

def hdr_mod(dataset, parquet_files=None, hdr={}, schema=None, *args, **kwrds):
    total_rows = dataset.count_rows()
    for key in hdr.keys():
        if key == 'Nobj':
            hdr[key] = total_rows
        if key == 'Nlines':
            hdr[key] = len(dataset.names)


    _hdr = hdr2ver(hdr)
    for key in _hdr.keys():
        bv =  hdr.get(key, None)
        if bv is not None:
            bv = bv.strip()
            if bv == '':
                splog.info(f'Determining {key} from frozen/daily files')
                bv = set()
                for fp in parquet_files:
                    pf = pq.ParquetFile(fp)
                    bv1 = pf.schema_arrow.metadata.get(key.encode(),None)
                    if bv1 is not None:
                        bv.add(int(bv1))
                hdr[key] = str(max(bv))

    return hdr, None


def bkup_summaries(output_parquet):
    if Path(output_parquet).exists():
        summary_names.bk.mkdir()
        shutil.copy2(summary_names.spAllfile_parquet, summary_names.bk.spAllfile_parquet)
        shutil.copy2(summary_names.spAlllitefile_parquet, summary_names.bk.spAlllitefile_parquet)
        if Path(summary_names.splinefile_parquet).exists():
            shutil.copy2(summary_names.splinefile_parquet, summary_names.bk.splinefile_parquet)

# ----------------------------
# Rebuild check
# ----------------------------
def parquet_needs_rebuild(parquet_path, current_hashes, current_sdssc2bv, prefix = ''):
    if not parquet_path.exists():
        p = parquet_path

        try:
            rel = p.relative_to(os.getenv('BOSS_SPECTRO_SCRATCH'))
            display = Path("$BOSS_SPECTRO_SCRATCH") / rel
        except ValueError:
            try:
                rel = p.relative_to(os.getenv('BOSS_SPECTRO_REDUX'))
                display = Path("$BOSS_SPECTRO_REDUX") / rel
            except ValueError:
                display = p  # fallback
        splog.error(f"{prefix}Missing {display}")
        return True, None

    pf = pq.ParquetFile(parquet_path)
    metadata = pf.schema_arrow.metadata

    targv = hdr2ver(metadata)

    stored_hashes = json.loads(
        metadata[b"fits_hashes"].decode()
    )

    if metadata is None or b"fits_hashes" not in metadata:
        splog.error(f'metadata: {metadata}')
        splog.error(f'{prefix}invalid meta for {parquet_path}')
        return True, None


    if 'spAllLine' not in parquet_path.name and current_sdssc2bv is not None:
        for key in current_sdssc2bv:
            if key.encode() not in metadata:
                splog.error(f'metadata: {metadata}')
                splog.error(f'{prefix}invalid meta for {parquet_path}')
                return True, None
    if 'spAllLine' not in parquet_path.name:
        stored_sdssc2bv = {}
        if current_sdssc2bv is None:
            current_sdssc2bv = {}
        for key, val in targv.items():
            stored_ = int(val.decode())
            stored_sdssc2bv[key] = stored_
            targv[key] = val
            if key not in current_sdssc2bv:
                current_sdssc2bv[key] = stored_
        parquet_path.touch()
        return ((stored_hashes != current_hashes) or (stored_sdssc2bv != current_sdssc2bv)), stored_sdssc2bv
    
    parquet_path.touch()
    return (stored_hashes != current_hashes), None 


    # if 'spAllLine' not in parquet_path.name:
    #     stored_sdssc2bv = int(metadata[b"SDSSC2BV"].decode())
    #     if current_sdssc2bv is None:
    #         current_sdssc2bv = stored_sdssc2bv

    #     parquet_path.touch()
    #     return ((stored_hashes != current_hashes) or (stored_sdssc2bv != current_sdssc2bv)), stored_sdssc2bv
    # else:
    #     parquet_path.touch()
    #     return (stored_hashes != current_hashes), None 

def get_frozen_mjd(path, parquet_name=None, obs=''):
    if not path.exists():
        return []
    with open(path, 'r') as f:
        mapping = json.load(f)   
        return mapping[parquet_name][f'{obs}MJDs']
    return[]

def extract_mjd(p, run2d):
    pattern = re.compile(rf'(?<={re.escape(run2d)}-)(\d+)(?=_)')
    m = pattern.search(p.name)
    return int(m.group(1)) if m else None

def get_latest_frozen_mjd(partition_file_name_model, _args, frozen_partition_dir, run2d):
    frozen_files = list(frozen_partition_dir.rglob(str(partition_file_name_model).format(**_args)))
    frozen_mjds = [extract_mjd(f, run2d) for f in frozen_files]
    frozen_mjds = [mjd for mjd in frozen_mjds if mjd is not None]
    if not frozen_mjds:
        return frozen_partition_dir / "null.parquet", None
    _args['mjd'] = max(frozen_mjds)
    return frozen_partition_dir / str(partition_file_name_model).format(**_args), max(frozen_mjds)

def compose(*funcs):
    def inner(x):
        for f in funcs:
            x = f(x)
        return x
    return inner




def build_target_summary(indir,run2d,epoch=False, allsky=False, custom=None, force_rebuild=False, keep_active=False,
                        datamodel=None, line_datamodel=None, logfile = None, outroot = None, dev=False,
                        to_fits=False, mjdstart = None, mjdend = None, clobber=False, MJD_dir=None, spline=True,
                        update_target_flags = False,  freeze_output= False, bkup = False,
                        *args, **kwrds):
    start = time.time()

    if logfile is None:
        if outroot is not None:
            logfile = Path(outroot).with_suffix('.log')
        else:
            if epoch is True:
                logfile = Path(indir) / run2d / 'summary' / 'epoch' / f'spAll_epoch-{run2d}.log'
            elif custom is None:
                logfile = Path(indir) / run2d / 'summary' / 'daily' / f'spAll-{run2d}.log'
            else:
                logfile = (
                    Path(indir)
                    / run2d
                    / 'summary'
                    / fieldgroup(custom, custom=True)
                    / f'spAll_{custom}-{run2d}.log'
                )

        if dev:
            logfile = Path(str(logfile).replace('spAll', 'spAll_dev'))

    logfile = Path(logfile)
    if logfile.parent != Path():
        logfile.parent.mkdir(parents=True, exist_ok=True)

    splog.open(logfile=logfile, backup=False)
    splog.log(f'Log file {logfile} opened '+ time.ctime())

    gen = 'sdss6' if 'SDSS6' in indir.upper() else 'sdss5'
        
    summary_names.datamodel = get_dm('spall_dm.par',path=datamodel, generation=gen)
    summary_names.line_datamodel = get_dm('spzline_dm.par',path=line_datamodel, generation=gen)
    if datamodel is not None:
        summary_names.datamodel = datamodel
    if line_datamodel is not None:
        summary_names.line_datamodel = line_datamodel

    spAll_schema.yanny_file = summary_names.datamodel
    spAll_schema.datamodel_arrow_schema('EXT1')
    spAll_schema.datamodel_header_metadata('HDR0')

    spLite_schema.yanny_file = summary_names.datamodel
    spLite_schema.datamodel_arrow_schema('EXTLITE')
    spLite_schema.datamodel_header_metadata('HDR0')
    spLite_schema.get_mapping()

    if spline:
        spLine_schema.yanny_file = summary_names.line_datamodel
        spLine_schema.datamodel_arrow_schema('EXT1')
        spLine_schema.datamodel_header_metadata('HDR0')

    spAll_freeze_schema.yanny_file = summary_names.datamodel
    spAll_freeze_schema.datamodel_arrow_schema('EXT1')
    spAll_freeze_schema.datamodel_header_metadata('HDR0')
    for row in spLite_schema.mapping:
        spAll_freeze_schema.column_meta[row['spLiteColumn']+'_LITE'] = spLite_schema.column_meta[row['spLiteColumn']]

    summary_names.set(indir, run2d, tmpext='.tmp', epoch=epoch, allsky=allsky, 
                      custom=custom, outroot=outroot, dev=dev, MJD_dir=MJD_dir)


    partition_dir = Path(summary_names.MJD_dir)
    partition_dir.mkdir(parents=True, exist_ok=True)

    frozen_partition_dir = Path(summary_names.outdir) / 'mjd' 

    ## Load Fieldlist
    fieldlist_name.build(indir, run2d, epoch=epoch, custom_name=custom)
    fieldlist_file = fieldlist_name.name
    fieldlist_parquet = fieldlist_name.parquet
    if allsky is False:
        fmjd = None
        if Path(fieldlist_parquet).exists():
            splog.info(f'Reading {fieldlist_parquet}')
            try:
                fmjd = pq.read_table(fieldlist_parquet).to_pandas().to_records(index=False)
            except:
                fmjd = None
                time.sleep(90)
                try:
                    fmjd = pq.read_table(fieldlist_parquet).to_pandas().to_records(index=False)
                except:
                    fmjd = None
                    pass
            
        if fmjd is None:
            splog.info(f'Failure loading {fieldlist_parquet}, trying fits fallback')
            if Path(fieldlist_file).exists():
                splog.info(f'Reading {fieldlist_file}')
                try:
                    fmjd = fits.getdata(fieldlist_file)
                except:
                    time.sleep(90)
                    try:
                        fmjd = fits.getdata(fieldlist_file)
                    except:
                        pass
        if fmjd is None:
            splog.error(f'No Valid FieldList file exists at {fieldlist_file} or {fieldlist_parquet}')
            exit()
    else:
        fmjd = build_custom_fieldlist(indir, custom, run2d, run2d)
    
    if mjdstart:
        fmjd = fmjd[fmjd['MJD'] >= mjdstart]
    if mjdend:
        fmjd = fmjd[fmjd['MJD'] <= mjdend]

    if not mjdstart:
        patterns = [summary_names.daily_spAll_parquet.format(run2d=run2d, mjd='*',obs='*'),
                    summary_names.daily_spline_parquet.format(run2d=run2d, mjd='*',obs='*')]
        if not spline:
            patterns = [patterns[0]]
    else:
        patterns = []
        for mjd in range(mjdstart, int(float(Time( str(date.today())).jd)-2400000.5)+1):
            tpatterns = [summary_names.daily_spAll_parquet.format(run2d=run2d, mjd=f'{mjd}',obs='*')]
            if spline:
                tpatterns.append(summary_names.daily_spline_parquet.format(run2d=run2d, mjd=f'{mjd}',obs='*'))
            patterns.extend(tpatterns)

    if clobber:
        splog.info('Removing old daily spAll parquet files')
        for p in patterns:
            for f in partition_dir.rglob(p):
                if f.is_file():
                    f.unlink()

    f_mjds = {}
    #Find frozen MJDs from frozen_partition_dir and remove any non-frozen parquet files for those MJDs in partition_dir to avoid confusion
    for obs_f in ['APO', 'LCO']:
        f_mjds[obs_f] = []

        f_args = dict(run2d=run2d, mjd='*',obs='manual')
        for sdir, t in [('spAll',summary_names.daily_spAll_parquet), ('spLine',summary_names.daily_spline_parquet)]:
            f_parc, mjd_f = get_latest_frozen_mjd(t, f_args,
                                            frozen_partition_dir/ '{obs}'.format(**f_args) / sdir, run2d)
            f_mjds[obs_f].extend(get_frozen_mjd(f_parc.parent / f_parc.with_suffix('.json'), f_parc.name, obs=f'{obs_f}_'))
            
        if frozen_partition_dir.exists():
            if not partition_dir.samefile(frozen_partition_dir):
                for sdir, t in [('spAll',summary_names.daily_spAll_parquet), ('spLine',summary_names.daily_spline_parquet)]:
                    f_parc_alt, mjd_f_alt = get_latest_frozen_mjd(t, f_args, 
                                                        partition_dir / '{obs}'.format(**f_args) / sdir, run2d)
                    f_mjds[obs_f].extend(get_frozen_mjd(f_parc_alt.parent / f_parc_alt.with_suffix('.json'), f_parc_alt.name,obs=f'{obs_f}_'))

        if len(f_mjds[obs_f]) > 0:
            f_mjds_arr = np.asarray(f_mjds[obs_f]).astype(int)
            f_mjds[obs_f] = set(f_mjds_arr)
            splog.info(f'Found {len(set(f_mjds_arr))} frozen MJDs for {obs_f}: {sorted(f_mjds[obs_f])}')
            for p in patterns:
                for f in partition_dir.rglob(p):
                    mjd = None
                    if f.is_file():
                        result = parse(summary_names.daily_spAll_parquet, f.name)
                        if result is None:
                            result = parse(summary_names.daily_spline_parquet, f.name)
                            if result is None:
                                continue
                        if result['obs'] == 'manual':
                            continue
                        
                        if int(result['mjd']) in f_mjds_arr:
                            f.unlink()
    

    i = 0
    meta_spall = None
    meta_spLine = None
    rebuilt = False

    nmissing = 0
    nfound = 0
    nfrozen = 0
    current_sdssc2bv = None

    if update_target_flags:
        # Update Targeting flags if requested, using the spTargeting file for the run2d which should have the most up-to-date flags.
        #  This will be merged in as part of the spAll_toLite conversion
        sptarget= get_Targeting_file(run2d, boss_spectro_redux=indir)
        splog.info(f'Loading spTargeting file ({sptarget}) for updated flags')
        matches = [name for name in spAll_schema.column_meta.keys() if re.fullmatch(r'.*_TARGET_FLAGS', name)]
        updater = TargetFlagsUpdater(search_parquet = sptarget,flag_cols=matches)
        current_sdssc2bv = updater.version_metadata


    sdssc2bv_max = {}
    for mjd, obs in sorted(set(zip(fmjd['MJD'], fmjd['OBSERVATORY']))):
        # 
        fmjd_summ = Summary_names()
        spAll_fits_files = []
        spline_fits_files = []
        fields = []
        missing = []
        if mjd in f_mjds[obs]:
            splog.info(f"[{mjd}:{obs}] Found frozen MJD, skipping to next.")
            nfrozen += len(fmjd[(fmjd['MJD'] == mjd) & (fmjd['OBSERVATORY'] == obs)]['FIELD'])
            continue
        for field in fmjd[(fmjd['MJD'] == mjd) & (fmjd['OBSERVATORY'] == obs)]['FIELD']:
            if (custom is not None) and (obs.lower() in ['apo', 'lco']):
                field = f"{custom}_{obs.lower()}"
            elif custom is not None:
                field = f"{custom}"
            else:
                field = int(field)
            fmjd_summ.set(indir, run2d, field=field,mjd=str(mjd), epoch=epoch, allsky=allsky, 
                          custom=custom, outroot=outroot, dev=dev, obs=obs)
    
            found = False
            if os.path.exists(fmjd_summ.spAllfile):
                spAll_fits_files.append(fmjd_summ.spAllfile)
                found = True
            if spline:
                if os.path.exists(fmjd_summ.splinefile):
                    spline_fits_files.append(fmjd_summ.splinefile)
                    found = True

            if not found:
                missing.append(field)
                nmissing += 1
            else:
                fields.append(field)
                nfound += 1

            i+=1

        padLength = len(inspect.currentframe().f_code.co_name) + 2 
        if (len(spAll_fits_files) + len(spline_fits_files)) == 0:
            splog.info(f"[{mjd}:{obs}] No files found, skipping.")
            splog.info(clean_wrap(f"{', '.join(map(str, missing))}", pad = padLength, 
                                  prefix = f"[{mjd}:{obs}] Missing Fields: "))
                                  
            continue
        _args = dict(run2d=run2d, mjd=f'{mjd}',obs=f'{obs}')
        spAll_parquet_path = partition_dir /f'{obs}'/'spAll'/ summary_names.daily_spAll_parquet.format(**_args)
        spAll_parquet_path.parent.mkdir(parents=True, exist_ok=True)
        if spline:
            spline_parquet_path = partition_dir /f'{obs}'/'spLine'/ summary_names.daily_spline_parquet.format(**_args)
            spline_parquet_path.parent.mkdir(parents=True, exist_ok=True)

        spAll_fits_hashes = compute_hashes(spAll_fits_files)
        spline_fits_hashes = compute_hashes(spline_fits_files)
        _to_rebuild, _sdssc2bv = parquet_needs_rebuild(spAll_parquet_path, spAll_fits_hashes, current_sdssc2bv, prefix=f'[{mjd}:{obs}] ')
        if spline:
            _to_rebuid_line, _ = parquet_needs_rebuild(spline_parquet_path, spline_fits_hashes, current_sdssc2bv, prefix=f'[{mjd}:{obs}] ')
            _to_rebuild = _to_rebuild or _to_rebuid_line
        if (_to_rebuild):
            if spAll_parquet_path.is_file():
                splog.info(f"[{mjd}:{obs}] Rebuilding parquet...")
            else:
                splog.info(f"[{mjd}:{obs}] Building parquet...")
            fields = map(str, fields)
            splog.info(clean_wrap(f"{', '.join(fields)}", pad = padLength,
                                  prefix = f"[{mjd}:{obs}] Found Fields: "))
            if len(missing) > 0:
                missing = map(str, missing)
                splog.info(clean_wrap(f"{', '.join(missing)}", pad = padLength, 
                                    prefix = f"[{mjd}:{obs}] Missing Fields: "))

            table, hdr = build_table_from_fits(spAll_fits_files)
            try:
                now = datetime.now(datetime.UTC)
            except:
                now = datetime.utcnow()
            update = now.strftime("%Y-%m-%dT%H:%M:%S")
            this_sdssc2bv = hdr2ver(hdr)
            if update_target_flags:
                this_sdssc2bv = update.version_metadata
            for card, key in this_sdssc2bv.items():
                if card not in sdssc2bv_max:
                    sdssc2bv_max[card] = set()
                sdssc2bv_max[card].add(int(key))
            meta_spall = this_sdssc2bv | {'Date':update,'RUN2D':run2d, 
                          "fits_hashes": json.dumps(spAll_fits_hashes)}

            modifier = partial(spAll_toLite, spLite_schema=spLite_schema)

            if update_target_flags:
                splog.info(f"[{mjd}:{obs}] Updating targeting flags from {sptarget}")
                modifier = compose(
                    partial(spAll_toLite, spLite_schema=spLite_schema),
                    updater.modify, updater.set
                )

            write_parquet(table, spAll_parquet_path, modifier,  
                          spAll_schema, metadata=meta_spall, vo=False)

            if spline:
                table, hdr = build_table_from_fits(spline_fits_files)
                meta_spLine = {'Date':update,'RUN2D':run2d, 
                            'NLines':hdr['DIMS0'], 'Nobj':hdr['DIMS1'],
                            "fits_hashes": json.dumps(spline_fits_hashes)}

                write_parquet(table, spline_parquet_path, None,
                            spLine_schema, metadata=meta_spLine, vo=False)

            splog.info(f"[{mjd}:{obs}] Done.")
            rebuilt = True
        else:
            for card, key in _sdssc2bv.items():
                if card not in sdssc2bv_max:
                    sdssc2bv_max[card] = set()
                sdssc2bv_max[card].add(int(key))

            splog.info(f"[{mjd}:{obs}] Up to date. No rebuild needed.")


        # This is just left in here incase a "frozen" parquet is put in scratch, but the default location should be
        # to include these in the BOSS_SPECTRO_REDUX equivalent 
        f_args = dict(run2d=run2d, mjd=f'{mjd}',obs='manual')
        try:

            if not partition_dir.samefile(frozen_partition_dir):
                frozen_spAll = partition_dir/'{obs}'.format(**f_args)/'spAll'/summary_names.daily_spAll_parquet.format(**f_args)
                if frozen_spAll.exists():
                    frozen_spAll.touch()
                if spline:
                    frozen_spLine = partition_dir/'{obs}'.format(**f_args)/'spLine'/summary_names.daily_spline_parquet.format(**f_args)
                    if frozen_spLine.exists():
                        frozen_spLine.touch()
        except FileNotFoundError:
            pass
    splog.info(f'Found {nfound} Fields ({nmissing} missing and {nfrozen} frozen) and added to intermediate daily parquet files')

    if keep_active:
        if (i == 0) or (mjdstart is not None):
            splog.debug('Updating last read time of all intermediate parquet files (to keep active in scratch)')
            for p in partition_dir.rglob("*"):
                if p.is_file():
                    p.touch()

    try:
        now = datetime.now(datetime.UTC)
    except:
        now = datetime.utcnow()
    update = now.strftime("%Y-%m-%dT%H:%M:%S")
    if meta_spall is None:
        targv = hdr2ver(spAll_schema.column_meta)
        meta_spall = {'Date':update, 'RUN2D':run2d}
        for v in tagv.keys():
            meta_spall[v] = ''
    elif 'fits_hashes' in meta_spall:
        _ = meta_spall.pop('fits_hashes',None)
    if len(sdssc2bv_max) > 0:
        for key, val in sdssc2bv_max.items():
            if len(val) > 0:
                meta_spall[key] = str(max(val))
    meta_spall['Date'] = update
    if spline:
        if meta_spLine is None:
            meta_spLine = {'Date':update,'RUN2D':run2d, 
                        'NLines':'', 'Nobj':''}
        elif 'fits_hashes' in meta_spall:
            _ = meta_spall.pop('fits_hashes',None)
        meta_spLine['Date'] = update

    # Only rebuild global Parquet if something changed
    no_exists = ((not Path(summary_names.spAllfile_parquet).exists()) or 
                (not Path(summary_names.spAlllitefile_parquet).exists()))
    if spline:
        no_exists = (no_exists or  
                     (not Path(summary_names.splinefile_parquet).exists()))
    if no_exists:
        splog.info('Global Parquet files do not exist, rebuilding...')
        rebuilt = True   
    if rebuilt or force_rebuild:
        _args = dict(run2d='*', mjd='*',obs='*')
        t_frozen_partition_dir = frozen_partition_dir / '{obs}'.format(**f_args) if frozen_partition_dir is not None else None
        modifier = filter_specPrim if custom is not None else compute_specPrim
        f_out = stack_all_parquet(
            summary_names, partition_dir,  Path("*") / "spAll" / summary_names.daily_spAll_parquet,
            _args, summary_names.spAllfile_parquet, spAll_schema,
            meta_spall, frozen_partition_dir=t_frozen_partition_dir / 'spAll' if frozen_partition_dir is not None else None,
            freeze_output=freeze_output, freeze_args = f_args, bkup=bkup_summaries if bkup else None, 
            freeze_schema = spAll_freeze_schema, 
            modifier = modifier, aux = specprimary.set, print_func = splog.info,
        )

        modifier = filter_specPrim if custom is not None else compute_specPrim
        
        stack_all_parquet(
            summary_names, partition_dir,  Path("*") / "spAll" / summary_names.daily_spAll_parquet,
            _args, summary_names.spAlllitefile_parquet, spLite_schema,
            meta_spall, frozen_partition_dir=t_frozen_partition_dir / 'spAll' if frozen_partition_dir is not None else None,
            clean_function=clean_lite_schema, freeze_args = f_args, modifier = modifier,
            just_frozen = f_out, aux = specprimary.set, print_func = splog.info,
        )
        if spline:
            modifier = filter_latest if custom is not None else hdr_mod
            stack_all_parquet(
                summary_names, partition_dir,  Path("*") / "spLine" / summary_names.daily_spline_parquet,
                _args, summary_names.splinefile_parquet, spLine_schema,
                meta_spLine, frozen_partition_dir=t_frozen_partition_dir / 'spLine' if frozen_partition_dir is not None else None,
                freeze_args = f_args,freeze_output = freeze_output, modifier = modifier, 
                aux = specprimary.set, print_func = splog.info,
            )

    if to_fits:
        splog.info('Converting Parquet Summary Files to Fits')
        splog.info('Converting spAll')
        col_widths = parquet_to_fits(summary_names.spAllfile_parquet, summary_names.spAllfile,
                        hdr_cards=list(spAll_schema.primary_hdr.keys()), print_func=splog.info,
                        column_desc={ name: meta["description"] for name, meta in spAll_schema.column_meta.items()},
                        column_unit={ name: val for name, meta in spAll_schema.column_meta.items() 
                                    if (val := meta.get("fitsunits")) not in ("", None)},
                        column_null={ name: val for name, meta in spAll_schema.column_meta.items()
                                     if (val := meta.get("null")) not in ("", None)})



        splog.info('Converting spAll-lite')
        _ = parquet_to_fits(summary_names.spAlllitefile_parquet, summary_names.spAlllitefile,
                        hdr_cards=list(spLite_schema.primary_hdr.keys()), **col_widths, print_func=splog.info,
                        column_desc={ name: meta["description"] for name, meta in spLite_schema.column_meta.items()},
                        column_unit={ name: val for name, meta in spLite_schema.column_meta.items() 
                                    if (val := meta.get("fitsunits")) not in ("", None)},
                        column_null={ name: val for name, meta in spLite_schema.column_meta.items() 
                                     if (val := meta.get("null")) not in ("", None)})

        if spline:
            splog.info('Converting spAllLine')
            _ = parquet_to_fits(summary_names.splinefile_parquet, summary_names.splinefile,
                                hdr_cards=list(spLine_schema.primary_hdr.keys()), print_func=splog.info,
                                column_desc={ name: meta["description"] for name, meta in spLine_schema.column_meta.items()},
                                column_unit={ name: val for name, meta in spLine_schema.column_meta.items() 
                                            if (val := meta.get("fitsunits")) not in ("", None)},
                                column_null={ name: val for name, meta in spLine_schema.column_meta.items() 
                                            if (val := meta.get("null")) not in ("", None)})

    if custom is None:
        plot_sky_locations()
        plot_sky_targets(nobs=True)

    splog.info(f'Elapsed Time: {str(timedelta(seconds=time.time()-start))}')
    splog.info('Successful completion of build_spall at '+ time.ctime())

if __name__ == "__main__":
    todaymjd = int(float(Time( str(date.today())).jd)-2400000.5)
    ndays =  None #10
    if ndays is not None:
        mjdstart = todaymjd - ndays
    else:
        mjdstart = None
    
    mjdend = None

    build_target_summary(os.getenv('BOSS_SPECTRO_REDUX'),os.getenv('RUN2D'),
                         epoch=False, allsky=False, custom=None, to_fits=False, 
                         force_rebuild=True,datamodel=None, line_datamodel=None, 
                         mjdstart = mjdstart, mjdend = mjdend, clobber= True, 
                         update_target_flags=True, freeze_output = False, bkup = True) 


