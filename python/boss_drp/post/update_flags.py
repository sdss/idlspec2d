#!/usr/bin/env python3
from boss_drp import MOUNTAIN, database_profile
from boss_drp.prep.readfibermaps.db_tools import get_targetflags
from boss_drp.database import orm
from boss_drp.utils import load_env, get_dm
from boss_drp.utils.splog import splog
from boss_drp.summary import summary_names, Summary_names
from boss_drp.utils.targetflags_meta import get_TargetingFlags_meta

# Replace the default tqdm with a term/fileIO smart version
import boss_drp.utils.parquet.stream
from boss_drp.utils.tqdm import progress 
boss_drp.utils.parquet.stream.tqdm = progress

from boss_drp.utils.parquet.write import write_parquet
from boss_drp.utils.parquet.stream import stream_writer
from boss_drp.utils.parquet.schema import Schema
spAll_schema = Schema()
spLite_schema = Schema()

import re
import os

try:
    #from sdssdb.peewee.sdss5db.targetdb import database
    database = orm.targetdb.database
    if not MOUNTAIN:
        test = database.set_profile(database_profile)
    nodb=False
except:
    if load_env('DATABASE_PROFILE', default='pipelines').lower() in ['pipelines','operations']:
        splog.log('ERROR: No SDSSDB access')
        exit()
    else:
        splog.log('ERROR: No SDSSDB access')
    nodb= True

from astropy.table import Table# , Column, join
#from astropy.io import fits
from os import getenv, remove
import os.path as ptt
#from glob import glob
import numpy as np
import time
import shutil
import pyarrow.parquet as pq
import pyarrow.dataset as ds
import pyarrow.compute as pc
import pyarrow as pa

import pandas as pd
from pathlib import Path


def get_Targeting_file(run2d, boss_spectro_redux=getenv('BOSS_SPECTRO_REDUX')):
    sn = summary_names.clone(epoch=False,allsky=False,custom='allepoch')
    return str(Path(sn.spAllfile).parent / f'spTargeting-{run2d}.parquet')


class TargetFlagsUpdater:
    def __init__(
        self,
        search_parquet=None,
        search_table=None,
        *,
        key="SDSS_ID",
        flag_cols=("SDSS5_TARGET_FLAGS",),
        meta_cols=None,
    ):
        self.key = key
        self.flag_cols = tuple(flag_cols)
        self.meta_cols = meta_cols or {
            col: "SDSSC2BV" for col in self.flag_cols
        }

        if search_parquet is not None:
            ids, flags, self.metadata = self._load_from_parquet(search_parquet)
        elif search_table is not None:
            ids, flags, self.metadata = self._load_from_table(search_table)
        else:
            raise ValueError("Provide either search_parquet or search_table")

        order = np.argsort(ids)
        self.ids = np.asarray(ids)[order]

        self.flags = {}
        for col, values in flags.items():
            values = np.asarray(values, dtype=np.uint8)[order]
            self.flags[col] = values[:, None] if values.ndim == 1 else values

    def _load_from_parquet(self, path):
        table = pq.read_table(path, columns=[self.key, *self.flag_cols])
        ids = table[self.key].to_numpy(zero_copy_only=False)

        flags = {
            col: np.asarray(table[col].to_pylist(), dtype=np.uint8)
            for col in self.flag_cols
        }

        file_metadata = pq.ParquetFile(path).metadata.metadata or {}
        metadata = {
            meta_col: file_metadata[meta_col.encode()].decode()
            for meta_col in set(self.meta_cols.values())
            if meta_col.encode() in file_metadata
        }
        return ids, flags, metadata


    def _load_from_table(self, table):
        if isinstance(table, Table):
            ids = np.asarray(table[self.key])
            flags = {}
            for col in self.flag_cols:
                data = table[col].data if hasattr(table[col], "data") else table[col]
                flags[col] = np.asarray(
                    np.ma.filled(data, 0) if np.ma.isMaskedArray(data) else data,
                    dtype=np.uint8,
                )
            metadata = {
                meta_col: table.meta.get(meta_col)
                for meta_col in set(self.meta_cols.values())
            }

        elif isinstance(table, pd.DataFrame):
            ids = table[self.key].to_numpy()
            flags = {
                col: np.asarray(table[col].to_list(), dtype=np.uint8)
                for col in self.flag_cols
            }
            metadata = {
                meta_col: table.attrs.get(meta_col)
                for meta_col in set(self.meta_cols.values())
            }

        else:
            raise TypeError(f"Unsupported type for search_table: {type(table)}")

        return ids, flags, metadata

    def _match_ids(self, ids):
        idx = np.searchsorted(self.ids, ids)
        valid = (ids > 0) & (idx < len(self.ids))

        pos = np.flatnonzero(valid)
        matched = np.zeros_like(valid, dtype=bool)
        matched[pos] = (self.ids[idx[pos]] == ids[pos])

        return idx, valid & matched

    def _set_ids(self, ids, updated, flag_col):
        idx, valid = self._match_ids(ids)

        for out_i, src_i in zip(np.flatnonzero(valid), idx[valid]):
            updated[out_i] = self.flags[flag_col][src_i].tolist()

        return updated

    def set(self, arr):
        """Replace every configured target-flag column for matching SDSS_IDs."""

        # dict batch from stream_writer
        if isinstance(arr, dict):
            ids = np.asarray(arr[self.key])

            for flag_col in self.flag_cols:
                if flag_col not in arr:
                    continue

                current = arr[flag_col]
                updated = current.tolist() if hasattr(current, "tolist") else list(current)

                arr[flag_col] = self._set_ids(ids, updated, flag_col)

            return arr

        # Arrow Table / RecordBatch-like input
        if hasattr(arr, "column_names") and self.key in arr.column_names:
            ids = np.asarray(arr[self.key])

            for flag_col in self.flag_cols:
                if flag_col not in arr.column_names:
                    continue

                current = arr[flag_col]
                updated = (
                    current.to_pylist()
                    if hasattr(current, "to_pylist")
                    else list(current)
                )
                updated = self._set_ids(ids, updated, flag_col)

                col_idx = arr.schema.get_field_index(flag_col)
                arr = arr.set_column(
                    col_idx,
                    flag_col,
                    pa.array(
                        updated,
                        type=arr.schema.field(flag_col).type,
                    ),
                )

            return arr

        # NumPy structured array / recarray
        if hasattr(arr, "dtype") and arr.dtype.names and self.key in arr.dtype.names:
            ids = np.asarray(arr[self.key])

            for flag_col in self.flag_cols:
                if flag_col not in arr.dtype.names:
                    continue

                current = np.asarray(arr[flag_col])
                updated = self._set_ids(ids, current.tolist(), flag_col)

                arr[flag_col] = np.asarray(updated, dtype=current.dtype)

            return arr

        raise TypeError(f"Unsupported input type for arr: {type(arr)}")
    
    def modify(self, table):
        """Add the source targeting metadata to an Arrow table, if needed."""
        metadata = dict(table.schema.metadata or {})
        metadata.update({
            key.encode(): str(value).encode()
            for key, value in self.metadata.items()
            if value is not None
        })
        if metadata != table.schema.metadata:
            table = table.replace_schema_metadata(metadata)
        return table

    @property
    def versions(self):
        """Return the version metadata name and value for each flag column."""
        return {
            flag_col: {
                "name": meta_col,
                "value": self.metadata.get(meta_col),
            }
            for flag_col, meta_col in self.meta_cols.items()
        }

    @property
    def version_metadata(self):
        """Return a dictionary of unique version metadata names and values."""
        return {
            meta_col: self.metadata.get(meta_col)
            for meta_col in dict.fromkeys(self.meta_cols.values())
        }


def update_Targeting_flags(run2d, boss_spectro_redux, schema = None, clobber=False, build_only=False,
                           nobackup=False, release='sdsswork', no_remote=False, V_TARG='*', 
                           generation=None, flag_cols=None):

    #vername = 'SDSSC2BV'

    summary_names.set(boss_spectro_redux,run2d)
    summary_names.datamodel = get_dm(str(Path(summary_names.datamodel).name),
                                     generation=generation)

    epochs={'daily':{},
            'epoch':dict(epoch = True),
            'allepoch':dict(custom='allepoch',allsky=True)
            }

    # ``get_targetflags`` accepts one output column per call.  Supply an
    # explicit list to update more than the generation-default column.
    if flag_cols is None and generation is None:
        flag_cols = []
        for epoch in epochs.keys():
            summ = Summary_names()
            summ.set(boss_spectro_redux, run2d, **epochs[epoch])

            spAll_schema.yanny_file = summary_names.datamodel
            spAll_schema.datamodel_arrow_schema('EXT1')
            spAll_schema.datamodel_header_metadata('HDR0')

            spLite_schema.yanny_file = summary_names.datamodel
            spLite_schema.datamodel_arrow_schema('EXTLITE')
            spLite_schema.datamodel_header_metadata('HDR0')
            flag_cols.extend([name for name in spAll_schema.column_meta.keys() if re.fullmatch(r'.*_TARGET_FLAGS', name)])
            flag_cols.extend([name for name in spLite_schema.column_meta.keys() if re.fullmatch(r'.*_TARGET_FLAGS', name)])
        flag_cols = list(set(flag_cols))
    elif flag_cols is None:
        flag_cols = [f'{generation.upper()}_TARGET_FLAGS']
    elif isinstance(flag_cols, str):
        flag_cols = [flag_cols]
    else:
        flag_cols = list(flag_cols)


    if not flag_cols:
        raise ValueError('flag_cols must contain at least one flag column')

    spall_file = summary_names.spAllfile_parquet
    Targeting_file = get_Targeting_file(run2d, boss_spectro_redux=boss_spectro_redux)
    if not ptt.exists(Targeting_file):
        clobber = True
    if clobber:
        splog.info('Determining Updated Flags')
        splog.info(f'Reading {spall_file} to get SDSS_IDs')
        spall = pq.read_table(spall_file, columns = ['SDSS_ID'])
        sdssids = spall['SDSS_ID']
        splog.info(f'Number Rows in loaded File: {len(sdssids)}')

        sdssids = pc.drop_null(sdssids)

        mask = pc.and_kleene(
            pc.is_valid(sdssids),
            pc.and_kleene(
                pc.not_equal(sdssids, -999),
                pc.not_equal(sdssids, 0),
            ),
        )
        sdssids = pc.unique(pc.filter(sdssids, mask)).to_numpy()
        splog.info(f'Number Unique SDSS_IDs: {len(sdssids)}')
        search_table = Table([sdssids], names = ['SDSS_ID'])
        vers = {}
        for flag_col in flag_cols:
            search_table, _junk, vername = get_targetflags(
                search_table, None,
                db=(not nodb), quiet=True,
                release=release, no_remote=no_remote, V_TARG=V_TARG,
                column=flag_col, #vername=vername,
            )

            search_table[flag_col].fill_value = 0
            try:
                data = search_table[flag_col].data.filled()
            except AttributeError:
                data = search_table[flag_col].data
            search_table[flag_col] = data.astype('uint8')

            # get_targetflags creates/updates this shared version column on each
            # call; normalise it once after all of the flag columns are present.
            search_table[vername].fill_value = 0
            try:
                data = search_table[vername].data.filled()
            except AttributeError:
                data = search_table[vername].data
            search_table[vername] = data.astype('uint8')
            vers[flag_col] = vername

        meta = {'Date':time.ctime(),'RUN2D':run2d}
        splog.info(f'Writing {Targeting_file}')

        write_parquet(search_table, Path(Targeting_file), None,
                schema=None, vo=True, metadata=meta,
                column_null=None)

    else:
        if ptt.exists(Targeting_file):
            splog.info('Reading: '+Targeting_file)
            search_table = pd.read_parquet(Targeting_file)
            vers = {}
            for col in flag_cols:
                _, _, opts_ = get_TargetingFlags_meta(col.split('_')[0])
                vers[col] = opts_['VER_NAME']
        else:
            raise Exception(Targeting_file+' is missing')

        
    if build_only:
        exit()
    updater = TargetFlagsUpdater(
        search_table=search_table,
        flag_cols=flag_cols,
        meta_cols= vers,
        #{flag_col: vername for flag_col in flag_cols},
    )

    epochs={'daily':{},
            'epoch':dict(epoch = True),
            'allepoch':dict(custom='allepoch',allsky=True)
            }

    for epoch in epochs.keys():
        summ = Summary_names()
        summ.set(boss_spectro_redux, run2d, **epochs[epoch])

        spAll_schema.yanny_file = summary_names.datamodel
        spAll_schema.datamodel_arrow_schema('EXT1')
        spAll_schema.datamodel_header_metadata('HDR0')

        spLite_schema.yanny_file = summary_names.datamodel
        spLite_schema.datamodel_arrow_schema('EXTLITE')
        spLite_schema.datamodel_header_metadata('HDR0')
        spLite_schema.get_mapping()

        for ff, schema in [(summ.spAllfile_parquet, spAll_schema), (summ.spAlllitefile_parquet, spLite_schema)]:
                              
            if ptt.exists(ff):
                temp_ff = Path(ff)
                temp_ff = temp_ff.parent / f'tmp_{temp_ff.name}'
                temp_ff = str(temp_ff)
                if not nobackup:
                    if ptt.exists(ff+'.bak'):
                        splog.info(f'Removing {ptt.basename(ff)}.bak')
                        remove(ff+'.bak')
                    try:
                        splog.info(f'Saving a backup of {ff} to {ff}.bak')
                        shutil.copy(ff,ff+'.bak')
                    except OSError as exc:
                        raise OSError(f"Failed to save backup to destination {ff}") from exc


                dataset = ds.dataset(ff, format="parquet", partitioning="hive")

                temp_parquet = Path(summary_names.MJD_dir).parent / Path(ff).name
                if temp_parquet.resolve() == Path(ff).resolve():
                    temp_parquet = temp_parquet.with_suffix(".temp.parquet")

                meta = {
                    **updater.metadata,
                    'Date': time.ctime(),
                    'RUN2D': run2d,
                }

                stream_writer(dataset, None, temp_parquet, ff,
                            schema, updater.set, hdr=meta,
                            print_func = print)



if __name__ == "__main__":
    update_Targeting_flags(os.getenv('RUN2D'), os.getenv('BOSS_SPECTRO_REDUX'), schema = None, clobber=True,
                           nobackup=True, release='sdsswork', no_remote=False, V_TARG='*', build_only=False)
