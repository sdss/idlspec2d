"""Backend-independent Yanny FITS data-model preparation and writers."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import re

import numpy as np
from astropy.table import Table, Column, vstack
from pydl.pydlutils.yanny import read_table_yanny

import stat
import uuid
import gzip
import os
import shutil
import tempfile
import gc

import fitsio
from astropy.io import fits

UNIT_MAP = {
    "AA": "Angstrom",
    "nm": "nm",
    "log10(AA)":None, #"log(Angstrom)",
    "log(AA)":None,#"log(Angstrom)",
    "micron":'um'
}


import warnings


class MissingModelColumnWarning(UserWarning):
    """A column defined in the data model is missing from the input table."""
    pass

@dataclass
class ColumnSpec:
    name: str
    format: str
    description: str = ""
    null: int | None = None
    dim: str | None = None
    unit: str | None = None
    bzero: int | None = None
    def __post_init__(self):
        if self.unit is not None:
            self.unit = UNIT_MAP.get(self.unit, self.unit)

@dataclass
class FITSTableModel:
    name: str
    table: Table | None
    columns: list[ColumnSpec] = field(default_factory=list)
    header: dict = field(default_factory=dict)  # key -> (value, comment)


def _string(value):
    if isinstance(value, bytes):
        return value.decode().strip()
    return str(value).strip()


def _integer_null(value):
    value = _string(value)
    if not value or value.lower() == 'none':
        return None
    try:
        return int(value)
    except ValueError:
        return None


def _parse_format(fmt):
    fmt = _string(fmt)
    unsigned = fmt.startswith('uK')
    if unsigned:
        return 'K', 1, True
    match = re.fullmatch(r'(\d*)([A-Z])', fmt)
    if not match:
        raise ValueError(f'Unsupported Yanny FITS format: {fmt!r}')
    return match.group(2), int(match.group(1) or 1), False


def _column_data(col):
    """Materialize masked values using their declared fill value."""
    data = np.ma.asarray(col)
    if np.ma.isMaskedArray(data) and np.any(np.ma.getmaskarray(data)):
        return np.asarray(data.filled(getattr(col, 'fill_value', 0)))
    return np.asarray(data.data)


def tableToModel(table, dm_ext, name=None, old=False, drop_cols=None, verbose=False):
    """Normalize an Astropy Table without changing the input."""
    from boss_drp.utils.splog import splog

    drops = set(np.atleast_1d(drop_cols).tolist()) if drop_cols is not None else set()
    lookup = {_string(c).upper(): c for c in table.colnames}
    result = Table()

    for row in dm_ext:
        key = _string(row['Column']).upper()
        source = lookup.get(key)
        if source is None or source in drops or key in drops:
            continue
        code, count, unsigned = _parse_format(row['type'])
        data = _column_data(table[source])
        if old and code == 'A' and np.any(np.asarray(data) == ''):
            continue

        if code == 'A':
            values = np.asarray([_string(v) for v in data], dtype=object)
        elif code == 'L':
            if data.dtype.kind in 'USO':
                values = np.array([_string(v).upper() in ('T', 'TRUE', '1') for v in data], dtype=bool)
            else:
                values = data.astype(bool, copy=False)
        else:
            dtype = {
                'K': np.uint64 if unsigned else np.int64,
                'J': np.int32, 'I': np.int16,
                'D': np.float64, 'E': np.float32,
                'B': np.uint8,
            }.get(code)
            if dtype is None:
                raise ValueError(f'Unsupported FITS column code {code!r} for {key}')
            if code == 'B' and data.dtype.kind in 'USO':
                data = np.where(data == '', 0, data)
            values = data.astype(dtype, copy=False)
            if code in 'KIJ':
                null = _integer_null(row['null'])
                if null is None:
                    null = -999
                # In-place replacement avoids a full-sized np.where allocation.
                if np.issubdtype(values.dtype, np.unsignedinteger) and null < 0:
                    raise ValueError(f'{key}: negative null sentinel for unsigned column')
                if np.any(values == 999999):
                    # Do not mutate a caller-owned buffer.
                    if np.shares_memory(values, data):
                        values = values.copy()
                    values[values == 999999] = null

        if count > 1 and code not in ('A', 'B'):
            if values.ndim != 2 or values.shape[1] != count:
                raise ValueError(f'{key}: expected vectors of length {count}, got {values.shape}')
        result.add_column(Column(values, name=key, copy=False), copy=False)

    if verbose:
        known = {_string(row['Column']).upper() for row in dm_ext}
        for col in table.colnames:
            if col.upper() not in known and col not in drops:
                splog.log(f'{col} missing from datamodel for {name}')
    return result


def _pad_bytes(old, new, dm_ext):
    for row in dm_ext:
        name = _string(row['Column']).upper()
        code, _, _ = _parse_format(row['type'])
        if code != 'B' or name not in old.colnames or name not in new.colnames:
            continue
        a, b = _column_data(old[name]), _column_data(new[name])
        if a.ndim != 2 or b.ndim != 2:
            continue
        width = max(a.shape[1], b.shape[1])
        if a.shape[1] < width:
            old[name] = np.pad(a, ((0, 0), (width - a.shape[1], 0)))
        if b.shape[1] < width:
            new[name] = np.pad(b, ((0, 0), (width - b.shape[1], 0)))


def _ensure_schema_columns(table, specs, hidewarning_cols = [], verbose=True):
    """Add missing model columns, including to an empty input table."""
    if table is None:
        table = Table()
    nrows = len(table)
    for spec in specs:

        if spec.name in table.colnames:
            continue

        if (nrows > 0) and (spec.name not in hidewarning_cols) and (verbose):
            warnings.warn(
                f'Column {spec.name} missing from input table; '
                f'creating with default values',
                MissingModelColumnWarning,
                stacklevel=3,
            )

        code, count, _ = _parse_format(spec.format)
        if code == 'A':
            dtype = f'S{count}'
            shape = (nrows,)
        else:
            dtype = {'L': bool, 'B': np.uint8, 'I': np.int16,
                     'J': np.int32, 'K': np.uint64 if spec.bzero is not None else np.int64,
                     'E': np.float32, 'D': np.float64}[code]
            shape = (nrows, count) if count > 1 else (nrows,)
        values = np.zeros(shape, dtype=dtype)
        if spec.null is not None:
            values[...] = spec.null
        elif code in ['E','D']:
            values[...] = np.nan
        elif code in ['L']:
            values[...] = False
        elif (code in ['I','J']) or (dtype == np.int64):
            values[...] = -999
        elif (dtype == np.uint64) or (code in ['B']):
            values[...] = 0
        
        table.add_column(Column(values, name=spec.name))
    return table[[spec.name for spec in specs]]


def merge_dm(table=None, ext='Primary', name=None, hdr=None,
             dm='spfibermap_dm.par', old_tab=None, drop_cols=None, verbose=False,
             hidewarning_cols = [], warn_missing = True):
    """Prepare a FITS extension according to the Yanny data model."""
    models = read_table_yanny(str(dm), 'MODEL')
    models.convert_bytestring_to_unicode()
    matches = models[models['Name'] == ext]
    if len(matches) != 1:
        raise ValueError(f'Expected one MODEL entry for {ext!r}, got {len(matches)}')
    definition = matches[0]
    extension_name = name or ext
    header = {}

    header_section = _string(definition['hdr'])
    if header_section.lower() != 'none':
        cards = read_table_yanny(str(dm), header_section)
        cards.convert_bytestring_to_unicode()
        source = hdr or {}
        for row in cards:
            key = _string(row['card'])
            header[key] = (source.get(key, ''), _string(row['description']))

    section = _string(definition['ext'])
    if section.lower() == 'none':
        return FITSTableModel(extension_name, None, header=header)

    dm_ext = read_table_yanny(str(dm), section)
    dm_ext.convert_bytestring_to_unicode()
    current = (tableToModel(table, dm_ext, extension_name, drop_cols=drop_cols,
                            verbose=verbose) if table is not None else None)
    if old_tab is not None:
        old = tableToModel(old_tab, dm_ext, extension_name, old=True,
                           drop_cols=drop_cols, verbose=verbose)
        if current is None:
            current = old
        else:
            _pad_bytes(old, current, dm_ext)
            current = vstack([old, current], join_type='outer', metadata_conflicts='silent')

    specs = []
    unit_col = next(
        (col for col in ('unit', 'units', 'Unit', 'Units')
        if col in dm_ext.colnames),
        None,
    )
    for row in dm_ext:
        key = _string(row['Column']).upper()
        fmt = _string(row['type'])
        code, count, unsigned = _parse_format(fmt)
        data = _column_data(current[key]) if current is not None and key in current.colnames else None
        if code == 'A':
            width = max(10, max((len(_string(v).encode('ascii')) for v in data), default=0)) if data is not None else 10
            fits_format = f'{width}A'
            dim = None
        elif code == 'B':
            width = data.shape[1] if data is not None and data.ndim == 2 else count
            fits_format = f'{width}B'
            dim = f'({width})' if width > 0 else None
        else:
            fits_format = f'{count if count > 1 else ""}{code}'
            dim = None

        specs.append(ColumnSpec(
            name=key,
            format=fits_format,
            description=_string(row['description']),
            null=_integer_null(row['null']) if code in 'KIJB' and not unsigned else None,
            dim=dim,
            unit=(
                _string(row[unit_col])
                if unit_col and _string(row[unit_col]).lower() not in ('', 'none', 'null')
                else None
            ),
            bzero=(1 << 63) if unsigned else None,
        ))
    # A zero-row Table() must still contain every column in the Yanny model.
    # Also complete missing columns for nonempty input tables.
    current = _ensure_schema_columns(current, specs, hidewarning_cols=hidewarning_cols, verbose=warn_missing)
    return FITSTableModel(extension_name, current, specs, header)


def _columns_as_array(model, *, physical_unsigned=False, start=0, stop=None):
    """Pack only the requested row slice into one structured array.

    Peak additional memory is proportional to the slice size, rather than
    the entire table. No per-column arrays dictionary is retained.
    """
    nrows = len(model.table) if model.table is not None else 0
    if stop is None:
        stop = nrows
    if not (0 <= start <= stop <= nrows):
        raise ValueError('Invalid row slice')
    descriptor = []
    for spec in model.columns:
        code, count, _ = _parse_format(spec.format)
        dtype = {'A': f'S{count}', 'L': '?', 'B': 'u1', 'I': 'i2',
                 'J': 'i4', 'K': 'i8', 'E': 'f4', 'D': 'f8'}[code]
        #shape = (count,) if count > 1 and code != 'A' else ()
        if spec.dim is not None and code != 'A':
            shape = tuple(
                int(x.strip())
                for x in spec.dim.strip('()').split(',')
            )
        else:
            shape = (count,) if count > 1 and code != 'A' else ()
        descriptor.append((spec.name, dtype, shape) if shape else (spec.name, dtype))
    result = np.empty(stop - start, dtype=descriptor)
    for spec in model.columns:
        target = result[spec.name]
        if model.table is None or spec.name not in model.table.colnames:
            target.fill(spec.null if spec.null is not None else 0)
            continue
        source = model.table[spec.name][start:stop]
        values = _column_data(source)
        code, _, _ = _parse_format(spec.format)
        if code == 'A':
            # Assignment converts strings to fixed-width bytes in place.
            if values.dtype.kind == 'O':
                target[:] = [_string(v).encode('ascii') for v in values]
            else:
                target[:] = values
        elif spec.bzero is not None and not physical_unsigned:
            # FITS unsigned convention: signed storage + TZERO=2**63.
            target[:] = (values.astype(np.uint64, copy=False)
                         - np.uint64(spec.bzero)).view(np.int64)
        else:
            try:
                target[:] = values
            except:
                print(spec)
                target[:] = values
    return result


def to_astropy_hdu(model):
    from astropy.io import fits
    if model.table is None:
        hdu = fits.PrimaryHDU()
    else:
        data = _columns_as_array(model, physical_unsigned=True)
        columns = []
        for spec in model.columns:
            kwargs = dict(name=spec.name, format=spec.format,
                          array=data[spec.name], dim=spec.dim)
            if spec.null is not None:
                kwargs['null'] = spec.null
            if spec.bzero is not None:
                kwargs['bzero'] = spec.bzero
            if spec.unit is not None:
                kwargs['unit'] = spec.unit
            columns.append(fits.Column(**kwargs))
        hdu = fits.BinTableHDU.from_columns(columns, name=model.name)
        for i, spec in enumerate(model.columns, 1):
            hdu.header.comments[f'TTYPE{i}'] = spec.description
    for key, (value, comment) in model.header.items():
        hdu.header.set(key, value, comment)
    return hdu


def _write_fitsio_extension(output, model, *, chunk_rows=10000):
    """Append one prepared extension to an open fitsio.FITS file."""
    if model.table is None:
        if len(output) == 0:
            output.write(None)
        if len(output) != 1:
            raise ValueError("Primary metadata must be the first model")
        hdu = output[0]
    else:
        nrows = len(model.table)
        first_stop = min(nrows, chunk_rows)
        data = _columns_as_array(model, stop=first_stop)
        output.write(data, extname=model.name)
        del data
        hdu = output[-1]
        for start in range(first_stop, nrows, chunk_rows):
            chunk = _columns_as_array(
                model, start=start, stop=min(start + chunk_rows, nrows)
            )
            hdu.append(chunk)
            del chunk
        for i, spec in enumerate(model.columns, 1):
            if spec.null is not None:
                hdu.write_key(f"TNULL{i}", spec.null)
            if spec.bzero is not None:
                hdu.write_key(f"TZERO{i}", spec.bzero)
                hdu.write_key(f"TSCAL{i}", 1)
            if spec.dim is not None:
                hdu.write_key(f"TDIM{i}", spec.dim)
            if spec.unit is not None:
                hdu.write_key(f"TUNIT{i}", spec.unit)
            hdu.write_key(f"TTYPE{i}", spec.name, comment=spec.description)
    for key, (value, comment) in model.header.items():
        hdu.write_key(key, value, comment=comment)


def write_fitsio(model, filename, *, clobber=False, chunk_rows=10000):
    """Write an extension with fitsio; append if file already exists."""
    import fitsio
    path = Path(filename)
    mode = 'rw' if path.exists() and not clobber else 'w'
    with fitsio.FITS(str(path), mode=mode, clobber=clobber) as output:
        if model.table is None and len(output) > 1:
            raise ValueError("Cannot append a primary HDU to an existing file")
        _write_fitsio_extension(output, model, chunk_rows=chunk_rows)



def write_fits(
    filename,
    models,
    *,
    backend='astropy',
    overwrite=True,
    checksum=True,
    chunk_rows=10000,
):
    filename = Path(filename)
    filename.parent.mkdir(parents=True, exist_ok=True)

    if filename.exists() and not overwrite:
        raise FileExistsError(filename)

    if backend not in ('astropy', 'fitsio'):
        raise ValueError(f'Unknown FITS backend: {backend}')

    if backend == 'astropy':
        hdul = fits.HDUList([
            to_astropy_hdu(model)
            for model in models
        ])

        try:
            hdul.writeto(
                filename,
                overwrite=overwrite,
                checksum=checksum,
            )
        finally:
            hdul.close()
            del hdul
            gc.collect()

        return

    # --------------------------------------------------
    # fitsio backend
    # --------------------------------------------------

    compressed = filename.name.lower().endswith('.gz')

    # Always create an uncompressed temporary FITS file.
    # Use the destination directory so final replacement
    # can happen on the same filesystem.
    fd, temp_name = tempfile.mkstemp(
        suffix='.fits',
        prefix='.fitsio_',
        dir=filename.parent,
    )
    os.close(fd)

    temp_path = Path(temp_name)

    try:
        # --------------------------------------------------
        # Create primary HDU
        # --------------------------------------------------
        if models and models[0].table is None:
            primary = to_astropy_hdu(models[0])
            extensions = models[1:]
        else:
            primary = fits.PrimaryHDU()
            extensions = models

        try:
            primary.writeto(
                temp_path,
                overwrite=True,
                checksum=False,
            )
        finally:
            del primary

        # --------------------------------------------------
        # Write table extensions using fitsio
        # --------------------------------------------------
        with fitsio.FITS(str(temp_path), mode='rw') as output:
            for model in extensions:
                _write_fitsio_extension(
                    output,
                    model,
                    chunk_rows=chunk_rows,
                )

        # --------------------------------------------------
        # Add checksums
        # --------------------------------------------------
        if checksum:
            with fits.open(
                temp_path,
                mode='update',
                memmap=True,
                checksum=False,
            ) as hdul:
                for hdu in hdul:
                    hdu.add_checksum()

                hdul.flush()

        # --------------------------------------------------
        # Compress or finalize
        # --------------------------------------------------
        if compressed:
            fd, gz_name = tempfile.mkstemp(
                suffix='.fits.gz',
                prefix='.fitsio_',
                dir=filename.parent,
            )
            os.close(fd)
            gz_path = Path(gz_name)

            try:
                with open(temp_path, 'rb') as source:
                    with gzip.open(gz_path, 'wb') as target:
                        shutil.copyfileobj(
                            source,
                            target,
                            length=1024 * 1024,
                        )

                if not overwrite and filename.exists():
                    raise FileExistsError(filename)

                os.replace(gz_path, filename)

            finally:
                gz_path.unlink(missing_ok=True)

        else:
            if not overwrite and filename.exists():
                raise FileExistsError(filename)

            os.replace(temp_path, filename)
        apply_default_permissions(filename)
    finally:
        temp_path.unlink(missing_ok=True)
        gc.collect()


def apply_default_permissions(filename):
    """Match the permissions of a normally created file in the same directory."""
    path = Path(filename)
    tmp = path.parent / f".{uuid.uuid4().hex}.tmp"

    try:
        with open(tmp, "x"):
            pass
        mode = stat.S_IMODE(tmp.stat().st_mode)
        path.chmod(mode)

    finally:
        tmp.unlink(missing_ok=True)