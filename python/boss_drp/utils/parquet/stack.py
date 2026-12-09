from pathlib import Path
import pyarrow.dataset as ds
from typing import Callable
from .stream import stream_writer


def clean_schema(dataset, schema):
    columns = {name: ds.field(name) for name in dataset.schema.names}

    for col in list(columns.keys()):
        if col not in schema.column_meta.keys():
            columns.pop(col)
    return columns

def hdr_mod(dataset, hdr={}, *args, **kwrds):
    total_rows = dataset.count_rows()
    for key in hdr.keys():
        if key == 'Nobj':
            hdr[key] = total_rows
        if key == 'Nlines':
            hdr[key] = len(dataset.names)
    return hdr, None


def stack_all_parquet(
        summary_names,
        partition_dir, partition_file_name_model, _args,
        output_parquet, schema, hdr, 
        batch_size=200_000,
        freeze_output = False,
        frozen_partition_dir = None, freeze_args={},
        freeze_schema = None,
        bkup: Callable | None = None,
        aux: Callable | None = None,
        clean_function: Callable | None = None,
        modifier: Callable | None = None,
        just_frozen = None, print_func = print
):

    temp_parquet = Path(summary_names.MJD_dir).parent / Path(output_parquet).name
    if temp_parquet.resolve() == Path(output_parquet).resolve():
        temp_parquet = temp_parquet.with_suffix(".temp.parquet")
    parquet_files = list(partition_dir.rglob(str(str(partition_file_name_model).format(**_args))))

    if frozen_partition_dir is not None:
        if len(freeze_args) == 0:
            freeze_args = _args  
        frozen_files = list(frozen_partition_dir.rglob(str(str(partition_file_name_model.name).format(**freeze_args))))
        if just_frozen in frozen_files:
            frozen_files.remove(just_frozen)
        parquet_files.extend(frozen_files)


    print_func(f"Parquet files found for stacking: {len(parquet_files)}")
    dataset = ds.dataset(parquet_files, format="parquet", partitioning="hive")

    max_mjd = None

    if modifier is not None:
        hdr, max_mjd = modifier(dataset, parquet_files, hdr=hdr, schema=schema, batch_size=batch_size)
    else:
        hdr, _ = hdr_mod(dataset, parquet_files, hdr=hdr, schema=schema, batch_size=batch_size)

    print_func(f"Total rows: {dataset.count_rows():,}")


    # ============================================================
    # Write ONE enriched parquet with large row groups
    # ============================================================
    if clean_function is None:
        clean_function = clean_schema
    columns = clean_function(dataset, schema)    

    print_func(f"Writing parquet to ... {output_parquet}")


    if bkup is not None: bkup(output_parquet)

    stream_writer(dataset, columns, temp_parquet, output_parquet,
                  schema, aux, batch_size=batch_size, hdr=hdr,
                  print_func = print_func, max_mjd=max_mjd)

    if freeze_output:
        if freeze_schema is None:
            freeze_schema = schema
        freeze_output = frozen_partition_dir / str(partition_file_name_model.name).format(**freeze_args)
        columns_freeze = {col: ds.field(col) for col in dataset.schema.names}
        stream_writer(dataset, columns_freeze, temp_parquet, freeze_output,
                      freeze_schema, None, batch_size=batch_size, hdr=hdr, 
                      print_func = print_func, freeze_output=freeze_output, max_mjd=max_mjd)
        return freeze_output
    return
