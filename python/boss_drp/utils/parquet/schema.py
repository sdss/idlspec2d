from pydl.pydlutils.yanny import read_table_yanny
import pyarrow as pa
import re


# ----------------------------
# Build Arrow schema from Yanny datamodel
# ----------------------------

UNIT_MAP = {
    "AA": "Angstrom",
    "um": "micron",
    "nm": "nm",
}

class Schema:
    def __init__(self, yanny_file=None):
        self.yanny_file = yanny_file
        self.schema_def = None
        self.column_meta = {}
        self.primary_hdr = {}
        self.mapping = None
        self.numeric_cols = []
        self.id_cols = []
        self.extra = None

    def datamodel_arrow_schema(self, struct_name="EXT1"):
        rows = read_table_yanny(self.yanny_file, struct_name)
        rows.convert_bytestring_to_unicode()

        fields = []

        for row in rows:
            name = row["Column"]
            ytype = row["type"]
            unit = row["unit"]
            cnull = row["null"]
            ucd = row.get("ucd")

            description = row["description"]

            # Parse optional array length and datatype.
            # Examples:
            #   K    -> n=None, base="K"
            #   5E   -> n=5,    base="E"
            #   3uI  -> n=3,    base="uI"
            #   b    -> n=None, base="b"
            #   10A  -> n=10,   base="A"

            match = re.fullmatch(r"(\d+)?(u?[A-Z]|[bi])", ytype)

            if not match:
                raise ValueError(f"Invalid type {ytype!r} for {name}")

            n = int(match.group(1)) if match.group(1) else None
            base = match.group(2)

            if base == "L":             arrow_type = pa.bool_()
            elif base == "X":           arrow_type = pa.bool_()
            elif base in ("b", "i"):    arrow_type = pa.int8()
            elif base in ("B", "uB"):   arrow_type = pa.uint8()
            elif base == "I":           arrow_type = pa.int16()
            elif base == "uI":          arrow_type = pa.uint16()
            elif base == "J":           arrow_type = pa.int32()
            elif base == "uJ":          arrow_type = pa.uint32()
            elif base == "K":           arrow_type = pa.int64()
            elif base == "uK":          arrow_type = pa.uint64()
            elif base == "E":           arrow_type = pa.float32()
            elif base == "D":           arrow_type = pa.float64()
            elif base == "A":           arrow_type = pa.string()
            elif base == "C":           
                arrow_type = pa.struct([
                    pa.field("real", pa.float32()),
                    pa.field("imag", pa.float32()),
                ])
            elif base == "M":
                arrow_type = pa.struct([
                    pa.field("real", pa.float64()),
                    pa.field("imag", pa.float64()),
                ])
            else:
                raise ValueError(f"Unknown type {ytype} for {name}")

            # Fixed-length arrays (excluding strings)
            if n is not None and base != "A":
                arrow_type = pa.list_(arrow_type, n)
            if name.endswith('_TARGET_FLAGS'):
                arrow_type = pa.list_(arrow_type)
            elif n is not None:
                arrow_type = pa.list_(arrow_type, n)


            fields.append(pa.field(name, arrow_type))

            self.column_meta[name] = {
                "unit": unit,
                "fitsunits":UNIT_MAP.get(unit,unit),
                "description": description,
                "fits_type": ytype,
                "null": cnull
            }
            if ucd:
                self.column_meta[name]['ucd'] = ucd
        if self.extra is not None:
            for name, meta in self.extra.items():
                if name not in self.column_meta:
                    arrow_type = meta.get('arrow_type', pa.string())
                    unit = meta.get('unit', '')
                    description = meta.get('description', '')
                    cnull = meta.get('null', '') 
                    ucd = meta.get('ucd',None)
                    self.column_meta[name] = {
                        "unit": unit,
                        "fitsunits":UNIT_MAP.get(unit,unit),
                        "description": description,
                        "fits_type": ytype,
                        "null": cnull
                        }
                    self.column_meta[name]['ucd'] = ucd

                    fields.append(pa.field(name, arrow_type))
        self.schema_def = pa.schema(fields)

    def datamodel_header_metadata(self, struct_name="HDR0"):
        rows = read_table_yanny(self.yanny_file, struct_name)
        rows.convert_bytestring_to_unicode()

        for row in rows:
            key = row['card']
            description = row["description"]
            self.primary_hdr[key] = description

    def get_mapping(self, struct_name="MAPPING"):
        rows = read_table_yanny(self.yanny_file, struct_name)
        rows.convert_bytestring_to_unicode()

        self.numeric_cols  = rows[rows['numeric'] == 1]['spAllColumn'].tolist()
        self.id_cols = rows[rows['numeric'] == 0]['spAllColumn'].tolist()
        self.mapping = rows

