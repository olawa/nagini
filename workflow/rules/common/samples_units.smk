__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# samples and units tables, Dorado barcodes, output spec, wildcard constraints.


samples = (
    pd.read_table(config["samples"], dtype=str)
    .fillna("")
    .apply(lambda col: col.str.strip() if hasattr(col, "str") else col)
    .set_index("sample", drop=False)
)
validate(samples, schema="../../schemas/samples.schema.yaml")

# Index units on (sample, type, processing_unit, barcode) with drop=False so both
# hydra_genetics.utils.units helpers and column-based lookups work.
units = (
    pd.read_table(config["units"], dtype=str)
    .fillna("")
    .apply(lambda col: col.str.strip() if hasattr(col, "str") else col)
    .set_index(["sample", "type", "processing_unit", "barcode"], drop=False)
    .sort_index()
)
validate(units, schema="../../schemas/units.schema.yaml")

dorado_units = units[units["input_type"].str.lower() == "dorado_bam"]
dorado_barcodes = sorted(
    {
        str(value).strip()
        for value in dorado_units.get("barcode_name", pd.Series(dtype=str)).tolist()
        if str(value).strip()
    }
)
dorado_demux_output_format = str(
    config.get("dorado", {}).get("demux_output_format", "fastq")
).strip().lower()

with open(config["output"]) as output_file:
    if config["output"].endswith("json"):
        output_spec = json.load(output_file)
    else:
        output_spec = yaml.safe_load(output_file.read())
validate(output_spec, schema="../../schemas/output_files.schema.yaml")


wildcard_constraints:
    sample="|".join(re.escape(str(sample)) for sample in samples.index),
    type="N|T|R",
    processing_unit="[A-Za-z0-9_.-]+",
    barcode="[A-Za-z0-9+_.-]+",
