__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

"""Pipeline-wide configuration, input handling and output compilation.

The unit table deliberately contains an ``input_type`` column.  This keeps
the three input paths explicit:

* ``fastq`` -> minimap2 alignment
* ``unmapped_bam`` -> samtools fastq, then minimap2 alignment
* ``aligned_bam`` -> copied and indexed; filtered and aligned again when
  read_filter is on or reads are selected for both barcode ends
* ``dorado_bam`` -> produced by the pipeline's Dorado basecalling/demux stage

Hydra modules are imported after this file, so the selected reference is
available to every module as ``config["reference"]``.

The code is split over the files in ``common/``, included below.  They share
one namespace, as if they were a single file, and they run from top to bottom:
a part can use at load time only what the parts above it have defined (config,
samples, units, routing), and Snakemake resolves ``validate()`` paths against
the file that calls it, hence ``../../schemas`` in them.  The order of the
include lines is therefore part of the code.  Put a new helper in the part
that fits; the second half of the list mirrors the rule files.

* ``common/config.smk``: Imports, Snakemake/Python guards, config templating and validation, reference selection, VEP check.
* ``common/versions_resources.smk``: Version files, onstart, resource loading and workstation scaling.
* ``common/samples_units.smk``: samples and units tables, Dorado barcodes, output spec, wildcard constraints.
* ``common/unit_inputs.smk``: Per-unit lookups: alignment inputs, source BAMs, FASTQ for read filtering.
* ``common/references.smk``: Reference, annotation, chromosome and DeepVariant region helpers.
* ``common/routing.smk``: Sample routing: library type and assay decide what runs for a sample.
* ``common/variant_callers.smk``: Small-variant caller selection and design-BED validation.
* ``common/report_inputs.smk``: Paths of the files the reports read.
* ``common/bcr_abl_report_inputs.smk``: BCR-ABL1 report inputs and caller switches.
* ``common/outputs.smk``: `when:` conditions, run name and the list of files the run delivers.
* ``common/dorado_inputs.smk``: Dorado basecalling and alignment settings (dorado.smk, align_dorado_bam.smk).
* ``common/read_filter_inputs.smk``: Read filtering and alignment inputs (read_filter.smk).
* ``common/bcr_abl_resources.smk``: Bundled BCR-ABL1 resource files (bcr_abl.smk).
* ``common/cnv_html_report_inputs.smk``: CNVkit and CNV HTML report inputs (cnvkit.smk, cnv_html_report.smk).
* ``common/snv_postprocess_inputs.smk``: VEP custom annotations (snv_postprocess.smk).
* ``common/excel_report_inputs.smk``: Inputs of the per-sample and summary Excel reports (excel_report.smk).
* ``common/multiqc_inputs.smk``: MultiQC inputs (Snakefile).
"""


include: "common/config.smk"
include: "common/versions_resources.smk"
include: "common/samples_units.smk"
include: "common/unit_inputs.smk"
include: "common/references.smk"
include: "common/routing.smk"
include: "common/variant_callers.smk"
include: "common/report_inputs.smk"
include: "common/bcr_abl_report_inputs.smk"
include: "common/outputs.smk"
include: "common/dorado_inputs.smk"
include: "common/read_filter_inputs.smk"
include: "common/flashmap_inputs.smk"
include: "common/bcr_abl_resources.smk"
include: "common/cnv_html_report_inputs.smk"
include: "common/snv_postprocess_inputs.smk"
include: "common/excel_report_inputs.smk"
include: "common/multiqc_inputs.smk"
