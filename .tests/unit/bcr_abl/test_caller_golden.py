"""Whole-output facit for the Branford caller.

Each scenario runs ``main`` on a small synthetic BAM and compares *everything*
it produces (the all-sites TSV, the mutations TSV, the VCF, what it prints and
the error it stops with) against a stored copy
(``.tests/unit/golden/caller_*.json``).

The scenarios are the branches the assertion-style tests in
``test_bcr_abl_caller_regressions.py`` and ``test_bcr_abl_codon_quality.py`` do
not reach: a missing BAM, an empty or too short BED, ``--fusion-reads-only``, a
reference FASTA whose contig is named differently from the BED's (``9`` against
``chr9``) or is absent or unreadable, a BAM that names its contig differently
from the BED, a BED site on a contig the BAM lacks, ``--include-artifacts``
with a failing site, a codon whose reference holds an N, a BED whose cDNA
positions disagree with the codon, a codon with an uncalled site, a rare
haplotype and one below the subclonal threshold, and a low fusion-read share.

They exist so the caller can be reorganised without changing a byte of output.
See ``golden_support`` for how to regenerate the copies when a change is
intended.
"""

import pysam
import pytest
from golden_support import Lines, check
from test_bcr_abl_caller_regressions import caller, write_bam
from test_bcr_abl_codon_quality import BED as CODON_BED
from test_bcr_abl_codon_quality import full
from unittest.mock import patch

SINGLE_BED = "chr9\t49\t50\tNM:c.(949T>A)\tT\tA\tp.Phe317Ile\n"
OUTPUTS = {"all.tsv": "all_sites", "mut.tsv": "mutations", "m.vcf": "vcf"}


class Runs:
    """Runs ``caller.main`` and records, per run, its outputs, what it printed and how it ended."""

    def __init__(self, tmp_path, capsys):
        self.tmp_path = tmp_path
        self.capsys = capsys
        self.records = []

    def run(self, label, bam, bed_text, extra=()):
        folder = self.tmp_path / f"run{len(self.records)}"
        folder.mkdir()
        bed = self.tmp_path / f"panel{len(self.records)}.bed"
        bed.write_text(bed_text)
        argv = ["caller", "--bam", str(bam), "--bed", str(bed), "--sample", "S",
                "--output-all", str(folder / "all.tsv"), "--output-mutations", str(folder / "mut.tsv"),
                "--output-vcf", str(folder / "m.vcf"), "--min-depth", "10", "--min-alt-reads", "5", "--min-snr", "3", *extra]
        record = {"run": label, "extra_args": [str(item) for item in extra], "ended_with": None}
        with patch.object(caller.sys, "argv", argv):
            try:
                caller.main()
            except BaseException as error:  # SystemExit included: how a run stops is part of its behaviour
                record["ended_with"] = f"{type(error).__name__}: {error}"
        printed = self.capsys.readouterr()
        record["stdout"] = Lines(printed.out.splitlines())
        record["stderr"] = Lines(printed.err.splitlines())
        for filename, key in OUTPUTS.items():
            written = folder / filename
            record[key] = Lines(written.read_text().splitlines()) if written.exists() else None
        self.records.append(record)


@pytest.fixture
def runs(tmp_path, capsys):
    return Runs(tmp_path, capsys)


def write_fasta(tmp_path, name="chr9", codon="ACT", n_at=None):
    sequence = list("N" * 200)
    sequence[99:102] = codon
    if n_at is not None:
        sequence[n_at] = "N"
    path = tmp_path / f"ref_{name}.fa"
    path.write_text(f">{name}\n" + "".join(sequence) + "\n")
    pysam.faidx(str(path))
    return path


def single_site_reads():
    return [{"seq": "T" * 150, "start": 0}] * 40 + [{"seq": "A" * 150, "start": 0}] * 40


def test_missing_bam_empty_bed_and_fusion_flag(tmp_path, runs):
    runs.run("no_bam", tmp_path / "nope.bam", SINGLE_BED)
    bam = tmp_path / "r.bam"
    write_bam(bam, single_site_reads())
    runs.run("no_sites", bam, "# only a comment\n")
    runs.run("fusion_only_without_region", bam, SINGLE_BED, ("--fusion-reads-only",))
    runs.run("short_bed_line", bam, "chr9\t49\t50\n")
    check("caller_missing_bam_empty_bed_and_fusion_flag", runs.records, tmp_path)


def test_reference_fasta_contig_alias_and_errors(tmp_path, runs):
    bam = tmp_path / "r.bam"
    write_bam(bam, single_site_reads())
    runs.run("fasta_contig_9", bam, SINGLE_BED, ("--reference-fasta", str(write_fasta(tmp_path, "9", codon="ACT"))))
    runs.run("fasta_without_contig", bam, SINGLE_BED, ("--reference-fasta", str(write_fasta(tmp_path, "chrZ"))))
    runs.run("fasta_missing", bam, SINGLE_BED, ("--reference-fasta", str(tmp_path / "missing.fa")))
    check("caller_reference_fasta_contig_alias_and_errors", runs.records, tmp_path)


def test_bam_contig_alias_and_site_on_absent_contig(tmp_path, runs):
    # the BAM names its contig "9" and the BED says chr9; a second BED site is on a contig the BAM lacks
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": "9", "LN": 200}]}
    bam = tmp_path / "alias.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for i in range(80):
            read = pysam.AlignedSegment()
            read.query_name = f"r{i}"
            read.query_sequence = ("A" if i % 2 else "T") * 150
            read.query_qualities = [30] * 150
            read.reference_id = 0
            read.reference_start = 0
            read.cigar = [(0, 150)]
            read.mapping_quality = 60
            read.flag = 0
            out.write(read)
    pysam.index(str(bam))
    runs.run("alias_and_absent", bam, SINGLE_BED + "chrZ\t10\t11\tNM:c.(10T>A)\tT\tA\tp.Ser4Thr\n")
    check("caller_bam_contig_alias_and_site_on_absent_contig", runs.records, tmp_path)


def test_include_artifacts_with_a_failing_single_site(tmp_path, runs):
    reads = []
    for base, count, quality in (("T", 79, 30), ("A", 15, 30), ("C", 6, 12)):
        for _ in range(count):
            qualities = [30] * 150
            qualities[49] = quality
            reads.append({"seq": "N" * 49 + base + "N" * 100, "quals": qualities})
    bam = tmp_path / "c.bam"
    write_bam(bam, reads)
    bed = ("chr9\t49\t50\tNM:c.(949T>A)\tT\tA\tp.Phe317Ile\n"
           "chr9\t49\t50\tNM:c.(949T>C)\tT\tC\tp.Phe317Leu\n")
    runs.run("include_artifacts", bam, bed, ("--include-artifacts",))
    check("caller_include_artifacts_with_a_failing_single_site", runs.records, tmp_path)


def test_codon_reference_with_n_is_unresolved(tmp_path, runs):
    bam = tmp_path / "c.bam"
    write_bam(bam, [full("ACT")] * 60 + [full("GCT")] * 20 + [full("ATT")] * 20)
    fasta = write_fasta(tmp_path, n_at=101)
    runs.run("n_in_reference", bam, CODON_BED, ("--reference-fasta", str(fasta)))
    # without the flanking-context check the sites are called and the codon reference holds an N
    runs.run("n_in_reference_no_kmer_window", bam, CODON_BED, ("--reference-fasta", str(fasta), "--kmer-window", "0"))
    check("caller_codon_reference_with_n_is_unresolved", runs.records, tmp_path)


def test_codon_with_fasta_contig_alias_and_bed_cdna_disagreement(tmp_path, runs):
    bam = tmp_path / "c.bam"
    write_bam(bam, [full("ACT")] * 60 + [full("GCT")] * 20 + [full("ATT")] * 20 + [full("GTT")] * 10)
    runs.run("fasta_contig_9", bam, CODON_BED, ("--reference-fasta", str(write_fasta(tmp_path, "9"))))
    # cDNA positions that put the sites in the wrong place of the codon
    wrong = ("chr9\t99\t100\tNM_005157.6:c.(944A>G)\tA\tG\tp.Thr315Ala\n"
             "chr9\t100\t101\tNM_005157.6:c.(943C>T)\tC\tT\tp.Thr315Ile\n")
    runs.run("cdna_disagrees_with_codon", bam, wrong, ("--reference-fasta", str(write_fasta(tmp_path))))
    check("caller_codon_with_fasta_contig_alias_and_bed_cdna_disagreement", runs.records, tmp_path)


def test_codon_with_an_uncalled_site_a_rare_haplotype_and_low_af(tmp_path, runs):
    fasta = str(write_fasta(tmp_path))
    # only the C>T site is called; a germline-like G at 101 gives the codon a second variant position
    bam = tmp_path / "u.bam"
    write_bam(bam, [full("ACT")] * 60 + [full("ATT")] * 20 + [full("ACG")] * 20 + [full("ATG")] * 10)
    runs.run("uncalled_site", bam, CODON_BED, ("--reference-fasta", fasta))
    # a rare reportable haplotype (3 reads) beside two called alleles
    bam = tmp_path / "rare.bam"
    write_bam(bam, [full("ACT")] * 60 + [full("GCT")] * 20 + [full("ATT")] * 20 + [full("GTT")] * 3)
    runs.run("rare_haplotype", bam, CODON_BED, ("--reference-fasta", fasta))
    # a haplotype below the subclonal threshold: 6 of about 3000 reads
    bam = tmp_path / "lowaf.bam"
    write_bam(bam, [full("ACT")] * 2880 + [full("GCT")] * 100 + [full("ATT")] * 100 + [full("GTT")] * 6)
    runs.run("haplotype_below_subclonal", bam, CODON_BED, ("--reference-fasta", fasta, "--include-artifacts"))
    check("caller_codon_with_an_uncalled_site_a_rare_haplotype_and_low_af", runs.records, tmp_path)


def test_fusion_reads_only_warning_and_split_depth(tmp_path, runs):
    reads = [{"seq": ("A" if i % 2 else "T") * 150, "start": 0} for i in range(60)]
    reads += [{"seq": ("A" if i % 2 else "T") * 150, "start": 0, "tags": {"SA": "chr22,23600000,+,10S140M,60,0;"}}
              for i in range(30)]
    bam = tmp_path / "f.bam"
    write_bam(bam, reads)
    region = ("--fusion-region", "chr22:23522552-23660224")
    runs.run("fusion_reads_only_low_share", bam, SINGLE_BED, (*region, "--fusion-reads-only", "--min-depth", "5"))
    runs.run("fusion_region_all_reads", bam, SINGLE_BED, (*region, "--min-depth", "5"))
    check("caller_fusion_reads_only_warning_and_split_depth", runs.records, tmp_path)
