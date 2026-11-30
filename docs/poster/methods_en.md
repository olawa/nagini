# Poster text — BCR::ABL1 on nagini

Every number below is taken from the code and resources in this checkout, not
from memory. The commands at the bottom reproduce them.

---

## Methods (ready to paste)

The BCR::ABL1 analysis runs as an *assay* within nagini, the Snakemake pipeline
for Oxford Nanopore data at Clinical Genetics, Uppsala. One value in
`units.tsv` (`assay: bcr_abl`) selects the subgraph: 21 rules and 43 jobs,
against 72 for the WGS route. It is not a separate pipeline and not a fork —
the same rules, containers and references as the rest of the pipeline.

Reads from MinKNOW are filtered before alignment on the basecaller's own mean
read quality (the `qs` tag, ≥ 14) and on length (800–2500 bp). The cDNA
amplicon spans introns, so alignment uses `minimap2 -ax splice` against
GRCh37/hg19.

Three independent questions are asked of the same BAM:

**Which fusion?** Reads spanning the breakpoint are counted per transcript
type. Eight are distinguished: from the M-bcr, e13a2 (b2a2) and e14a2 (b3a2),
both p210 in CML; from the m-bcr, e1a2 (p190, ALL); from the μ-bcr, e19a2
(p230, CNL); and the atypical e13a3, e14a3 (p205), e1a3 (p185) and e6a2
(p195). Each read is one molecule, so the fraction is a
direct count rather than a model estimate.

**Which resistance?** 73 curated TKI resistance variants at 52 genomic positions across 38
codons (244–499) of the ABL1 kinase domain are interrogated. 38 of them have
a curated TKI-resistance profile; the rest are reported as unclassified or
synonymous, not as resistance. Variants are reported from 1 % allele
fraction, and subclonally down to 0.2 %. Only BCR::ABL1 reads are counted —
reads that also align in BCR — since resistance matters only in the fusion. In
the dilution series 4–7 % of kinase-domain reads lacked a BCR part; true
variants had about the same allele fraction in them, but E499E stood at 2.9 %
against 0.15 % in fusion reads: they include ABL1 molecules that are not
BCR::ABL1. Reads whose bases within ±3 bp of
the site differ from the reference are not counted, as reference or as variant —
unless the difference is itself a real allele: a substitution the sample
carries at ≥ 1 %, a called variant at a neighbouring panel position, or a rarer
change that rides on the variant's own reads and passes, together with it,
stricter strand and base-quality checks as one molecule. Without that last
exemption a compound subclone between 0.2 and 1 %, such as T315M (ACT>ATG),
lost all of its reads. A pair that passes only one of the two checks is
reported as REVIEW: shown with its allele fraction, neither called nor
passed as negative.
bcftools runs alongside as an orthogonal caller over every ABL1 exon, so variants
outside the curated list are seen as well -- at clonal and major-subclone levels
only: as a diploid caller it called nothing below ~20 % in the MiSeq comparison.

**The same molecule?** A single ONT read spans the entire kinase domain
(~1 kb), so when two resistance mutations are found, cis versus trans is read
off individual reads — without statistical phasing and without a haplotype
assumption. The distinction is clinical: a compound mutation (in cis) changes the
TKI choice, polyclonal mutations (in trans) do not. The read-off is sound when both
mutations sit well above the per-position background; see the limitations.

Results are delivered as an xlsx workbook built with xlsxwriter in the same
shape as the other CGU pipelines, with VCF, TSV and JSON alongside for
downstream use.

---

## Specification

| | |
|---|---|
| **Pipeline** | nagini, Snakemake 7 (hydra-genetics conventions) |
| **Analysis selected by** | `assay: bcr_abl` in `units.tsv`, or `--assay bcr_abl` |
| **Scope** | 21 rules / 43 jobs (WGS route: 72) |
| **Reference** | GRCh37 / hg19 |
| **Read filter** | nanostream, `qs` ≥ 14, 800–2500 bp |
| **Alignment** | minimap2 2.26, `-ax splice -y -Y --MD` |
| **Fusion transcripts** | 8 — e13a2, e14a2, e1a2, e19a2; atypical e13a3, e14a3, e1a3, e6a2 |
| **Resistance panel** | 73 variants / 52 positions / 38 codons (244–499) |
| **Curated TKI profile** | 38 of the 73 variants |
| **Reads counted** | BCR::ABL1 reads only (also aligned in BCR) |
| **Limit of detection** | AF ≥ 1 %; subclonal ≥ 0.2 % |
| **Site status** | DETECTED, SUBCLONAL, REVIEW, WILDTYPE; ARTIFACT (filter failed), LOW_DEPTH |
| **Coverage required** | depth ≥ 50, ≥ 5 alternate reads |
| **Phasing** | read-backed cis/trans, ≥ 10 spanning reads |

### Artefact filters in the resistance caller

Every candidate must clear all of them; the last applies only when a neighbour is linked. The context filter acts on reads, before counting:

| filter | threshold | catches |
|---|---|---|
| Signal-to-noise | alt / next-largest non-reference base ≥ 3.0 | positional noise |
| Strand bias | minor-strand fraction ≥ 0.05 **and** SOR ≤ 3.0 | one-sided artefacts |
| Mean base quality, alt | ≥ 14.0 | low-quality calls |
| Flanking context | reads that differ from the reference within ±3 bp are not counted, as reference or alternate; real alleles are exempt (below) | context errors, e.g. the K357E pair c.1068G>A + c.1069A>G (on 0.2–0.4 % of reads → 0.06–0.11 %, not called) |
| Mapping quality | ≥ 1 | multi-mapping |
| Linked neighbour (< 1 %, on ≥ 50 % of the alt reads) | the pair: minor strand ≥ 0.05 and SOR ≤ 3.0, **each** alone enough to fail; base quality ≥ 0.8 × the reference's, on both bases. One check failing → REVIEW | basecalling-error pairs; the K357E pair fails both in all ten libraries |

Strand bias requires **both** signals: SOR alone flags true variants on
strand-skewed amplicons. For a linked pair either signal alone is enough.

The context filter exempts real alleles: a substitution the sample carries at
≥ 1 %, and a neighbouring panel position whose variant is itself called. Below
1 % a neighbour can still be real. A subclone that carries a panel mutation
and a second change within 3 bp has both at the subclone's allele fraction, so
between 0.2 and 1 % — the whole subclonal range — every alternate read was
discarded and the site read as wild type. Lowering the 1 % limit is not the
answer: at 0.2 % the K357E error pair was called subclonal in 2 of 10
libraries.

Instead, a neighbour that at least half of the variant's reads carry is judged
with the variant as one molecule, and there the checks are stricter. A
basecalling error is one-sided and called with low confidence; a real molecule
is neither. In the dilution series real alleles had 0.88–1.05 of the
reference's base quality and artefacts a median of 0.47. Only reads whose
±3 bp window is one gapless aligned block count for the pair, so an indel or a
soft clip cannot pose as a substitution. A pair within one codon is reported
as that codon: T315M (ACT>ATG), not T315I.

If exactly one of the two checks fails, the site is reported as **REVIEW**. It
carries the allele fraction it would have had, is marked "for review" in the
workbook and the run summary, and goes into the VCF with FILTER=REVIEW and no
genotype. The sample is flagged REVIEW instead of passing as negative.

In the dilution series linked neighbours change no call, and no site becomes
REVIEW. Cases were therefore spiked into a library without variants, using
real fusion reads with their own base quality:

| spiked in | without linked neighbours | with |
|---|---|---|
| H396R + C>T 2 bp away, 0.5 % of reads | WILDTYPE (252 alt reads discarded) | SUBCLONAL 0.44 % |
| the same, 0.25 % | WILDTYPE | SUBCLONAL 0.23 % |
| T315M (ACT>ATG), 0.5 % | WILDTYPE | T315M 0.44 % (codon haplotype) |
| the H396R pair with base quality 15 on both bases | WILDTYPE | REVIEW (base quality) |

---

## Limitations worth putting on the poster

Leaving them out makes the poster weaker, not stronger.

- **The signal-to-noise filter is blind to context-specific error.** A
  recurrent ONT error favouring a single substitution at 1.4 % gives roughly
  the same signal-to-noise ratio as a true subclone at 1.4 %. The filter does
  not separate them.
- **The 0.2 % threshold is not yet calibrated against negative samples.** The
  per-position background that should set it has been measured but not
  incorporated.
- **Phasing does not subtract the background error.** A sequencing error at
  only one of the two positions turns a wild-type molecule into an apparent
  single-mutant read. A pure compound mutation at 1 % with 0.3 % per-position
  error is therefore classified `COEXISTING (Compound + Polyclonal)` — and at
  5 % it is with 1.4 % error. Near the detection limit a polyclonal reading
  should not be taken at face value.
- **The linked-neighbour limits are tested only on spiked-in reads.** The
  dilution series holds no real linked pair; 50 % and 0.8 are set from its
  artefacts. A REVIEW site needs a person to decide it.
- **No UMI.** Fractions are raw read counts; PCR duplicates cannot be
  distinguished from independent molecules.

---

## Reproducing the numbers

```bash
# panel size
grep -vc '^#' workflow/resources/bcr_abl/branford_positions_hg19.bed   # 73

# rules and jobs for the assay
snakemake -s workflow/Snakefile --configfile <config> -n --quiet       # 43

# the transcript types
grep -A 6 'ISOFORMS' workflow/scripts/bcr_abl/bcr_abl_fusion_counter.py
```
