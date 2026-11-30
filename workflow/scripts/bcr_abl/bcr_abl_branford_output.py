"""Output of the Branford caller: the all-sites TSV, the mutations TSV and the VCF.

The header comment lines of the two tables record the settings and what was
found, so a table can be read without the command line that made it.
"""

import sys

HEADERS = [
    "record_type", "panel_sites_expected", "sample", "chrom", "pos", "ref", "alt", "mutation", "aa_change", "name",
    "consequence", "resistance_class", "codon_context_status",
    "depth", "ad_ref", "ad_alt", "vaf_percent", "status", "filter_reason",
    "count_A", "count_C", "count_G", "count_T",
    "pct_A", "pct_C", "pct_G", "pct_T",
    "depth_unfiltered", "ad_alt_unfiltered", "vaf_unfiltered_percent",
    "snr", "ad_other", "vaf_other_percent", "other_bases", "credible_panel_alt_competitors",
    "alt_minor_strand_ratio", "sor",
    "mean_baseq_ref", "mean_baseq_alt", "kmer_clean_percent",
    "imatinib", "dasatinib", "nilotinib", "bosutinib", "ponatinib", "asciminib",
    "ad_ref_fwd", "ad_ref_rev", "ad_alt_fwd", "ad_alt_rev", "n_refskip", "n_deletion", "n_insertion",
    "depth_context_excluded", "ad_alt_context_excluded",
    "flank_alleles_forgiven", "linked_neighbour",
    "depth_fusion", "ad_alt_fusion", "vaf_fusion_percent",
    "depth_nonfusion", "ad_alt_nonfusion", "vaf_nonfusion_percent",
]


def fusion_read_summary(args, fusion_region, all_results):
    """How the reads were chosen, as the three values the header lines show; warns on a low fusion share."""
    read_set_text = "fusion" if args.fusion_reads_only else "all"
    fusion_text = args.fusion_region if fusion_region is not None else "none"
    fusion_depth = sum(r["depth_fusion"] for r in all_results if isinstance(r.get("depth_fusion"), int))
    nonfusion_depth = sum(r["depth_nonfusion"] for r in all_results if isinstance(r.get("depth_nonfusion"), int))
    fusion_fraction = (
        fusion_depth / (fusion_depth + nonfusion_depth) if fusion_region is not None and fusion_depth + nonfusion_depth else None
    )
    fraction_text = f"{fusion_fraction:.3f}" if fusion_fraction is not None else "NA"
    if args.fusion_reads_only and fusion_fraction is not None and fusion_fraction < 0.5:
        print(
            f"WARNING: only {fusion_fraction:.1%} of kinase-domain reads are fusion reads; "
            "check that the BAM keeps supplementary alignments and that --fusion-region matches the reference.",
            file=sys.stderr,
        )
    return read_set_text, fusion_text, fraction_text


def flank_header_line(args, sample_variants, linked_header):
    """The header line about flank variants and linked neighbours."""
    sample_variant_text = ";".join(
        f"{chrom}:{position + 1}:{info['ref']}>{base}:{info['af'] * 100:.2f}%"
        for (chrom, position), bases in sorted(sample_variants.items()) for base, info in sorted(bases.items())
    ) or "none"
    linked_text = ";".join(linked_header) or "none"
    return (
        f"# flank_variant_min_af={args.flank_variant_min_af} flank_sample_variants={sample_variant_text} "
        f"linked_min_share={args.linked_min_share} linked_min_relative_baseq={args.linked_min_relative_baseq} "
        f"linked_neighbours={linked_text}\n"
    )


def write_all_sites_tsv(args, all_results, detected_mutations, read_filter, read_info, flank_line,
                        features, panel_sites_expected):
    read_set_text, fusion_text, fraction_text = read_info
    args.output_all.parent.mkdir(parents=True, exist_ok=True)
    with args.output_all.open("w") as handle:
        handle.write(f"# sample={args.sample}\n")
        handle.write(f"# min_read_qs={args.min_read_qs:g} reads_dropped={len(read_filter.dropped)}\n")
        handle.write(f"# reads={read_set_text} fusion_region={fusion_text} fusion_read_fraction={fraction_text}\n")
        handle.write(flank_line)
        handle.write(f"# total_sites={len(all_results)}\n")
        handle.write(f"# detected_mutations={len([m for m in detected_mutations if m['status'] == 'DETECTED'])}\n")
        handle.write(f"# subclonal_mutations={len([m for m in detected_mutations if m['status'] == 'SUBCLONAL'])}\n")
        handle.write(f"# review_sites={len([r for r in all_results if r['status'] == 'REVIEW'])}\n")
        handle.write(f"# panel_sites_expected={panel_sites_expected}\n")
        handle.write(f"# tki_profile_version={features.get('version', 'unspecified')}\n")
        handle.write("\t".join(HEADERS) + "\n")
        for rec in all_results:
            handle.write("\t".join(str(rec.get(h, "")) for h in HEADERS) + "\n")


def write_mutations_tsv(args, detected_mutations, read_filter, read_info, flank_line,
                        features, panel_sites_expected):
    read_set_text, fusion_text, fraction_text = read_info
    args.output_mutations.parent.mkdir(parents=True, exist_ok=True)
    with args.output_mutations.open("w") as handle:
        handle.write(f"# sample={args.sample}\n")
        handle.write(f"# min_af={args.min_af}\n")
        handle.write(f"# subclonal_af={args.subclonal_af}\n")
        handle.write(f"# min_snr={args.min_snr}\n")
        handle.write(f"# max_sor={args.max_sor}\n")
        handle.write(f"# min_depth={args.min_depth}\n")
        handle.write(f"# min_base_quality={args.min_base_quality}\n")
        handle.write(f"# min_mean_baseq={args.min_mean_baseq}\n")
        handle.write(f"# min_read_qs={args.min_read_qs:g} reads_dropped={len(read_filter.dropped)}\n")
        handle.write(f"# min_kmer_rate={args.min_kmer_rate} kmer_window={args.kmer_window}\n")
        handle.write(f"# reads={read_set_text} fusion_region={fusion_text} fusion_read_fraction={fraction_text}\n")
        handle.write(flank_line)
        handle.write(f"# tki_profile_source={features.get('version', 'unspecified')}\n")
        handle.write(f"# panel_sites_expected={panel_sites_expected}\n")
        handle.write("\t".join(HEADERS) + "\n")
        for rec in detected_mutations:
            handle.write("\t".join(str(rec.get(h, "")) for h in HEADERS) + "\n")


def write_vcf(args, detected_mutations):
    args.output_vcf.parent.mkdir(parents=True, exist_ok=True)
    with args.output_vcf.open("w") as handle:
        handle.write("##fileformat=VCFv4.2\n")
        handle.write("##source=nagini_bcr_abl_branford_caller\n")
        handle.write('##INFO=<ID=AA,Number=1,Type=String,Description="Amino acid change">\n')
        handle.write('##INFO=<ID=MUT,Number=1,Type=String,Description="Short mutation notation">\n')
        handle.write('##INFO=<ID=HGVS,Number=1,Type=String,Description="HGVS transcript annotation">\n')
        handle.write('##INFO=<ID=SNR,Number=1,Type=Float,Description="Signal-to-noise ratio vs non-candidate error bases">\n')
        handle.write('##INFO=<ID=SOR,Number=1,Type=Float,Description="Strand Odds Ratio">\n')
        handle.write('##INFO=<ID=BQ_ALT,Number=1,Type=Float,Description="Mean base quality of ALT reads">\n')
        handle.write('##FILTER=<ID=PASS,Description="All quality filters passed">\n')
        handle.write('##FILTER=<ID=ARTIFACT,Description="Failed error baseline, strand bias, or base quality filters">\n')
        handle.write('##FILTER=<ID=CODON_CONTEXT_UNRESOLVED,Description="Insufficient evidence to resolve the complete codon">\n')
        handle.write('##FILTER=<ID=REVIEW,Description="Called only with a flank allele that rides on its ALT reads, and one of the stricter haplotype checks failed; for manual review">\n')
        handle.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        handle.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n')
        handle.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths (REF, ALT)">\n')
        handle.write('##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">\n')
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + args.sample + "\n")
        for rec in sorted(detected_mutations, key=lambda r: (r["chrom"], r["pos"], r["ref"], r["alt"])):
            af_dec = rec["vaf_percent"] / 100.0
            info_field = f"AA={rec['aa_change']};MUT={rec['mutation']};HGVS={rec['name']};SNR={rec['snr']};SOR={rec['sor']};BQ_ALT={rec['mean_baseq_alt']}"
            gt = "0/1" if rec["status"] in ("DETECTED", "SUBCLONAL") else "./."
            vcf_filter = "PASS" if rec["status"] in ("DETECTED", "SUBCLONAL") else (
                "REVIEW" if rec["status"] == "REVIEW" else "ARTIFACT"
            )
            if rec.get("record_type") == "CODON_CONTEXT_UNRESOLVED":
                gt, vcf_filter = "./.", "CODON_CONTEXT_UNRESOLVED"
            format_val = f"{gt}:{rec['depth']}:{rec['ad_ref']},{rec['ad_alt']}:{af_dec:.4f}"
            handle.write(f"{rec['chrom']}\t{rec['pos']}\t{rec['mutation']}\t{rec['ref']}\t{rec['alt']}\t.\t{vcf_filter}\t{info_field}\tGT:DP:AD:AF\t{format_val}\n")
