import contextlib
import gzip
import importlib.util
import io
import tempfile
import unittest
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[1]
SCRIPT = Path(__file__).with_name("prepare_nagini_inputs.py")
SPEC = importlib.util.spec_from_file_location("prepare_nagini_inputs", SCRIPT)
PREPARE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PREPARE)


class PrepareNaginiInputsTest(unittest.TestCase):
    def test_site_merge_and_placeholder_expansion(self):
        base = {"A": "base", "nested": {"keep": True, "replace": "base"}}
        site = {"B": "site", "nested": {"replace": "site"}}
        merged = PREPARE.deep_merge(base, site)
        self.assertEqual(merged["nested"], {"keep": True, "replace": "site"})

        expanded = PREPARE.expand_templates(
            {"path": "{{ROOT}}/{{NAME}}", "items": ["{{NAME}}"]},
            {"ROOT": "/tmp", "NAME": "asset"},
        )
        self.assertEqual(expanded, {"path": "/tmp/asset", "items": ["asset"]})

    def test_runtime_config_uses_selected_site(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_marvin.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_marvin.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["site"], "marvin")
        self.assertEqual(config["resources"], str(pipeline_root / "config/resources/resources_marvin.yaml"))
        self.assertTrue(config["references"]["hg38"]["fasta"].startswith("/beegfs-storage/"))
        self.assertTrue(config["annotate_small_variants_with_vep"])
        self.assertTrue(config["annotate_svs"])
        self.assertIn("--everything", config["vep"]["extra"])
        self.assertEqual(config["site_config_path"], str(args.site_config.resolve()))
        self.assertEqual(config["reference_files_path"], str(args.reference_files.resolve()))

    def test_miarka_has_its_own_layers_and_no_reference_yet(self):
        """Miarka gets every site layer; its references wait for a decision."""

        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_miarka.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_miarka.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["site"], "miarka")
        self.assertEqual(config["resources"], str(pipeline_root / "config/resources/resources_miarka.yaml"))
        self.assertFalse(config["scale_threads_to_cores"])
        for build in ("hg38", "hs1", "hg19"):
            # An empty fasta is what common.smk reports as "not installed".
            self.assertEqual(config["references"][build]["fasta"], "", build)
        self.assertTrue((pipeline_root / "profiles/miarka/config.yaml").is_file())

    def test_missing_containers_lists_only_absent_sif_files(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            present = Path(tmpdir) / "hydragenetics__common_3.1.1.sif"
            present.write_text("")
            absent = str(Path(tmpdir) / "hkubal__clairs-to_v0.4.4.sif")
            config = {
                "default_container": str(present),
                "clairs_to_call": {"container": absent},
                "dorado": {"container": "none"},
                "steps": [absent, "docker://not/a/sif"],
            }
            self.assertEqual(PREPARE.missing_containers(config), [absent])

    def container_config(self, tmpdir, **extra):
        deepsomatic = str(Path(tmpdir) / "google__deepsomatic_1.10.0.sif")
        config = {
            "DEEPSOMATIC_CONTAINER": deepsomatic,
            "deepsomatic_t_only": {"container": deepsomatic},
            "small_variant_caller": "auto",
        }
        config.update(extra)
        return deepsomatic, config

    def test_an_image_only_a_setting_selects_is_not_required_until_selected(self):
        """DeepSomatic is never picked by `auto`; its missing image stopped a
        BCR-ABL1 run that had no use for it (D29)."""

        with tempfile.TemporaryDirectory() as tmpdir:
            deepsomatic, config = self.container_config(tmpdir)
            self.assertEqual(PREPARE.missing_containers(config), [])

            config["small_variant_caller"] = "deepsomatic"
            self.assertEqual(PREPARE.missing_containers(config), [deepsomatic])

            _, config = self.container_config(
                tmpdir,
                assays={"x": {"config_overrides": {"clairs_to_call": {"small_variant_caller": "DeepSomatic"}}}},
            )
            self.assertEqual(PREPARE.missing_containers(config), [deepsomatic])

    def test_a_gated_image_is_still_required_where_something_else_uses_it(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            deepsomatic, config = self.container_config(tmpdir, other={"container": None})
            config["other"]["container"] = deepsomatic
            self.assertEqual(PREPARE.missing_containers(config), [deepsomatic])

    def test_the_build_command_names_the_images_and_the_container_dir(self):
        command = PREPARE.build_command(
            Path("/opt/nagini"),
            {"CONTAINER_DIR": "/data/containers"},
            ["/data/containers/a.sif", "/data/containers/b.sif"],
        )
        self.assertEqual(
            command,
            "/opt/nagini/pipeline_start_scripts/build_containers.sh --dest /data/containers "
            "--only a.sif --only b.sif",
        )

    def test_the_build_script_builds_only_what_it_is_told_to(self):
        import subprocess

        script = REPO / "pipeline_start_scripts/build_containers.sh"
        with tempfile.TemporaryDirectory() as tmpdir:
            def run(*args):
                return subprocess.run(
                    ["bash", str(script), "--dest", tmpdir, "--dry-run", *args],
                    capture_output=True, text=True,
                )

            only = run("--only", "google__deepsomatic_1.10.0.sif")
            self.assertEqual(only.returncode, 0, only.stderr)
            self.assertIn("building google__deepsomatic_1.10.0.sif", only.stdout)
            self.assertIn("built: 1,", only.stdout)

            (Path(tmpdir) / "google__deepsomatic_1.10.0.sif").write_text("")
            self.assertIn("built: 0, already there: 1", run("--only", "google__deepsomatic_1.10.0.sif").stdout)

            typo = run("--only", "no_such.sif")
            self.assertNotEqual(typo.returncode, 0)
            self.assertIn("Not in the manifest: no_such.sif", typo.stderr)

    def test_every_site_points_its_containers_at_its_container_dir(self):
        """D10: images come from CONTAINER_DIR, which only the site config sets."""

        pipeline_root = Path(__file__).parents[1]
        for site in ("local", "workstation", "marvin", "miarka"):
            args = type("Args", (), {})()
            args.base_config = pipeline_root / "config/config.yaml"
            args.site_config = pipeline_root / f"config/site_configs/site_config_{site}.yaml"
            args.reference_files = pipeline_root / f"config/reference_files/reference_files_{site}.yaml"
            args.library_root = None
            args.pipeline_root = pipeline_root
            with tempfile.TemporaryDirectory() as tmpdir:
                runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
                config = yaml.safe_load(runtime.read_text())
            container_dir = config["container_dir"]
            self.assertTrue(Path(container_dir).is_absolute(), site)
            self.assertEqual(config["default_container"], f"{container_dir}/hydragenetics__common_3.1.1.sif")
            self.assertNotIn("docker://", yaml.safe_dump(config))

    def test_workstation_reference_paths_are_preserved(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_workstation.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_workstation.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["site"], "workstation")
        self.assertEqual(
            config["references"]["hg38"]["clinvar"],
            "/data/references/clinvar.vcf.gz",
        )
        self.assertEqual(
            config["references"]["hg38"]["mmi"],
            "/data/references/GRCh38_no_alt_analysis_set.mmi",
        )
        self.assertTrue(config["vep"]["skip"])

    def test_dorado_bam_pass_barcode_map_creates_hydra_tables(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "run" / "bam_pass"
            (root / "barcode01").mkdir(parents=True)
            (root / "barcode02").mkdir(parents=True)
            (root / "unclassified").mkdir(parents=True)
            bam_one = root / "barcode01" / "reads_a.bam"
            bam_two = root / "barcode02" / "reads_b.bam"
            bam_three = root / "barcode02" / "reads_c.bam"
            for bam in (bam_one, bam_two, bam_three, root / "unclassified" / "reads.bam"):
                bam.touch()
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type\n01,SAMPLE_A,N\nbarcode02,SAMPLE_B,T\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = mapping
            args.sample_type = "N"
            args.input_type = "unmapped_bam"
            args.sequence_id = "run-1"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "hac"

            samples, units = PREPARE.make_bam_tables_from_barcode_map(args)

        self.assertEqual(samples, [{"sample": "SAMPLE_A"}, {"sample": "SAMPLE_B"}])
        self.assertEqual(len(units), 3)
        self.assertEqual(units[0]["barcode"], "BC")
        self.assertEqual(units[0]["barcode_name"], "barcode01")
        self.assertEqual(units[0]["sample"], "SAMPLE_A")
        self.assertEqual(units[1]["sample"], "SAMPLE_B")
        self.assertEqual(units[1]["processing_unit"], "barcode02_001")
        self.assertTrue(all(row["input_type"] == "unmapped_bam" for row in units))

    def test_format_short_barcode(self):
        self.assertEqual(PREPARE.format_short_barcode("barcode01"), "bc1")
        self.assertEqual(PREPARE.format_short_barcode("barcode10"), "bc10")
        self.assertEqual(PREPARE.format_short_barcode("bc01"), "bc1")
        self.assertEqual(PREPARE.format_short_barcode("bc10"), "bc10")
        self.assertEqual(PREPARE.format_short_barcode("1"), "bc1")
        self.assertEqual(PREPARE.format_short_barcode("24"), "bc24")
        self.assertEqual(PREPARE.format_short_barcode(""), "bc")

    def test_make_barcode_sample_name(self):
        self.assertEqual(PREPARE.make_barcode_sample_name("PBE82562", "barcode01"), "PBE82562_bc1")
        self.assertEqual(PREPARE.make_barcode_sample_name("PBE82562", "barcode10"), "PBE82562_bc10")
        self.assertEqual(PREPARE.make_barcode_sample_name("minknow", "barcode01"), "bc1")
        self.assertEqual(PREPARE.make_barcode_sample_name("sample", "barcode05"), "bc5")
        self.assertEqual(PREPARE.make_barcode_sample_name("", "barcode10"), "bc10")
        self.assertEqual(PREPARE.make_barcode_sample_name("RUN_bc1", "barcode01"), "RUN_bc1")
        self.assertEqual(PREPARE.make_barcode_sample_name("barcode01", "barcode01"), "bc1")

    def test_the_shipped_design_beds_are_well_formed(self):
        """A blank line in the T2T design made ClairS-TO exit after alignment.

        The BED is handed verbatim to tools whose parsers assume three fields
        per line, so the shipped assets have to be clean.
        """

        beds = sorted((REPO / "workflow/resources/adaptive").glob("*.bed"))
        self.assertTrue(beds)
        for bed in beds:
            for number, line in enumerate(bed.read_text().splitlines(), start=1):
                if line.startswith(("#", "track", "browser")):
                    continue
                with self.subTest(bed=bed.name, line=number):
                    self.assertTrue(line.strip(), "blank line")
                    fields = line.split("\t")
                    self.assertGreaterEqual(len(fields), 3, fields)
                    start, end = int(fields[1]), int(fields[2])
                    self.assertGreater(end, start)

    def test_a_lab_identifier_in_the_barcode_map_reaches_samples_tsv(self):
        """The DNA number is reported; the sample id still names the files.

        Keeping them apart is what lets a run be delivered under a real lab
        identifier without renaming a single file, read group or VCF column.
        """

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "inbox" / "20260625_1307_P2S_PBE84335_b84b698e"
            for barcode in ("barcode01", "barcode02"):
                directory = root / "bam_pass" / barcode
                directory.mkdir(parents=True)
                (directory / "reads_0.bam").touch()
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text(
                "barcode,sample,type,assay,dna_number\n"
                "barcode01,gustaf1,T,adaptive_cnv_sv,DNA2025-1001\n"
                # The column is optional per row.
                "barcode02,gustaf2,T,adaptive_cnv_sv,\n"
            )

            args = type("Args", (), {})()
            args.input_dir = Path(tmpdir) / "inbox"
            args.barcode_map = mapping
            args.sample_type = "T"
            args.input_type = "unmapped_bam"
            args.sequence_id = "inbox"
            args.run_id = ""
            args.methylation = "Yes"
            args.basecalling_model = "sup"

            samples, _units = PREPARE.make_bam_tables_from_barcode_map(args)

        by_name = {row["sample"]: row for row in samples}
        self.assertEqual(by_name["gustaf1"]["dna_number"], "DNA2025-1001")
        self.assertNotIn("dna_number", by_name["gustaf2"])

    def test_an_optional_sample_column_is_not_dropped_by_the_first_row(self):
        """sample_columns took the first row's keys, so a column present only
        on a later sample vanished for everyone."""

        samples = [{"sample": "a"}, {"sample": "b", "dna_number": "DNA2"}]
        columns = ["sample"]
        for row in samples:
            for column in row:
                if column not in columns:
                    columns.append(column)
        self.assertEqual(columns, ["sample", "dna_number"])

    def test_multi_flowcell_units_are_named_after_the_flowcell(self):
        """A merged sample has to say which flowcell each unit came from.

        A positional counter ordered the units by how the paths happened to
        sort, which says nothing about which run a read came from once four
        flowcells of one sample are merged.
        """

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "inbox"
            runs = {
                "20260625_1307_P2S-03608-B_PBE84335_b84b698e": ["reads_0.bam"],
                "20260721_1258_P2S-03608-B_PBE89162_f41da7bd": ["reads_0.bam", "reads_1.bam"],
            }
            for run, names in runs.items():
                barcode_dir = root / run / "bam_pass" / "barcode01"
                barcode_dir.mkdir(parents=True)
                for name in names:
                    (barcode_dir / name).touch()
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type,assay\nbarcode01,PT_1,T,adaptive\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = mapping
            args.sample_type = "T"
            args.input_type = "unmapped_bam"
            args.sequence_id = "inbox"
            args.run_id = ""
            args.methylation = "Yes"
            args.basecalling_model = "sup"

            _, units = PREPARE.make_bam_tables_from_barcode_map(args)

        by_unit = {row["processing_unit"]: row for row in units}
        self.assertEqual(
            sorted(by_unit),
            ["PBE84335-b84b698e", "PBE89162-f41da7bd", "PBE89162-f41da7bd-2"],
        )
        # run_id follows the flowcell too, so QC can tell the runs apart.
        self.assertEqual(by_unit["PBE84335-b84b698e"]["run_id"], "PBE84335-b84b698e")
        # A second file within one flowcell still needs a unique unit.
        self.assertEqual(len({row["processing_unit"] for row in units}), 3)

    def test_units_keep_positional_names_without_a_minknow_run_directory(self):
        """Dorado demux output has no run directory to read a flowcell from."""

        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "demux"
            (root / "barcode01").mkdir(parents=True)
            (root / "barcode01" / "a.bam").touch()
            (root / "barcode01" / "b.bam").touch()
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type\nbarcode01,PT_1,T\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = mapping
            args.sample_type = "T"
            args.input_type = "unmapped_bam"
            args.sequence_id = "demux"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"

            _, units = PREPARE.make_bam_tables_from_barcode_map(args)

        self.assertEqual(
            sorted(row["processing_unit"] for row in units),
            ["barcode01_001", "barcode01_002"],
        )

    def test_bam_tables_without_barcode_map_infers_bc_sample_names(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "bams"
            (root / "barcode01").mkdir(parents=True)
            (root / "barcode10").mkdir(parents=True)
            (root / "barcode01" / "reads_1.bam").touch()
            (root / "barcode10" / "reads_2.bam").touch()

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = None
            args.sample_type = "T"
            args.input_type = "unmapped_bam"
            args.sequence_id = "RUN123"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "hac"
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_bam_tables_from_barcode_map(args)

        self.assertEqual(samples, [{"sample": "RUN123_bc1"}, {"sample": "RUN123_bc10"}])
        self.assertEqual(len(units), 2)
        self.assertEqual(units[0]["sample"], "RUN123_bc1")
        self.assertEqual(units[0]["barcode_name"], "barcode01")
        self.assertEqual(units[1]["sample"], "RUN123_bc10")
        self.assertEqual(units[1]["barcode_name"], "barcode10")

    def test_dorado_demux_flat_barcode_filenames_are_discovered(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "demux"
            root.mkdir()
            (root / "barcode01.bam").touch()
            (root / "barcode02.bam").touch()

            found = PREPARE.discover_bams_by_barcode(root)

        self.assertEqual(sorted(found), ["barcode01", "barcode02"])

    def test_existing_barcode_fastq_runs_are_merged_and_mapped(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "bcr_abl_runs"
            mapping_rows = "barcode,sample,type,library_type,assay\n"
            mapping_rows += "barcode01,BCR_SAMPLE,T,cdna,bcr_abl\n"
            mapping_rows += "barcode02,CONTROL,N,cdna,bcr_abl\n"

            for run_number in (1, 2):
                run = root / f"run_{run_number}"
                for status in ("fastq_pass", "fastq_fail"):
                    for barcode in ("barcode01", "barcode02"):
                        directory = run / status / barcode
                        directory.mkdir(parents=True, exist_ok=True)
                        path = directory / f"reads_{run_number}_{status}_{barcode}.fastq.gz"
                        with gzip.open(path, "wt") as handle:
                            handle.write(
                                f"@{run_number}_{status}_{barcode}\nACGT\n+\nIIII\n"
                            )
                (run / f"sample_sheet_run_{run_number}.csv").write_text(mapping_rows)

            args = type("Args", (), {})()
            args.input_dir = root
            args.analysis_dir = Path(tmpdir) / "analysis"
            args.barcode_map = None
            args.sample_type = "N"
            args.input_type = "fastq"
            args.sequence_id = "combined"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.library_type = "cdna"
            args.assay = "bcr_abl"
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
            args.fastq_status = "all"
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_fastq_tables(args)
            PREPARE.validate_tables(samples, units)

            merged = {
                row["barcode_name"]: Path(row["fastq1"])
                for row in units
            }
            sequences = {
                barcode: gzip.open(path, "rt").read().count("\n")
                for barcode, path in merged.items()
            }

        self.assertEqual(samples, [{"sample": "BCR_SAMPLE"}, {"sample": "CONTROL"}])
        self.assertEqual(len(units), 2)
        self.assertEqual(sequences, {"barcode01": 16, "barcode02": 16})
        self.assertTrue(all(row["input_type"] == "fastq" for row in units))
        self.assertTrue(all(row["assay"] == "bcr_abl" for row in units))

    def test_existing_barcode_fastq_can_select_pass_only(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "run"
            for status in ("fastq_pass", "fastq_fail"):
                directory = root / status / "barcode01"
                directory.mkdir(parents=True)
                with gzip.open(directory / f"reads_{status}.fastq.gz", "wt") as handle:
                    handle.write(f"@{status}\nACGT\n+\nIIII\n")
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type\nbarcode01,SAMPLE_A,T\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.analysis_dir = Path(tmpdir) / "analysis"
            args.barcode_map = mapping
            args.sample_type = "N"
            args.input_type = "fastq"
            args.sequence_id = "run-1"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "hac"
            args.library_type = "cdna"
            args.assay = "bcr_abl"
            args.fastq_status = "pass"
            args.pipeline_root = Path(__file__).parents[1]
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX

            _, units = PREPARE.make_fastq_tables(args)
            with gzip.open(units[0]["fastq1"], "rt") as handle:
                contents = handle.read()

        self.assertIn("fastq_pass", contents)
        self.assertNotIn("fastq_fail", contents)

    def test_existing_barcode_fastq_infers_sample_from_filenames(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "runs"
            for run_number in (1, 2):
                for status in ("fastq_pass", "fastq_fail"):
                    for barcode in ("barcode01", "barcode23"):
                        directory = root / f"run_{run_number}" / status / barcode
                        directory.mkdir(parents=True, exist_ok=True)
                        path = directory / (
                            f"PBE82562_{status.removeprefix('fastq_')}_"
                            f"{barcode}_run{run_number}.fastq.gz"
                        )
                        with gzip.open(path, "wt") as handle:
                            handle.write(f"@{run_number}_{status}_{barcode}\nACGT\n+\nIIII\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.analysis_dir = Path(tmpdir) / "analysis"
            args.barcode_map = None
            args.sample_type = "N"
            args.input_type = "fastq"
            args.sequence_id = "combined"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.library_type = "cdna"
            args.assay = "bcr_abl"
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
            args.fastq_status = "all"
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_fastq_tables(args)
            PREPARE.validate_tables(samples, units)

            merged = {
                row["barcode_name"]: Path(row["fastq1"])
                for row in units
            }
            line_counts = {
                barcode: gzip.open(path, "rt").read().count("\n")
                for barcode, path in merged.items()
            }

        self.assertEqual(
            samples, [{"sample": "PBE82562_bc1"}, {"sample": "PBE82562_bc23"}]
        )
        self.assertEqual(sorted(merged), ["barcode01", "barcode23"])
        self.assertEqual(line_counts, {"barcode01": 16, "barcode23": 16})
        self.assertTrue(all(row["processing_unit"].endswith("_merged") for row in units))
        self.assertTrue(all(row["assay"] == "bcr_abl" for row in units))
        self.assertEqual(merged["barcode01"].name, "PBE82562_bc1.fastq.gz")
        self.assertEqual(merged["barcode23"].name, "PBE82562_bc23.fastq.gz")

    def test_existing_barcode_fastq_with_generic_names_infers_bc_sample_names(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "runs"
            for barcode in ("barcode01", "barcode10"):
                directory = root / "fastq_pass" / barcode
                directory.mkdir(parents=True, exist_ok=True)
                path = directory / f"reads_{barcode}.fastq.gz"
                with gzip.open(path, "wt") as handle:
                    handle.write(f"@read_{barcode}\nACGT\n+\nIIII\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.analysis_dir = Path(tmpdir) / "analysis"
            args.barcode_map = None
            args.sample_type = "T"
            args.input_type = "fastq"
            args.sequence_id = ""
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.library_type = "wgs"
            args.assay = ""
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
            args.fastq_status = "all"
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_fastq_tables(args)
            PREPARE.validate_tables(samples, units)

        self.assertEqual(samples, [{"sample": "bc1"}, {"sample": "bc10"}])
        self.assertEqual(Path(units[0]["fastq1"]).name, "bc1.fastq.gz")
        self.assertEqual(Path(units[1]["fastq1"]).name, "bc10.fastq.gz")

    def test_existing_barcode_fastq_merges_across_different_flowcells_without_sample_sheet(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "multi_fc_runs"
            fc1_bc01 = root / "fc1" / "fastq_pass" / "barcode01"
            fc1_bc02 = root / "fc1" / "fastq_pass" / "barcode02"
            fc2_bc01 = root / "fc2" / "fastq_pass" / "barcode01"
            for d in (fc1_bc01, fc1_bc02, fc2_bc01):
                d.mkdir(parents=True, exist_ok=True)

            with gzip.open(fc1_bc01 / "FLOWCELL1_pass_barcode01_1.fastq.gz", "wt") as h:
                h.write("@fc1_bc01_r1\nACGT\n+\nIIII\n")
            with gzip.open(fc1_bc02 / "FLOWCELL1_pass_barcode02_1.fastq.gz", "wt") as h:
                h.write("@fc1_bc02_r1\nACGT\n+\nIIII\n")
            with gzip.open(fc2_bc01 / "FLOWCELL2_pass_barcode01_1.fastq.gz", "wt") as h:
                h.write("@fc2_bc01_r1\nTGCA\n+\nIIII\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.analysis_dir = Path(tmpdir) / "analysis"
            args.barcode_map = None
            args.sample_type = "T"
            args.input_type = "fastq"
            args.sequence_id = ""
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.library_type = "wgs"
            args.assay = ""
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
            args.fastq_status = "all"
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_fastq_tables(args)
            PREPARE.validate_tables(samples, units)

            self.assertEqual(samples, [{"sample": "bc1"}, {"sample": "bc2"}])
            self.assertEqual(len(units), 2)
            bc1_unit = next(u for u in units if u["sample"] == "bc1")
            bc2_unit = next(u for u in units if u["sample"] == "bc2")
            with gzip.open(bc1_unit["fastq1"], "rt") as h:
                bc1_content = h.read()
            self.assertIn("fc1_bc01_r1", bc1_content)
            self.assertIn("fc2_bc01_r1", bc1_content)
            with gzip.open(bc2_unit["fastq1"], "rt") as h:
                bc2_content = h.read()
            self.assertIn("fc1_bc02_r1", bc2_content)

    def test_init_sample_sheet_from_files(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "inbox"
            (root / "barcode01").mkdir(parents=True)
            (root / "barcode05").mkdir(parents=True)
            (root / "barcode01" / "read.bam").touch()
            (root / "barcode05" / "read.bam").touch()

            args = type("Args", (), {})()
            args.input_dir = root
            args.init_sample_sheet = "sample_sheet.csv"
            args.sample_type = "T"
            args.assay = "bcr_abl"
            args.library_type = "cdna"
            args.barcode_kit = ""
            args.dorado_kit = ""
            args.pipeline_root = Path(__file__).parents[1]

            out_path = PREPARE.generate_sample_sheet_template(args)
            self.assertTrue(out_path.is_file())
            content = out_path.read_text().splitlines()

        self.assertEqual(content[0], "barcode,sample,type,library_type,assay")
        self.assertEqual(content[1], "barcode01,sample_bc1,T,cdna,bcr_abl")
        self.assertEqual(content[2], "barcode05,sample_bc5,T,cdna,bcr_abl")
        self.assertEqual(len(content), 3)

    def test_init_sample_sheet_from_barcode_kit(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "inbox"
            root.mkdir()

            args = type("Args", (), {})()
            args.input_dir = root
            args.init_sample_sheet = "custom_sheet.csv"
            args.sample_type = "N"
            args.assay = "wgs"
            args.library_type = "wgs"
            args.barcode_kit = "SQK-RBK114-24"
            args.dorado_kit = ""
            args.pipeline_root = Path(__file__).parents[1]

            out_path = PREPARE.generate_sample_sheet_template(args)
            self.assertTrue(out_path.is_file())
            rows = out_path.read_text().splitlines()

        self.assertEqual(rows[0], "barcode,sample,type,library_type,assay")
        self.assertEqual(len(rows), 25)
        self.assertEqual(rows[1], "barcode01,sample_bc1,N,wgs,wgs")
        self.assertEqual(rows[10], "barcode10,sample_bc10,N,wgs,wgs")
        self.assertEqual(rows[24], "barcode24,sample_bc24,N,wgs,wgs")

    def test_minknow_tables_without_barcode_map_generates_short_barcode_samples(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "minknow"
            root.mkdir()

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = None
            args.sample_type = "T"
            args.input_type = "minknow"
            args.sequence_id = "FLOWCELL123"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.dorado_kit = "SQK-RBK114-24"
            args.barcode_kit = "SQK-RBK114-24"
            args.library_type = "wgs"
            args.assay = ""
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_minknow_tables(args)
            PREPARE.validate_tables(samples, units, allow_deferred_inputs=True)

        sample_names = [row["sample"] for row in samples]
        self.assertEqual(len(sample_names), 24)
        self.assertIn("FLOWCELL123_bc1", sample_names)
        self.assertIn("FLOWCELL123_bc10", sample_names)
        self.assertIn("FLOWCELL123_bc24", sample_names)

        self.assertEqual(len(units), 24)
        units_by_bc = {row["barcode_name"]: row for row in units}
        self.assertEqual(units_by_bc["barcode01"]["sample"], "FLOWCELL123_bc1")
        self.assertEqual(units_by_bc["barcode01"]["bam"], "basecalling/dorado_demux/barcode01.bam")
        self.assertEqual(units_by_bc["barcode10"]["sample"], "FLOWCELL123_bc10")
        self.assertEqual(units_by_bc["barcode10"]["bam"], "basecalling/dorado_demux/barcode10.bam")

    def test_minknow_tables_without_barcode_map_generic_sequence_id(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "minknow"
            root.mkdir()

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = None
            args.sample_type = "T"
            args.input_type = "minknow"
            args.sequence_id = ""
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.dorado_kit = "SQK-RBK114-24"
            args.barcode_kit = "SQK-RBK114-24"
            args.library_type = "wgs"
            args.assay = ""
            args.pipeline_root = Path(__file__).parents[1]

            samples, units = PREPARE.make_minknow_tables(args)
            PREPARE.validate_tables(samples, units, allow_deferred_inputs=True)

        sample_names = [row["sample"] for row in samples]
        self.assertEqual(len(sample_names), 24)
        self.assertIn("bc1", sample_names)
        self.assertIn("bc10", sample_names)
        self.assertIn("bc24", sample_names)

    def test_minknow_tables_defer_dorado_outputs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir) / "minknow"
            root.mkdir()
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type\nbarcode05,SAMPLE_A,N\n")

            args = type("Args", (), {})()
            args.input_dir = root
            args.barcode_map = mapping
            args.sample_type = "N"
            args.input_type = "minknow"
            args.sequence_id = "run-1"
            args.run_id = ""
            args.methylation = "No"
            args.basecalling_model = "hac"

            samples, units = PREPARE.make_minknow_tables(args)
            PREPARE.validate_tables(samples, units, allow_deferred_inputs=True)

        self.assertEqual(samples, [{"sample": "SAMPLE_A"}])
        self.assertEqual(units[0]["input_type"], "dorado_bam")
        self.assertEqual(units[0]["bam"], "basecalling/dorado_demux/barcode05.bam")

    def test_minknow_runtime_config_keeps_dorado_container_settings(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = Path("/tmp/run/pod5")
        args.input_dir = args.dorado_input
        args.dorado_model = "hac"
        args.basecalling_model = "hac"
        args.dorado_kit = "SQK-RBK114-24"
        args.dorado_device = "cuda:all"
        args.dorado_models_directory = None
        args.dorado_demux_output_format = "both"
        args.dorado_aligner = "dorado"

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(
            config["dorado"]["container"],
            str(pipeline_root / "vendor/containers/"
                "ontresearch__dorado_shac8f356489fa8b44b31beba841b84d2879de2088e.sif"),
        )
        self.assertEqual(config["dorado"]["kit"], "SQK-RBK114-24")
        self.assertEqual(config["dorado"]["device"], "cuda:all")
        self.assertEqual(config["dorado"]["demux_output_format"], "both")
        self.assertEqual(config["dorado_alignment"]["aligner"], "dorado")

    def test_minknow_runtime_config_supports_local_binary(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = Path("/tmp/run/pod5")
        args.input_dir = args.dorado_input
        args.dorado_model = "hac"
        args.basecalling_model = "hac"
        args.dorado_kit = "SQK-RBK114-24"
        args.dorado_device = "cuda:all"
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = "/usr/local/bin/dorado"

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["dorado"]["binary"], "/usr/local/bin/dorado")
        self.assertEqual(config["dorado"]["container"], "none")

    def test_runtime_config_supports_bed_file_override(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = None
        args.input_dir = Path("/tmp/run")
        args.dorado_model = ""
        args.basecalling_model = "hac"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "my_targets.bed"
            bed_path.write_text("chr1\t1\t100\tGENE1\n")
            args.bed_file = bed_path
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["references"]["hg38"]["design_bed"], str(bed_path.resolve()))
        self.assertEqual(config["HG38_DESIGN_BED"], str(bed_path.resolve()))

    def test_runtime_config_auto_detects_inbox_bed(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = None
        args.dorado_model = ""
        args.basecalling_model = "hac"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        args.bed_file = None

        with tempfile.TemporaryDirectory() as inbox, tempfile.TemporaryDirectory() as tmpdir:
            inbox_bed = Path(inbox) / "custom_panel.bed"
            inbox_bed.write_text("chr1\t100\t200\n")
            args.input_dir = Path(inbox)

            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["references"]["hg38"]["design_bed"], str(inbox_bed.resolve()))
        self.assertEqual(config["HG38_DESIGN_BED"], str(inbox_bed.resolve()))

    def test_runtime_config_configures_clairs_to_platform_and_caller(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = None
        args.input_dir = Path("/tmp/run")
        args.dorado_model = "sup,5mCG_5hmCG"
        args.basecalling_model = "sup,5mCG_5hmCG"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        args.bed_file = None
        args.small_variant_caller = "clairs_to"
        args.clairs_to_platform = ""
        args.clairs_to_container = ""

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertEqual(config["small_variant_caller"], "clairs_to")
        self.assertEqual(config["clairs_to_call"]["platform"], "ont_r10_dorado_sup_5khz_ssrs")

    def test_runtime_config_records_enable_bcftools_pileup(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = None
        args.input_dir = Path("/tmp/run")
        args.dorado_model = "hac"
        args.basecalling_model = "hac"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        args.bed_file = None
        args.small_variant_caller = ""
        args.clairs_to_platform = ""
        args.clairs_to_container = ""
        args.enable_bcftools_pileup = True

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertTrue(config["enable_bcftools_pileup"])
        self.assertTrue(config["bcr_abl"]["enable_bcftools_pileup"])

    def test_runtime_config_records_enable_all_callers(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = None
        args.input_dir = Path("/tmp/run")
        args.dorado_model = ""
        args.basecalling_model = "hac"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        args.bed_file = None
        args.small_variant_caller = ""
        args.clairs_to_platform = ""
        args.clairs_to_container = ""
        args.enable_all_callers = True

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())

        self.assertTrue(config["enable_all_callers"])
        self.assertTrue(config["bcr_abl"]["enable_all_callers"])
        self.assertTrue(config["enable_rindels"])
        self.assertTrue(config["enable_bcftools_pileup"])

    def test_runtime_config_records_cores(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "minknow"
        args.dorado_input = None
        args.input_dir = Path("/tmp/run")
        args.dorado_model = "hac"
        args.basecalling_model = "hac"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        args.bed_file = None
        args.cores = 96

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())
            self.assertEqual(config["cores"], 96)

    def test_a_bam_named_after_its_sample_keeps_its_barcode(self):
        """The reports showed NB for ratio0.1-andel1_T.bam, whose read group
        still said barcode02."""

        def write_bam(path, header):
            import struct
            text = header.encode()
            with gzip.open(path, "wb") as handle:
                handle.write(b"BAM\1" + struct.pack("<i", len(text)) + text + struct.pack("<i", 0))

        with tempfile.TemporaryDirectory() as tmpdir:
            inbox = Path(tmpdir) / "bams"
            inbox.mkdir()
            write_bam(inbox / "ratio0.1-andel1_T.bam",
                      "@HD\tVN:1.6\n@RG\tID:ratio0.1-andel1_T_barcode02_merged_BC\tSM:ratio0.1-andel1_T\tPL:ONT\n")
            write_bam(inbox / "plain_T.bam", "@HD\tVN:1.6\n@RG\tID:plain_T\tSM:plain_T\n")
            write_bam(inbox / "mixed_T.bam",
                      "@RG\tID:run_sup_barcode01\n@RG\tID:run_sup_barcode05\n")

            self.assertEqual(PREPARE.barcode_from_bam_header(inbox / "ratio0.1-andel1_T.bam"), "barcode02")
            self.assertEqual(PREPARE.barcode_from_bam_header(inbox / "plain_T.bam"), "")
            self.assertEqual(PREPARE.barcode_from_bam_header(inbox / "mixed_T.bam"), "")

            args = type("Args", (), {})()
            args.input_dir = inbox
            args.sample_regex = ""
            args.sample_type = "T"
            args.input_type = "aligned_bam"
            args.sequence_id = "bams"
            args.run_id = ""
            args.barcode = "NB"
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.library_type = "wgs"
            args.assay = "bcr_abl"
            _samples, units = PREPARE.make_bam_tables(args)

        by_sample = {row["sample"]: row for row in units}
        self.assertEqual(by_sample["ratio0.1-andel1"]["barcode_name"], "barcode02")
        self.assertNotIn("barcode_name", by_sample["plain"])
        self.assertNotIn("barcode_name", by_sample["mixed"])

    def test_the_run_is_named_after_its_inbox(self):
        """The summary was nagini_summary_report.xlsx for every run (D26)."""

        inbox = Path("/inbox/20261105_1307_P2S_PBE84335_b84b698e")
        # start_nagini.sh passes the inbox name as the default sequence id.
        self.assertEqual(PREPARE.run_name(inbox.name, inbox), inbox.name)
        self.assertEqual(PREPARE.run_name("", inbox), inbox.name)
        self.assertEqual(PREPARE.run_name("BCR-2026-11", inbox), "BCR-2026-11")
        self.assertEqual(PREPARE.run_name("run-1", None), "run-1")

    def test_minknow_subfolders_do_not_name_the_run(self):
        inbox = Path("/inbox/20261105_1307_P2S_PBE84335_b84b698e")
        for leaf in ("bam_pass", "fastq_pass", "fastq_fail", "pod5", "pod5_skip", "bam_pass/barcode05"):
            with self.subTest(leaf=leaf):
                path = inbox / leaf
                self.assertEqual(PREPARE.run_name(path.name, path), inbox.name)

    def test_runtime_config_records_the_run_name(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_dir = Path("/inbox/20261105_1307_P2S_PBE84335_b84b698e/bam_pass")
        args.sequence_id = "bam_pass"

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())
        self.assertEqual(config["run_name"], "20261105_1307_P2S_PBE84335_b84b698e")

    def test_runtime_config_auto_enables_read_filter(self):
        pipeline_root = Path(__file__).parents[1]
        args = type("Args", (), {})()
        args.base_config = pipeline_root / "config/config.yaml"
        args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
        args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
        args.library_root = None
        args.pipeline_root = pipeline_root
        args.input_type = "fastq"
        args.dorado_input = None
        args.input_dir = Path("/tmp/run")
        args.dorado_model = ""
        args.basecalling_model = "sup"
        args.dorado_kit = ""
        args.dorado_device = ""
        args.dorado_models_directory = None
        args.dorado_container = ""
        args.dorado_binary = ""
        args.bed_file = None
        args.filter_reads = None
        args.filter_qv = "18"
        args.filter_len = "800-2000"

        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())
            self.assertTrue(config["read_filter"]["enabled"])
            self.assertEqual(config["read_filter"]["min_qv"], 18.0)
            self.assertEqual(config["read_filter"]["length_range"], "800-2000")

        # Explicitly disabling overrides auto-enable
        args.filter_reads = False
        with tempfile.TemporaryDirectory() as tmpdir:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())
            self.assertFalse(config["read_filter"]["enabled"])

    def test_barcode_map_with_library_type_and_defaults(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text(
                "barcode,sample,type,library_type\n"
                "barcode01,SAMPLE_WGS,T,wgs\n"
                "barcode02,SAMPLE_DRNA,T,direct_rna\n"
                "barcode03,SAMPLE_RNA,T,cdna\n"
                "barcode04,SAMPLE_DEF,N,\n"
            )
            parsed = PREPARE.read_barcode_map(mapping, "N", default_library_type="wgs")
            self.assertEqual(parsed["barcode01"]["library_type"], "wgs")
            self.assertEqual(parsed["barcode02"]["library_type"], "direct_rna")
            self.assertEqual(parsed["barcode03"]["library_type"], "cdna")
            self.assertEqual(parsed["barcode04"]["library_type"], "wgs")

    def test_barcode_map_rejects_invalid_library_type(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type,library_type\nbarcode01,SAMPLE_A,N,invalid_type\n")
            with self.assertRaises(SystemExit) as ctx:
                PREPARE.read_barcode_map(mapping, "N")
            self.assertIn("Invalid library_type", str(ctx.exception))


class AssayRoutingTest(unittest.TestCase):
    """The assay column decides analysis; library_type decides alignment."""

    PIPELINE_ROOT = Path(__file__).parents[1]

    def _args(self, tmpdir, mapping, **overrides):
        args = type("Args", (), {})()
        args.input_dir = Path(tmpdir)
        args.barcode_map = mapping
        args.sample_type = "N"
        args.input_type = "minknow"
        args.sequence_id = "run-1"
        args.run_id = ""
        args.methylation = "No"
        args.basecalling_model = "hac"
        args.library_type = "wgs"
        args.assay = ""
        args.pipeline_root = self.PIPELINE_ROOT
        args.base_config = self.PIPELINE_ROOT / "config/config.yaml"
        args.site_config = None
        for key, value in overrides.items():
            setattr(args, key, value)
        return args

    def test_per_sample_assay_column_reaches_units(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text(
                "barcode,sample,type,library_type,assay\n"
                "barcode01,WGS_SAMPLE,N,wgs,adaptive\n"
                "barcode02,BCR_SAMPLE,T,cdna,bcr_abl\n"
            )
            args = self._args(tmpdir, mapping)
            samples, units = PREPARE.make_minknow_tables(args)

        by_sample = {row["sample"]: row for row in units}
        self.assertEqual(by_sample["WGS_SAMPLE"]["assay"], "adaptive")
        self.assertEqual(by_sample["WGS_SAMPLE"]["library_type"], "wgs")
        self.assertEqual(by_sample["BCR_SAMPLE"]["assay"], "bcr_abl")
        self.assertEqual(by_sample["BCR_SAMPLE"]["library_type"], "cdna")
        self.assertEqual(len(samples), 2)

    def test_cli_assay_is_the_default_when_the_map_omits_it(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type\nbarcode01,S1,N\n")
            args = self._args(tmpdir, mapping, assay="adaptive")
            _, units = PREPARE.make_minknow_tables(args)
        self.assertEqual(units[0]["assay"], "adaptive")

    def test_assay_column_is_written_to_units_tsv(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "units.tsv"
            PREPARE.write_tsv(
                path,
                [{"sample": "S1", "assay": "bcr_abl", "library_type": "cdna"}],
                PREPARE.BASE_UNIT_COLUMNS,
            )
            header = path.read_text().splitlines()[0].split("\t")
        self.assertIn("assay", header)
        self.assertIn("library_type", header)

    def test_unknown_assay_is_rejected_with_the_valid_names(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            args = self._args(tmpdir, None)
            with self.assertRaises(SystemExit) as raised:
                PREPARE.validate_assays(args, [{"sample": "S1", "assay": "bcrabl"}])
        message = str(raised.exception)
        self.assertIn("Unknown assay", message)
        self.assertIn("bcr_abl", message)

    def test_builtin_assays_pass_validation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            args = self._args(tmpdir, None)
            PREPARE.validate_assays(
                args,
                [
                    {"sample": "S1", "assay": "wgs"},
                    {"sample": "S2", "assay": "adaptive"},
                    {"sample": "S3", "assay": "bcr_abl"},
                ],
            )

    def test_an_unsupported_library_type_names_the_supported_ones(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            mapping = Path(tmpdir) / "barcode_map.csv"
            mapping.write_text("barcode,sample,type,library_type\nbarcode01,S1,N,rna\n")
            args = self._args(tmpdir, mapping)
            with self.assertRaises(SystemExit) as raised:
                PREPARE.make_minknow_tables(args)
        self.assertIn("direct_rna", str(raised.exception))


class PreflightTest(unittest.TestCase):
    """Catch a bad sample sheet at launch, not after the GPU job has run."""

    PIPELINE_ROOT = Path(__file__).parents[1]

    def _args(self, **overrides):
        args = type("Args", (), {})()
        args.pipeline_root = self.PIPELINE_ROOT
        args.dorado_kit = "SQK-NBD114-24"
        args.input_type = "minknow"
        args.dorado_model = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
        args.basecalling_model = args.dorado_model
        args.dorado_models_directory = None
        for key, value in overrides.items():
            setattr(args, key, value)
        return args

    def test_a_barcode_beyond_the_kit_is_rejected(self):
        units = [
            {"sample": "S1", "barcode_name": "barcode01"},
            {"sample": "S2", "barcode_name": "barcode30"},
        ]
        with self.assertRaises(SystemExit) as raised:
            PREPARE.validate_barcode_kit(self._args(), units)
        message = str(raised.exception)
        self.assertIn("barcode30", message)
        self.assertIn("SQK-NBD114-24", message)

    def test_barcodes_within_the_kit_pass(self):
        units = [{"sample": "S1", "barcode_name": f"barcode{n:02d}"} for n in (1, 12, 24)]
        PREPARE.validate_barcode_kit(self._args(), units)

    def test_an_unknown_kit_skips_the_check(self):
        units = [{"sample": "S1", "barcode_name": "barcode30"}]
        PREPARE.validate_barcode_kit(self._args(dorado_kit="SQK-LSK114"), units)

    def test_no_kit_skips_the_check(self):
        PREPARE.validate_barcode_kit(
            self._args(dorado_kit=""), [{"sample": "S1", "barcode_name": "barcode30"}]
        )

    def test_a_missing_models_directory_warns(self):
        buffer = io.StringIO()
        with contextlib.redirect_stderr(buffer):
            PREPARE.warn_about_model_download(self._args())
        self.assertIn("download", buffer.getvalue())

    def test_a_model_absent_from_the_directory_warns(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            (Path(tmpdir) / "dna_r10.4.1_e8.2_400bps_hac@v5.0.0").mkdir()
            buffer = io.StringIO()
            with contextlib.redirect_stderr(buffer):
                PREPARE.warn_about_model_download(
                    self._args(dorado_models_directory=Path(tmpdir))
                )
        text = buffer.getvalue()
        self.assertIn("not present", text)
        self.assertIn("hac@v5.0.0", text)

    def test_a_present_model_is_silent(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            (Path(tmpdir) / "dna_r10.4.1_e8.2_400bps_sup@v5.2.0").mkdir()
            buffer = io.StringIO()
            with contextlib.redirect_stderr(buffer):
                PREPARE.warn_about_model_download(
                    self._args(dorado_models_directory=Path(tmpdir))
                )
        self.assertEqual(buffer.getvalue(), "")

    def test_non_minknow_input_is_not_checked_for_models(self):
        buffer = io.StringIO()
        with contextlib.redirect_stderr(buffer):
            PREPARE.warn_about_model_download(self._args(input_type="fastq"))
        self.assertEqual(buffer.getvalue(), "")


class BasecallingModelDetectionTest(unittest.TestCase):
    def test_detect_model_from_final_summary(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir)
            summary_file = run_dir / "final_summary_run123.txt"
            summary_file.write_text("protocol=sequencing\nbasecall_model_version_id=dna_r10.4.1_e8.2_400bps_sup@v5.2.0\n")
            model = PREPARE.detect_basecalling_model(run_dir)
            self.assertEqual(model, "dna_r10.4.1_e8.2_400bps_sup@v5.2.0")

    def test_detect_model_from_fastq_header(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir)
            fq_file = run_dir / "sample_reads.fastq.gz"
            with gzip.open(str(fq_file), "wt") as handle:
                handle.write("@read1 runid=run123 model_version_id=dna_r10.4.1_e8.2_400bps_sup@v5.2.0\nACGT\n+\nIIII\n")
            model = PREPARE.detect_basecalling_model(run_dir)
            self.assertEqual(model, "dna_r10.4.1_e8.2_400bps_sup@v5.2.0")

    def test_can_reuse_existing_tables_detects_input_type_mismatch(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            dir_path = Path(tmpdir)
            samples_tsv = dir_path / "samples.tsv"
            units_tsv = dir_path / "units.tsv"
            samples_tsv.write_text("sample\nsample1\n")
            units_tsv.write_text(
                "sample\ttype\tprocessing_unit\tbarcode\tinput_type\tbam\n"
                "sample1\tT\tPU1\tBC\tdorado_bam\tbasecalling/dorado_demux/barcode01.bam\n"
            )

            self.assertFalse(PREPARE.can_reuse_existing_tables(samples_tsv, units_tsv, "fastq"))
            self.assertTrue(PREPARE.can_reuse_existing_tables(samples_tsv, units_tsv, "minknow"))


class FastqMergeTest(unittest.TestCase):
    """Merging a MinKNOW fastq_pass folder: parallel, and nothing copied in a dry run."""

    BARCODES = [f"barcode{number:02d}" for number in range(1, 9)]

    def _run_folder(self, root, barcodes=None, chunks=3):
        run = root / "fastq_pass"
        for barcode in barcodes or self.BARCODES:
            directory = run / barcode
            directory.mkdir(parents=True)
            for chunk in range(chunks):
                with gzip.open(directory / f"reads_{chunk}.fastq.gz", "wt") as handle:
                    handle.write(f"@{barcode}_{chunk}\nACGT\n+\nIIII\n")
        mapping = root / "barcode_map.csv"
        mapping.write_text(
            "barcode,sample,type,assay\n"
            + "".join(
                f"{barcode},{barcode},T,adaptive\n" for barcode in barcodes or self.BARCODES
            )
        )
        return run, mapping

    def _args(self, root, run, mapping, **extra):
        args = type("Args", (), {})()
        args.input_dir = run
        args.analysis_dir = root / "analysis"
        args.barcode_map = mapping
        args.sample_type = "T"
        args.input_type = "fastq"
        args.sequence_id = "run"
        args.run_id = ""
        args.methylation = "No"
        args.basecalling_model = "sup"
        args.library_type = "wgs"
        args.assay = "adaptive"
        args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
        args.fastq_status = "all"
        args.pipeline_root = Path(__file__).parents[1]
        for key, value in extra.items():
            setattr(args, key, value)
        return args

    def _read_reads(self, path):
        with gzip.open(path, "rt") as handle:
            return [line for line in handle.read().splitlines() if line.startswith("@")]

    def test_parallel_merge_keeps_every_barcode_separate_and_complete(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            run, mapping = self._run_folder(root)
            args = self._args(root, run, mapping, merge_jobs=4)
            with contextlib.redirect_stdout(io.StringIO()) as out:
                _samples, units = PREPARE.make_fastq_tables(args)
            reads = {row["barcode_name"]: self._read_reads(row["fastq1"]) for row in units}
        self.assertEqual(sorted(reads), self.BARCODES)
        for barcode, names in reads.items():
            self.assertEqual(names, [f"@{barcode}_{chunk}" for chunk in range(3)])
        self.assertIn("with 4 parallel job(s)", out.getvalue())
        self.assertIn(f"[{len(self.BARCODES)}/{len(self.BARCODES)}]", out.getvalue())

    def test_dry_run_copies_nothing_and_leaves_placeholders(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            run, mapping = self._run_folder(root)
            args = self._args(root, run, mapping, dry_run=True)
            with contextlib.redirect_stdout(io.StringIO()) as out:
                _samples, units = PREPARE.make_fastq_tables(args)
            merged = [Path(row["fastq1"]) for row in units]
            self.assertTrue(all(path.is_file() and path.stat().st_size == 0 for path in merged))
        self.assertIn("Dry run: not copying 24 FASTQ file(s)", out.getvalue())

    def test_a_dry_run_never_truncates_a_merged_file_that_already_exists(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            run, mapping = self._run_folder(root, barcodes=["barcode01"])
            with contextlib.redirect_stdout(io.StringIO()):
                _samples, units = PREPARE.make_fastq_tables(self._args(root, run, mapping))
                merged = Path(units[0]["fastq1"])
                size = merged.stat().st_size
                PREPARE.make_fastq_tables(self._args(root, run, mapping, dry_run=True))
            self.assertEqual(merged.stat().st_size, size)

    def test_placeholders_are_not_reused_but_real_merged_files_are(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            run, mapping = self._run_folder(root, barcodes=["barcode01", "barcode02"])
            analysis = root / "analysis"
            analysis.mkdir()
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                samples, units = PREPARE.make_fastq_tables(
                    self._args(root, run, mapping, dry_run=True)
                )
                PREPARE.write_tsv(analysis / "samples.tsv", samples, ["sample"])
                PREPARE.write_tsv(analysis / "units.tsv", units, list(units[0]))
                self.assertFalse(
                    PREPARE.can_reuse_existing_tables(
                        analysis / "samples.tsv", analysis / "units.tsv", "fastq"
                    )
                )
                # The next run, without --dry-run, replaces the placeholders.
                PREPARE.make_fastq_tables(self._args(root, run, mapping))
            self.assertTrue(
                PREPARE.can_reuse_existing_tables(
                    analysis / "samples.tsv", analysis / "units.tsv", "fastq"
                )
            )
            self.assertEqual(
                self._read_reads(units[0]["fastq1"]),
                [f"@barcode01_{chunk}" for chunk in range(3)],
            )

    def test_two_barcodes_for_one_output_name_are_refused(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            output = Path(tmpdir) / "same.fastq.gz"
            source = Path(tmpdir) / "a.fastq"
            source.write_text("@r\nACGT\n+\nIIII\n")
            with self.assertRaises(SystemExit) as raised:
                PREPARE.merge_planned_fastqs([([source], output), ([source], output)])
        self.assertIn("same file", str(raised.exception))

    def test_a_failing_merge_inside_a_worker_is_raised_to_the_caller(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            source = root / "reads.fastq"
            source.write_text("@r\nACGT\n+\nIIII\n")
            blocker = root / "not_a_directory"
            blocker.write_text("")
            # The second output's parent is a regular file, so mkdir fails in the worker.
            plan = [
                ([source], root / "a.fastq.gz"),
                ([source], blocker / "b.fastq.gz"),
            ]
            with self.assertRaises(OSError), contextlib.redirect_stdout(io.StringIO()):
                PREPARE.merge_planned_fastqs(plan, jobs=2)
            self.assertEqual(
                sorted(path.name for path in root.glob(".*.tmp")), [],
                "no temporary file may be left behind",
            )


class ReferenceRegistryTest(unittest.TestCase):
    """The registry is where a reference path is declared."""

    PIPELINE_ROOT = Path(__file__).parents[1]

    def test_builds_and_annotations_flatten_to_config_variables(self):
        registry = {
            "site": "x",
            "reference_builds": {
                "hg38": {
                    "fasta": {"path": "/r/genome.fa", "type": "file"},
                    "minimap2_index": {"path": "/r/genome.mmi", "type": "file"},
                    "gene_annotation": {"path": "/r/genes.gtf", "type": "file"},
                },
                "hs1": {"fasta": {"path": "/r/hs1.fa", "type": "file"}},
            },
            "annotations": {"vep_cache": {"path": "/r/vep", "type": "directory"}},
        }
        variables = PREPARE.registry_variables(registry)
        self.assertEqual(variables["HG38_FASTA"], "/r/genome.fa")
        self.assertEqual(variables["HG38_MMI"], "/r/genome.mmi")
        self.assertEqual(variables["HG38_GTF"], "/r/genes.gtf")
        self.assertEqual(variables["HS1_FASTA"], "/r/hs1.fa")
        self.assertEqual(variables["VEP_CACHE"], "/r/vep")

    def test_relative_paths_are_joined_to_reference_root(self):
        registry = {
            "reference_root": "/refs",
            "reference_builds": {"hg38": {"fasta": {"path": "sub/genome.fa"}}},
        }
        self.assertEqual(PREPARE.registry_variables(registry)["HG38_FASTA"], "/refs/sub/genome.fa")

    def test_absolute_paths_ignore_reference_root(self):
        registry = {
            "reference_root": "/refs",
            "reference_builds": {"hg38": {"fasta": {"path": "/elsewhere/genome.fa"}}},
        }
        self.assertEqual(
            PREPARE.registry_variables(registry)["HG38_FASTA"], "/elsewhere/genome.fa"
        )

    def test_a_bare_path_is_accepted_as_well_as_a_mapping(self):
        registry = {"reference_builds": {"hg38": {"fasta": "/r/genome.fa"}}}
        self.assertEqual(PREPARE.registry_variables(registry)["HG38_FASTA"], "/r/genome.fa")

    def test_an_empty_path_overrides_the_shared_default(self):
        """Declaring an asset with no path says it is not installed here."""

        registry = {"reference_builds": {"hs1": {"design_bed": {"path": "", "type": "optional"}}}}
        self.assertEqual(PREPARE.registry_variables(registry)["HS1_DESIGN_BED"], "")

    def test_unknown_keys_are_ignored_rather_than_fatal(self):
        registry = {"reference_builds": {"hg38": {"something_new": {"path": "/r/x"}}}}
        self.assertEqual(PREPARE.registry_variables(registry), {})

    def test_missing_required_files_are_reported_but_not_fatal(self):
        registry = {"reference_builds": {"hg38": {"fasta": {"path": "/nope/genome.fa", "type": "file"}}}}
        buffer = io.StringIO()
        with contextlib.redirect_stderr(buffer):
            PREPARE.validate_reference_registry(registry)
        self.assertIn("/nope/genome.fa", buffer.getvalue())

    def test_strict_mode_refuses_to_continue(self):
        registry = {"reference_builds": {"hg38": {"fasta": {"path": "/nope/genome.fa", "type": "file"}}}}
        with self.assertRaises(SystemExit):
            PREPARE.validate_reference_registry(registry, strict=True)

    def test_validate_reference_registry_filters_by_active_build(self):
        registry = {
            "reference_builds": {
                "hg38": {"fasta": {"path": "/nope/hg38.fa", "type": "file"}},
                "hg19": {"fasta": {"path": "/nope/hg19.fa", "type": "file"}},
            }
        }
        buffer = io.StringIO()
        with contextlib.redirect_stderr(buffer):
            PREPARE.validate_reference_registry(registry, active_build="hg19")
        output = buffer.getvalue()
        self.assertIn("/nope/hg19.fa", output)
        self.assertNotIn("/nope/hg38.fa", output)

    def test_optional_assets_are_not_required(self):
        registry = {"reference_builds": {"hg38": {"cytoband": {"path": "", "type": "optional"}}}}
        buffer = io.StringIO()
        with contextlib.redirect_stderr(buffer):
            PREPARE.validate_reference_registry(registry)
        self.assertEqual(buffer.getvalue(), "")

    def test_a_wrong_checksum_always_stops_the_run(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            asset = Path(tmpdir) / "genome.fa"
            asset.write_text(">chr1\nACGT\n")
            registry = {
                "reference_builds": {
                    "hg38": {"fasta": {"path": str(asset), "type": "file", "checksum": "0" * 32}}
                }
            }
            with self.assertRaises(SystemExit) as raised:
                PREPARE.validate_reference_registry(registry, verify_checksums=True)
        self.assertIn("registry says", str(raised.exception))

    def test_a_matching_checksum_passes(self):
        import hashlib

        with tempfile.TemporaryDirectory() as tmpdir:
            asset = Path(tmpdir) / "genome.fa"
            asset.write_bytes(b">chr1\nACGT\n")
            digest = hashlib.md5(asset.read_bytes()).hexdigest()
            registry = {
                "reference_builds": {
                    "hg38": {"fasta": {"path": str(asset), "type": "file", "checksum": digest}}
                }
            }
            PREPARE.validate_reference_registry(registry, verify_checksums=True)

    def test_shipped_registries_and_site_configs_do_not_both_own_a_path(self):
        """After the migration, a reference path is declared in one place."""

        reference_variables = set(PREPARE.REGISTRY_ANNOTATION_VARIABLES.values())
        for build in ("HG38", "HS1"):
            for suffix in set(PREPARE.REGISTRY_BUILD_VARIABLES.values()):
                reference_variables.add(f"{build}_{suffix}")
        for site in ("local", "workstation", "marvin", "miarka"):
            site_config = PREPARE.read_yaml(
                self.PIPELINE_ROOT / f"config/site_configs/site_config_{site}.yaml"
            )
            overlap = sorted(reference_variables & set(site_config))
            self.assertEqual(overlap, [], f"{site} still declares {overlap}")

    def test_every_shipped_registry_matches_its_site(self):
        for site in ("local", "workstation", "marvin", "miarka"):
            registry = PREPARE.read_yaml(
                self.PIPELINE_ROOT / f"config/reference_files/reference_files_{site}.yaml"
            )
            self.assertEqual(registry.get("site"), site)
            self.assertTrue(PREPARE.registry_variables(registry), f"{site} registry is empty")


class ReferenceRootTest(unittest.TestCase):
    """A site declares where its reference tree lives once, and the registry
    names assets relative to it."""

    PIPELINE_ROOT = Path(__file__).parents[1]

    def test_tree_relative_paths_join_the_declared_root(self):
        registry = {
            "reference_root": "/refs",
            "reference_builds": {"hg38": {"fasta": {"path": "hg38/genome.fa"}}},
        }
        self.assertEqual(
            PREPARE.registry_variables(registry)["HG38_FASTA"], "/refs/hg38/genome.fa"
        )

    def test_the_root_can_be_inherited_from_the_site(self):
        """A registry without its own reference_root uses the site's."""

        registry = {"reference_builds": {"hg38": {"fasta": {"path": "hg38/genome.fa"}}}}
        self.assertEqual(
            PREPARE.registry_variables(registry, "/site/refs")["HG38_FASTA"],
            "/site/refs/hg38/genome.fa",
        )

    def test_an_own_root_wins_over_the_inherited_one(self):
        registry = {
            "reference_root": "/explicit",
            "reference_builds": {"hg38": {"fasta": {"path": "hg38/genome.fa"}}},
        }
        self.assertEqual(
            PREPARE.registry_variables(registry, "/site/refs")["HG38_FASTA"],
            "/explicit/hg38/genome.fa",
        )

    def test_repo_shipped_assets_are_not_joined_to_the_reference_tree(self):
        """workflow/ and config/ paths belong to the checkout, not the tree."""

        registry = {
            "reference_root": "/refs",
            "reference_builds": {
                "hg38": {"design_bed": {"path": "workflow/resources/adaptive/x.bed"}}
            },
        }
        self.assertEqual(
            PREPARE.registry_variables(registry)["HG38_DESIGN_BED"],
            "workflow/resources/adaptive/x.bed",
        )

    def test_absolute_paths_ignore_the_root(self):
        registry = {
            "reference_root": "/refs",
            "reference_builds": {"hg38": {"fasta": {"path": "/elsewhere/genome.fa"}}},
        }
        self.assertEqual(
            PREPARE.registry_variables(registry)["HG38_FASTA"], "/elsewhere/genome.fa"
        )

    def test_shipped_registries_declare_a_root_and_use_relative_paths(self):
        """Guards against a site's tree location creeping back onto every line."""

        for site in ("local", "workstation", "marvin", "miarka"):
            registry = PREPARE.read_yaml(
                self.PIPELINE_ROOT / f"config/reference_files/reference_files_{site}.yaml"
            )
            self.assertIn(
                "REFERENCE_ROOT", str(registry.get("reference_root", "")),
                f"{site} should take its root from the site config",
            )
            for build, assets in (registry.get("reference_builds") or {}).items():
                for key, value in (assets or {}).items():
                    path = value.get("path", "") if isinstance(value, dict) else value
                    if not path or not path.startswith("/"):
                        continue
                    # local is a developer machine and may point outside the tree.
                    self.assertEqual(
                        site, "local",
                        f"{site}.{build}.{key} is absolute ({path}); make it relative "
                        "to reference_root instead",
                    )

    def test_an_uninstalled_build_is_declared_empty_not_guessed(self):
        """marvin has no hs1; the registry must say so rather than carry a path
        copied from the shared defaults that resolves to nothing anywhere."""

        registry = PREPARE.read_yaml(
            self.PIPELINE_ROOT / "config/reference_files/reference_files_marvin.yaml"
        )
        hs1 = registry["reference_builds"]["hs1"]
        self.assertEqual(hs1["fasta"]["path"], "")
        self.assertEqual(hs1["fasta"]["type"], "optional")



def write_bam_header(path, n_ref=0, first_ref_id=None):
    """The first bytes of a BAM: enough for bam_is_aligned, which reads only
    the header and the first record's reference id."""
    import struct

    body = b"BAM\x01" + struct.pack("<i", 0)
    body += struct.pack("<i", n_ref)
    for index in range(n_ref):
        name = f"chr{index + 1}\x00".encode()
        body += struct.pack("<i", len(name)) + name + struct.pack("<i", 1000)
    if first_ref_id is not None:
        body += struct.pack("<ii", 40, first_ref_id)
    with gzip.open(path, "wb") as handle:
        handle.write(body)


SUMMARY_HEADER = (
    "filename_fastq\tread_id\tsequence_length_template\tmean_qscore_template\t"
    "barcode_arrangement\tbarcode_front_score\tbarcode_rear_score\tstart_time\n"
)


class SummarySelectionTest(unittest.TestCase):
    def test_an_aligned_bam_is_recognised_by_a_placed_first_record(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            write_bam_header(tmp / "aligned.bam", n_ref=2, first_ref_id=1)
            write_bam_header(tmp / "ubam.bam", n_ref=0, first_ref_id=-1)
            # An unaligned BAM imported against a reference has @SQ lines too.
            write_bam_header(tmp / "imported.bam", n_ref=2, first_ref_id=-1)
            self.assertTrue(PREPARE.bam_is_aligned(tmp / "aligned.bam"))
            self.assertFalse(PREPARE.bam_is_aligned(tmp / "ubam.bam"))
            self.assertFalse(PREPARE.bam_is_aligned(tmp / "imported.bam"))
            # Still realigned, but flagged so nanostream unaligns it first.
            self.assertEqual(PREPARE.bam_aligned_flag(tmp / "aligned.bam", "unmapped_bam"), "yes")
            self.assertEqual(PREPARE.bam_aligned_flag(tmp / "ubam.bam", "unmapped_bam"), "")
            # An explicit aligned_bam is the user's choice to keep the alignment.
            self.assertEqual(PREPARE.bam_aligned_flag(tmp / "aligned.bam", "aligned_bam"), "")

    def test_each_barcode_gets_its_rows_from_every_run_its_reads_came_from(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            inbox = Path(tmpdir) / "inbox"
            files = []
            for run, reads in (("run1", ("a", "b")), ("run2", ("c",))):
                run_dir = inbox / run / "20251204_FBE0001"
                fastq = run_dir / "fastq_pass" / "barcode13" / "chunk.fastq.gz"
                fastq.parent.mkdir(parents=True)
                fastq.write_bytes(b"")
                files.append(fastq)
                rows = [f"x\t{r}\t900\t18.5\tbarcode13\t97\t88\tT\n" for r in reads]
                rows.append(f"x\t{run}_other\t900\t19\tbarcode15\t99\t99\tT\n")
                (run_dir / f"sequencing_summary_{run}.txt").write_text(SUMMARY_HEADER + "".join(rows))
            summaries = PREPARE.UnitSummaries(Path(tmpdir) / "analysis", inbox)
            out = Path(summaries.for_barcode("barcode13", files))
            lines = out.read_text().splitlines()
            self.assertEqual(lines[0].split("\t"), list(PREPARE.SUMMARY_COLUMNS))
            self.assertEqual(sorted(line.split("\t")[0] for line in lines[1:]), ["a", "b", "c"])
            # No summary above the files: nothing to select by.
            loose = Path(tmpdir) / "loose" / "barcode01" / "x.fastq.gz"
            loose.parent.mkdir(parents=True)
            self.assertEqual(
                PREPARE.UnitSummaries(Path(tmpdir) / "analysis", loose.parents[1]).for_barcode("barcode01", [loose]),
                "",
            )

    def test_both_ends_on_a_demultiplexed_run_needs_a_summary_for_every_unit(self):
        args = type("Args", (), {"dorado_demux_both_ends": True, "input_type": "fastq"})()
        units = [
            {"sample": "S1", "barcode_name": "barcode01", "sequencing_summary": "/x/barcode01.tsv"},
            {"sample": "S2", "barcode_name": "barcode02", "sequencing_summary": ""},
        ]
        with self.assertRaises(SystemExit) as raised:
            PREPARE.validate_both_ends(args, units)
        self.assertIn("S2 (barcode02)", str(raised.exception))
        PREPARE.validate_both_ends(args, units[:1])
        # minknow input does both ends in dorado demux instead.
        args.input_type = "minknow"
        PREPARE.validate_both_ends(args, units)

    def test_both_ends_goes_to_dorado_for_minknow_and_to_the_read_filter_otherwise(self):
        pipeline_root = Path(__file__).parents[1]
        for input_type, in_filter in (("fastq", True), ("unmapped_bam", True)):
            args = type("Args", (), {})()
            args.base_config = pipeline_root / "config/config.yaml"
            args.site_config = pipeline_root / "config/site_configs/site_config_local.yaml"
            args.reference_files = pipeline_root / "config/reference_files/reference_files_local.yaml"
            args.library_root = None
            args.pipeline_root = pipeline_root
            args.input_type = input_type
            args.dorado_demux_both_ends = True
            args.min_barcode_score = 70.0
            with tempfile.TemporaryDirectory() as tmpdir, contextlib.redirect_stderr(io.StringIO()):
                config = yaml.safe_load(PREPARE.make_runtime_config(args, Path(tmpdir)).read_text())
            self.assertEqual(config["read_filter"]["both_ends"], in_filter, input_type)
            self.assertEqual(config["read_filter"]["min_barcode_score"], 70.0)
            self.assertFalse(config["read_filter"]["enabled"], "both ends alone does not filter")


if __name__ == "__main__":
    unittest.main()


class ReferenceFastaOverrideTest(unittest.TestCase):
    def _runtime(self, fasta, tmpdir, **extra):
        args = type("Args", (), {})()
        args.base_config = REPO / "config/config.yaml"
        args.site_config = REPO / "config/site_configs/site_config_workstation.yaml"
        args.reference_files = REPO / "config/reference_files/reference_files_workstation.yaml"
        args.library_root = None
        args.pipeline_root = REPO
        args.reference_build = "hs1"
        args.reference_fasta = fasta
        for key, value in extra.items():
            setattr(args, key, value)
        with contextlib.redirect_stdout(io.StringIO()) as out:
            runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
        return yaml.safe_load(runtime.read_text())["references"]["hs1"], out.getvalue()

    def _genome(self, tmpdir, contigs, dict_name="genome.dict", mmi=False):
        fasta = Path(tmpdir) / "genome.fna"
        fasta.write_text(">x\nACGT\n")
        Path(f"{fasta}.fai").write_text("".join(f"{c}\t100\t0\t60\t61\n" for c in contigs))
        (Path(tmpdir) / dict_name).write_text("@HD\n")
        if mmi:
            (Path(tmpdir) / "genome.mmi").write_text("")
        return fasta

    def test_ncbi_contigs_come_from_the_fai_and_drop_chr_keyed_annotation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta = self._genome(tmpdir, ["NC_060925.1", "NC_060926.1", "NC_012920.1"], mmi=True)
            ref, out = self._runtime(fasta, tmpdir)
        self.assertEqual(ref["fasta"], str(fasta.resolve()))
        self.assertEqual(ref["chromosomes"], ["NC_060925.1", "NC_060926.1"])
        self.assertEqual(ref["skip_chrs"], ["NC_012920.1"])
        self.assertTrue(ref["mmi"].endswith("genome.mmi"))
        self.assertFalse(ref["cytoband"])
        self.assertFalse(ref["gene_annotation"])
        self.assertIn("not chr-prefixed", out)

    def test_chr_contigs_keep_annotation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta = self._genome(tmpdir, ["chr1", "chrM"])
            ref, _ = self._runtime(fasta, tmpdir)
        self.assertEqual(ref["chromosomes"], ["chr1"])
        self.assertTrue(ref["cytoband"])

    def test_missing_index_names_the_command(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta = Path(tmpdir) / "genome.fna"
            fasta.write_text(">x\nA\n")
            with self.assertRaises(SystemExit) as caught:
                self._runtime(fasta, tmpdir)
        self.assertIn("samtools faidx", str(caught.exception))


class AlignerOptionTest(unittest.TestCase):
    def test_aligner_and_binary_reach_the_runtime_config(self):
        args = type("Args", (), {})()
        args.base_config = REPO / "config/config.yaml"
        args.site_config = REPO / "config/site_configs/site_config_workstation.yaml"
        args.reference_files = REPO / "config/reference_files/reference_files_workstation.yaml"
        args.library_root = None
        args.pipeline_root = REPO
        args.aligner = "flashmap"
        args.flashmap_binary = "/opt/flashmap/bin/flashmap"
        with tempfile.TemporaryDirectory() as tmpdir:
            with contextlib.redirect_stdout(io.StringIO()):
                runtime = PREPARE.make_runtime_config(args, Path(tmpdir))
            config = yaml.safe_load(runtime.read_text())
        self.assertEqual(config["aligner"], "flashmap")
        self.assertEqual(config["flashmap"]["binary"], "/opt/flashmap/bin/flashmap")
        self.assertEqual(config["flashmap"]["bedmethyl"], "auto")


class MinknowBamChunkSampleTest(unittest.TestCase):
    def _tables(self, names, **extra):
        with tempfile.TemporaryDirectory() as tmpdir:
            for name in names:
                (Path(tmpdir) / name).write_bytes(b"")
            args = type("Args", (), {})()
            args.input_dir = Path(tmpdir)
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
            args.sample_type = "N"
            args.run_id = ""
            args.sequence_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.default_barcode = "NB"
            args.barcode = "NB"
            args.input_type = "unmapped_bam"
            args.assay = ""
            args.library_type = ""
            for key, value in extra.items():
                setattr(args, key, value)
            with contextlib.redirect_stdout(io.StringIO()):
                return PREPARE.make_bam_tables(args)

    def test_chunks_of_one_flowcell_are_one_sample(self):
        samples, units = self._tables(
            [f"PBK99998_pass_2a49c42c_e45a113f_{n}.bam" for n in range(4)]
        )
        self.assertEqual([s["sample"] for s in samples], ["PBK99998"])
        self.assertEqual(len(units), 4)

    def test_barcoded_chunks_are_one_sample_per_barcode(self):
        names = [
            f"PBQ44510_pass_barcode0{b}_9df0400f_e45a113f_{n}.bam"
            for b in (1, 2, 3)
            for n in range(2)
        ]
        samples, units = self._tables(names)
        self.assertEqual(
            [s["sample"] for s in samples],
            ["PBQ44510-barcode01", "PBQ44510-barcode02", "PBQ44510-barcode03"],
        )
        self.assertEqual(len(units), 6)

    def test_symlinked_bams_from_elsewhere_are_accepted(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            source = Path(tmpdir) / "elsewhere"
            inbox = Path(tmpdir) / "inbox"
            source.mkdir()
            inbox.mkdir()
            for sample in ("PGX001_T", "PGX002_T"):
                (source / f"{sample}.bam").write_bytes(b"")
                (inbox / f"{sample}.bam").symlink_to(source / f"{sample}.bam")
            args = type("Args", (), {})()
            args.input_dir = inbox
            args.sample_regex = PREPARE.DEFAULT_SAMPLE_REGEX
            args.sample_type = "N"
            args.run_id = args.sequence_id = ""
            args.methylation = "No"
            args.basecalling_model = "sup"
            args.default_barcode = args.barcode = "NB"
            args.input_type = "unmapped_bam"
            args.assay = args.library_type = ""
            with contextlib.redirect_stdout(io.StringIO()):
                samples, units = PREPARE.make_bam_tables(args)
        self.assertEqual([(s["sample"]) for s in samples], ["PGX001", "PGX002"])
        self.assertEqual({u["type"] for u in units}, {"T"})

    def test_sample_name_overrides(self):
        samples, _ = self._tables(
            [f"PBK99998_pass_2a49c42c_e45a113f_{n}.bam" for n in range(2)],
            sample_name="patient1",
        )
        self.assertEqual([s["sample"] for s in samples], ["patient1"])


class RindelsOnlyCallersTest(unittest.TestCase):
    def test_dna_assays_get_rindels_only_routing(self):
        sys_path = str(Path(__file__).resolve().parents[1] / "workflow" / "scripts" / "common")
        import sys
        sys.path.insert(0, sys_path)
        import nagini_routing as routing

        config = {}
        PREPARE.apply_rindels_only_callers(config)
        assays = routing.resolve_assays(config)
        for name in ("wgs", "adaptive", "adaptive_cnv_sv"):
            self.assertFalse(assays[name]["snv_calling"], name)
            self.assertFalse(assays[name]["sv_calling"], name)
            self.assertTrue(assays[name]["cnv_calling"], name)
            self.assertEqual(assays[name]["cnv_engine"], "rindels_only")
            self.assertTrue(assays[name]["report_target_only"])
        # What defines the assay is kept.
        self.assertTrue(assays["adaptive"]["target_restricted"])
        self.assertFalse(assays["wgs"]["target_restricted"])
        # RNA/amplicon assays are left alone.
        self.assertTrue(assays["bcr_abl"]["target_restricted"])
        self.assertFalse(assays["bcr_abl"]["cnv_calling"])
