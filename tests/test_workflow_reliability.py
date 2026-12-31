import csv
import gzip
import hashlib
import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

ROOT = Path(__file__).parents[1].resolve()
SCRIPTS = ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import assembly_qc
import filter_gff_by_fasta_ids as gff
import preflight
import gene_synteny
import haplotype_comparison as hap
import sample_inputs


class Workspace(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def write(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path


class Reliability(Workspace):
    def test_hpc_wrappers_propagate_failure(self):
        self.write("miniforge3/etc/profile.d/conda.sh", "conda() { :; }\n")
        for name in ("module", "apptainer", "snakemake"):
            path = self.write("bin/" + name, "#!/bin/bash\n" + (
                'if [[ $1 == --version ]]; then exit 0; fi\nexit 42\n' if name == "snakemake" else "exit 0\n"))
            path.chmod(0o755)
        env = dict(HOME=str(self.root), PATH=f"{self.root}/bin:/usr/bin:/bin", SLURM_CPUS_PER_TASK="1", NSLOTS="1")
        for script in (ROOT / "job_scripts").glob("*.sh"):
            with self.subTest(script=script.name):
                result = subprocess.run(["bash", script], env=env, cwd=self.root, capture_output=True)
                self.assertEqual(result.returncode, 42, result.stderr)

    def test_tidk_does_not_touch_home_on_failure(self):
        sentinel = self.write("user/.local/share/tidk/tidk_database.csv", "original")
        db = self.root / "database.csv"
        stub = self.write("bin/tidk", """#!/bin/bash
set -eu
[[ $XDG_DATA_HOME == "$HOME/.local/share" ]]
db="$XDG_DATA_HOME/tidk/tidk_database.csv"
if [[ $1 == build ]]; then echo private > "$db"; else grep -qx private "$db" && exit 7; fi
""")
        stub.chmod(0o755)
        tmp = self.root / "temp"
        tmp.mkdir()
        env = dict(HOME=str(self.root/"user"), PATH=f"{self.root}/bin:/usr/bin:/bin", TMPDIR=str(tmp))
        for action, status in [("build", 0), ("find", 7)]:
            result = subprocess.run(["bash", SCRIPTS/"run_tidk.sh", action, db], env=env)
            self.assertEqual(result.returncode, status)
            self.assertEqual(sentinel.read_text(), "original")
            self.assertEqual(list(tmp.iterdir()), [])

    def test_shared_parent_is_removed_without_changing_other_attributes(self):
        source = self.write("source.gff3", "chr1\t.\texon\t1\t12\t.\t+\t.\tID=x;Parent=b,a,c;Note=shared;\n")
        output = self.root / "out.gff3"
        gff.write_filtered_gff3(source, output, {"a", "b"}, set())
        self.assertIn("ID=x;Parent=b,a;Note=shared;", output.read_text())

    def test_no_organelle_contigs(self):
        if not importlib.util.find_spec("pandas"):
            self.skipTest("pandas is required")
        table = self.write("depth.tsv", "#rname\tstartpos\tendpos\tmeandepth\nctg1\t1\t100\t10\n")
        names = self.write("names.txt", "")
        result = subprocess.run([sys.executable, SCRIPTS/"show_depth_per_contig.py",
                                 "--mapping_tsv", table, "--contig_names", names,
                                 "--outdir", self.root, "--prefix", "empty"], capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len((self.root/"empty_contig_info.tsv").read_text().splitlines()), 1)
        self.assertTrue((self.root/"empty_contig_depth.pdf").is_file())

    def test_sheet_rejects_duplicates_and_reserved_aliases(self):
        read = self.write("actual.fq", "data")
        other = self.write("other.fq", "data")
        alias = self.root/"alias.fq"
        alias.symlink_to(read)
        header = "type\tsample\tread1\tread2\n"
        row = f"rnaseq\ta\t{alias}\t{other}\n"
        sheet = self.write("samples.tsv", header + row)
        with self.assertRaisesRegex(ValueError, "used twice"):
            sample_inputs.resolve_samples(sheet, [read])
        sheet.write_text(header + row * 2)
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            sample_inputs.resolve_samples(sheet, [])

    def test_read_pairs_and_gff_bounds(self):
        r1 = self.write("a.fq", "@one/1\nNN\n+\n##\n")
        r2 = self.root/"b.fq.gz"
        r2.write_bytes(gzip.compress(b"@one/2\nNN\n+\n##\n"))
        preflight.check_reads(str(r1), str(r2))
        r2.write_bytes(gzip.compress(b"@two/2\nNN\n+\n##\n"))
        with self.assertRaisesRegex(ValueError, "different read IDs"):
            preflight.check_reads(str(r1), str(r2))
        r2.write_bytes(gzip.compress(b"@one/2\nNN\n+\n##\n")[:-4])
        with self.assertRaises(EOFError):
            preflight.check_reads(str(r1), str(r2))
        gff3 = self.write("genes.gff3", "01\t.\tgene\t1\t5\t.\t+\t.\tID=x\n")
        preflight.check_gff3(gff3, {"01": 5})
        for lengths in [{"1": 5}, {"01": 4}]:
            with self.assertRaisesRegex(ValueError, "invalid interval"):
                preflight.check_gff3(gff3, lengths)

    def test_haplotypes_keep_distinct_gene_ids_and_only_cross_hits(self):
        genome = self.write("input.fa", ">chr1\nNNNN\n")
        protein = self.write("p.fa", ">g1.t1\nMA\n")
        gff3 = self.write("input.gff3", "chr1\t.\tgene\t1\t4\t.\t+\t.\tID=g1\n"
                          "chr1\t.\tmRNA\t1\t4\t.\t+\t.\tID=g1.t1;Parent=g1\n")
        folders = [self.root/"hap1", self.root/"hap2"]
        for folder in folders:
            gene_synteny.prepare(genome, protein, gff3, folder)

        def stub_search(proteins, raw, threads):
            names = [name for name, _ in gene_synteny.fasta_records(proteins)]
            self.assertEqual(len(set(names)), 2)
            raw.write_text("".join(f"{a}\t{b}\t100\t2\t0\t0\t1\t2\t1\t2\t1e-12\t100\t2\t2\n"
                                   for a in names for b in names))
            (raw.parent / "search.json").write_text("{}")

        def stub_mcscan(command, cwd):
            rows = (cwd / "data.blast").read_text().splitlines()
            self.assertEqual(len(rows), 1)
            self.assertEqual(len({gene[:2] for gene in rows[0].split()[:2]}), 2)
            a, b = [line.split() for line in (cwd/"data.gff").read_text().splitlines()]
            (cwd/"data.collinearity").write_text(
                f"## Alignment 0: score=1 e_value=1e-12 N=1 {a[0]}&{b[0]} plus\n"
                f"0- 0: {a[1]} {b[1]} 1e-12\n")

        output = self.root / "out"
        with patch.object(hap, "search", stub_search), patch.object(gene_synteny, "run", stub_mcscan), \
             patch.object(gene_synteny.shutil, "which", return_value=__file__):
            hap.compare(folders, output, 1)
        self.assertIn("hap1:g1\thap2:g1", (output/"anchors.tsv").read_text())
        self.assertIn("chr1\tchr1\t1", (output/"sequence_pairs.tsv").read_text())

    def test_unwrapped_fasta_preserves_n_runs_across_chunks(self):
        fasta = self.write("unwrapped.fa", ">001\n" + "A" * (1024 * 1024 - 1) + "NnA\n")
        stats = assembly_qc.fasta_stats(fasta)
        self.assertEqual(stats["n_runs"], 1)
        self.assertEqual(stats["total_bp"], 1024 * 1024 + 2)

    def test_metrics_count_distinct_buscos_and_reset_deltas(self):
        fasta = self.write("a.fa", ">a\nNNN\nNAC\n>b\nAn\n")
        self.assertEqual(assembly_qc.fasta_stats(fasta),
                         dict(total_bp=8, n50_bp=6, sequences=2, n_runs=2, n_pct=62.5))
        table = self.write("busco/run_test/full_table.tsv",
                           "# comment\n1\tComplete\n2\tDuplicated\n2\tDuplicated\n3\tMissing\n")
        sources = dict(fasta=fasta, busco=table.parent.parent,
                       qv=self.write("a.qv", "a\t1\t50\t39.8\t0.01\n"),
                       completeness=self.write("a.stats", "a\tall\t90\t100\t90\n"),
                       tidk=self.write("t.tsv", "id\twindow\tforward_repeat_number\treverse_repeat_number\n"
                                       "a\t10\t0\t5\na\t30\t5\t0\na\t20\t0\t0\nb\t8\t1\t0\n"))
        summary, matrix = self.root/"summary.tsv", self.root/"matrix.tsv"
        assembly_qc.summarize([("hap1", "hifiasm", sources),
                               ("hap1", "longstitch", dict(fasta=self.write("b.fa", ">b\nNN\n"))),
                               ("hap2", "hifiasm", sources)], summary, matrix)
        with summary.open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(rows[0]["busco_D"], "1")
        self.assertEqual(rows[0]["tidk_both_ends"], "1")
        self.assertEqual(rows[0]["tidk_evaluated"], "1")
        self.assertEqual(rows[0]["qv"], "39.8")
        self.assertEqual(rows[0]["completeness_pct"], "90.0")
        self.assertEqual(rows[1]["delta_total_bp"], "-6")
        self.assertEqual(rows[1]["qv"], "NA")
        self.assertEqual(rows[2]["delta_total_bp"], "NA")
        self.assertIn("2\tD\tD\n", matrix.read_text())


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "Snakemake required")
class Workflow(Workspace):
    def setUp(self):
        super().setUp()
        self.conf = yaml.safe_load((ROOT/"tests/workdir/config/config.yml").read_text())
        self.write("raw_data/test.hifi_reads.bam", "data")
        self.write("raw_data/test.hifi_reads.bam.pbi", "index")
        self.write("raw_data/test_1.fq", "@test/1\nNN\n+\n##\n")
        self.write("raw_data/test_2.fq", "@test/2\nNN\n+\n##\n")

    def run_target(self, target, dry=True, success=True, extra=()):
        serialized = yaml.safe_dump(self.conf)
        config = self.root/"config/config.yml"
        if not config.exists() or config.read_text() != serialized:
            self.write("config/config.yml", serialized)
        cmd = [sys.executable, "-m", "snakemake", "--cores", "1", "-s", str(ROOT/"workflow/Snakefile"),
               "-p", *(["-n"] if dry else []), *extra, "--", target]
        run = subprocess.run(cmd, cwd=self.root, text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, timeout=60)
        self.assertEqual(run.returncode == 0, success, run.stdout[-3000:])
        return run.stdout

    def test_no_implicit_reuse_or_hic_leakage(self):
        for i in (1, 2):
            self.conf[f"hic_reads_r{i}"] = [f"raw_data/hic_{i}.fq"]
            self.write(f"raw_data/hic_{i}.fq", "read")
            self.write(f"results/rnaseq_reads/fastp/old_{i}.fastq", "old")
        self.write("results/hifi_reads/fastplong/old_hifi_reads_curated.fastq.gz", "old")
        dry = self.run_target("all")
        self.assertIn("rule merge_hic_reads_r1:", dry)
        self.assertIn("fastp/test_1.fastq", dry)
        self.assertNotIn("fastp/hic_", dry)
        self.assertNotIn("fastp/old_", dry)
        self.assertNotIn("fastplong/old_", dry)
        self.assertNotIn("~/.local/share", dry)
        self.assertIn('mktemp -d "$outdir/.hifiasm.', dry)
        self.assertIn("results/fcs/tidk/primary/Testus_example_tidk_find.svg", dry)

    def test_explicit_intermediates_are_used_by_both_annotation_paths(self):
        for f in ("previous_1.fastq", "previous_2.fastq", "reads.fastq.gz"):
            self.write(f"stored/{f}", "cached")
        self.write("samples.tsv", "type\tsample\tread1\tread2\n"
                   "hifi_curated\told\tstored/reads.fastq.gz\t\n"
                   "rnaseq_curated\tprevious\tstored/previous_1.fastq\tstored/previous_2.fastq\n")
        self.conf["sample_sheet"] = "samples.tsv"
        dry = self.run_target("all")
        self.assertNotIn("rule bam2fastq:", dry)
        self.assertNotIn("rule fastp_rnaseq_sample:", dry)
        self.assertIn("--rnaseq-r1 stored/previous_1.fastq", dry)
        self.assertIn("previous.rnaseq_to_nuclear_organelle.bam", dry)
        self.assertIn("stored/reads.fastq.gz", dry)
        self.assertNotIn("test.hifi_reads.bam", dry)

    def test_reference_and_curated_paths(self):
        ref = "resources/plastid_reference/feature.gbk"
        self.write(ref, "genbank")
        self.write("curated/cp.gbk", "genbank")
        self.conf.update(oatk_organelle=["chloroplast"], curated_annotations={"chloroplast":"curated/cp.gbk"})
        dry = self.run_target("organelle_annotation_all")
        for name in ("annotate_chloroplast_with_pga_v2", "curate_organelle_rna_editing_sites",
                     "qc_reference_cds_after_editing", "qc_organelle_feature_inventory"):
            self.assertIn(ref, dry.split(f"rule {name}:\n    input: ")[1].splitlines()[0])
        for name in ("qc_reference_cds_after_editing", "validate_organelle_annotation",
                     "plot_organelle_with_gbdraw", "plot_organelle_with_pycirclize",
                     "qc_organelle_feature_inventory", "format_organelle_with_annotation_for_submission"):
            self.assertIn("curated/cp.gbk", dry.split(f"rule {name}:\n    input: ")[1].splitlines()[0])
        self.conf["curated_annotations"]["chloroplast"] = "results/automatic.gbk"
        self.assertIn("outside results/", self.run_target("all", success=False))

    def test_external_preflight_and_plot_only_change(self):
        self.write("raw_data/genome.fa", ">01\nNNNN\n")
        self.conf["external_assembly"] = "raw_data/genome.fa"
        self.run_target("preflight", dry=False)
        self.assertFalse((self.root/"results/provenance/citations.md").exists())
        tsv = (self.root/"results/provenance/input_files.tsv").read_text()
        self.assertIn("raw_data/test_1.fq", tsv)
        self.assertNotIn("test.hifi_reads", tsv)
        self.run_target("qc_summary", dry=False)
        report = self.root/"results/provenance/citations.md"
        original = report.read_text()
        self.assertIn("`qc_summary`", original)
        self.assertNotIn("| hifiasm |", original)
        self.conf["circos_plot_tracks"][0]["color"] = "#112233"
        self.assertIn("Nothing to be done", self.run_target("qc_summary"))
        self.write("raw_data/test_2.fq", "@different/2\nNN\n+\n##\n")
        self.assertIn("different read IDs", self.run_target("preflight", dry=False, success=False))
        self.assertEqual(report.read_text(), original)

    def test_legacy_name_and_invalid_release_name(self):
        self.conf["assembly_name"] = self.conf.pop("organism_name")
        self.assertIn("rule hifiasm:", self.run_target("assembly_all"))
        self.conf["assembly_name"] = "sample01"
        self.assertIn("genus and species", self.run_target("gene_prediction_all", success=False))

    def test_external_release_with_real_filter_and_checksums(self):
        self.conf["external_assembly"] = "raw_data/genome.fa"
        name = "Testus_example"
        self.write("raw_data/genome.fa", ">chr1\nNNNNNN\n")
        self.write(f"results/repeatmasker/primary/{name}.fa.masked", ">chr1\nNNNNNN\n")
        self.write(f"results/braker4/primary/{name}/braker.gff3",
                   "chr1\t.\tgene\t1\t6\t.\t+\t.\tID=g1\n"
                   "chr1\t.\tmRNA\t1\t6\t.\t+\t.\tID=g1.t1;Parent=g1\n"
                   "chr1\t.\tmRNA\t1\t3\t.\t+\t.\tID=g1.t2;Parent=g1\n"
                   "chr1\t.\texon\t1\t3\t.\t+\t.\tID=x;Parent=g1.t1,g1.t2\n")
        for sequence in ["aa", "transcript", "cds"]:
            self.write(f"results/isoforms/primary/{name}_{sequence}.fa", ">g1.t1\nNNNNNN\n>g1.t2\nNNN\n")
            self.write(f"results/longest_cds/primary/{name}_{sequence}.fa", ">g1.t1\nNNNNNN\n")
        self.run_target("release_all", dry=False, extra=("--allowed-rules", "stage_external_assembly",
                        "filter_longest_cds_gff3", "format_for_submission", "qc_summary", "release_all"))
        base = self.root/"results/release/v0.0.0"
        files = list((base/"nuclear/primary").glob("*"))
        self.assertEqual(len(files), 11)
        mapping = next(base.rglob("*gene_ids.tsv")).read_text()
        self.assertIn("g1.t2\tTesex_000001.t2\t0", mapping)
        for suffix in ["aa.fa", "transcript.fa", "gff3"]:
            with gzip.open(next(base.rglob(f"*representative.{suffix}.gz")), "rt") as fp:
                text = fp.read()
            self.assertIn("Tesex_000001.t1", text)
            self.assertNotIn(".t2", text)
        checksums = (base/"SHA256SUMS").read_text().splitlines()
        self.assertEqual(len(checksums), 14)
        reports = self.root/"results/provenance"
        for filename in ("CITATIONS.md", "software_versions.tsv"):
            self.assertEqual((base/filename).read_bytes(), (reports/filename.lower()).read_bytes())
        citations = (base/"CITATIONS.md").read_text()
        self.assertIn("| Snakemake |", citations)
        self.assertNotIn("| hifiasm |", citations)
        self.assertNotIn("| BRAKER4 |", citations)
        for row in checksums:
            checksum, filename = row.split("  ")
            self.assertEqual(checksum, hashlib.sha256((base/filename).read_bytes()).hexdigest())


    def test_cross_comparison_is_opt_in(self):
        self.conf["selected_assemblies"] = ["hap2", "hap1"]
        self.assertNotIn("rule haplotype_synteny:", self.run_target("all"))
        dry = self.run_target("haplotype_comparison")
        self.assertIn("rule haplotype_synteny:", dry)
        self.assertIn("rule haplotype_alignments:", dry)
        self.assertNotIn("rule plot_gene_synteny:", dry)
        self.assertNotIn("rule diamond_gene_synteny:", dry)

    def test_hifiasm_starts_with_an_isolated_prefix(self):
        folder = "results/hifiasm/hifiasm/Testus_example.asm"
        cache = self.write(folder + ".ec.bin", "old")
        self.write("results/hifi_reads/merged/Testus_example_hifi_reads_curated.fastq.gz", "reads")
        stub = self.write("bin/hifiasm", """#!/bin/bash
set -eu
[[ $1 == -o ]]
[[ ! -e "$2.ec.bin" ]]
echo new > "$2.ec.bin"
for part in p_ctg hap1.p_ctg hap2.p_ctg; do echo gfa > "$2.bp.$part.gfa"; done
""")
        stub.chmod(0o755)
        with patch.dict(os.environ, {"PATH": f"{self.root}/bin:" + os.environ["PATH"]}):
            self.run_target(folder + ".bp.p_ctg.gfa", dry=False, extra=("--allowed-rules", "hifiasm"))
        self.assertEqual(cache.read_text(), "old")
        self.assertEqual((self.root/(folder + ".bp.hap1.p_ctg.gfa")).read_text(), "gfa\n")
        self.assertEqual(list(cache.parent.glob(".hifiasm.*")), [])
