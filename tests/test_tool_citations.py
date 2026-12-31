"""Citation selection, release metadata and consistency with the public guide."""
import csv
from hashlib import md5, sha256
from pathlib import Path
import re
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
import tool_citations as citations


class ToolCitationsTest(unittest.TestCase):
    def test_registry_and_published_guide(self):
        self.assertEqual((ROOT / "CITATIONS.md").read_text(), citations.guide())
        rules = {"workflow"}
        for path in (ROOT / "workflow/rules").glob("*.smk"):
            rules.update(re.findall(r"^\s*rule (\w+):", path.read_text(), re.M))
        names = set()
        for tools in citations.registry().values():
            for name, entry in tools.items():
                with self.subTest(tool=name):
                    self.assertNotIn(name, names)
                    names.add(name)
                    self.assertTrue(entry["use"] and entry["rules"] and entry["refs"])
                    self.assertFalse(set(entry["rules"]) - rules)
                    self.assertFalse(set(entry.get("optional_rules", {})) - rules)
                    for refs in [entry["refs"], *entry.get("release_refs", {}).values()]:
                        for ref in refs.values():
                            self.assertRegex(ref, r"^(?:https://|10\.\d+/)\S+$")

    def report(self, rules, *, varus=False, deploy=False, orthodb="12", lineage="example_odb12",
               image="docker://dfam/tetools:2.00"):
        jobs = [SimpleNamespace(rule=SimpleNamespace(name=name, conda_env=env),
                                params=SimpleNamespace(**(params[0] if params else {})))
                for name, env, *params in rules]
        dag = SimpleNamespace(jobs=jobs, targetjobs=jobs[-1:])
        settings = SimpleNamespace(deployment_method=["apptainer"] if deploy else [])
        workflow = SimpleNamespace(dag=dag, deployment_settings=settings)
        config = dict(braker4_rnaseq_source="varus" if varus else "local",
                      orthodb_version=orthodb, busco_lineage_dataset=lineage,
                      dfam_version="4.0", oma_release="May2026", purge_dups_enabled=True,
                      longstitch_enabled=True)
        text, tsv = citations.reports(
            workflow, config, {"BRAKER4_VERSION": "v1.1.1", "TE_TOOLS_IMAGE": image,
                               "OATKDB_VERSION": "v20230921"}
        )
        rows = list(csv.DictReader(tsv.splitlines(), delimiter="\t"))
        listed = {line.split("|")[1].strip() for line in text.splitlines()
                  if line.startswith("| ") and "](" in line}
        self.assertEqual(listed, {row["tool"] for row in rows})
        self.assertEqual(len(rows), len({(r["tool"], r["version"]) for r in rows}))
        return text, rows

    def test_partial_assembly_does_not_inherit_enabled_later_stages(self):
        text, rows = self.report([("hifiasm", "../envs/hifiasm.yml")] * 2
                                 + [("assembly_all", None)], deploy=True)
        self.assertEqual({row["tool"] for row in rows}, {"hifiasm", "Snakemake"})
        self.assertNotIn("Apptainer", text)
        self.assertEqual(text.count("| hifiasm |"), 1)
        self.assertEqual(text.count("Cheng et al."), 3)
        self.assertIn("10.1038/s41592-020-01056-5", text)
        self.assertNotIn("## Methods draft", text)
        self.assertIn("pin in workflow/envs/hifiasm.yml", rows[0]["source"])
        self.assertEqual(rows[0]["version"], citations.pins("hifiasm.yml")["hifiasm"])

    def test_plots_from_external_annotations(self):
        text, rows = self.report([("stage_external_assembly", "seqkit.yml"),
                                  ("make_gene_bed", "bedtools.yml"),
                                  ("calculate_gene_coverage_per_window", "bedtools.yml"),
                                  ("circos_plot", "pycirclize.yml"), ("plots_all", None)])
        self.assertIn("| pyCirclize |", text)
        self.assertIn("| BEDTools |", text)
        for name in ("BRAKER4", "RepeatMasker", "hifiasm", "YaHS", "SeqKit", "Apptainer"):
            self.assertNotIn(f"| {name} |", text)
        self.assertNotIn("unknown", {r["version"] for r in rows})

    def test_conditional_tools_and_databases(self):
        local, rows = self.report([("braker4", "braker4.yml"), ("fastp_rnaseq_sample", "fastp.yml")])
        public, public_rows = self.report([("braker4", "braker4.yml")], varus=True)
        self.assertIn("braker_report.html", local)
        self.assertIn("| fastp |", local)
        self.assertNotIn("| pyVARUS |", local)
        self.assertIn("| pyVARUS |", public)
        tag = next(r["version"] for r in public_rows if r["tool"] == "pyVARUS")
        self.assertIn(f"pyVARUS/tree/{tag}#citation", public)
        self.assertNotIn("| SRA |", local)
        self.assertIn("| SRA |", public)
        for name in ("compleasm", "HMMER"):
            self.assertIn(f"| {name} |", local)
        self.assertNotIn("| fastp |", public)
        versions = {r["tool"]: r["version"] for r in rows}
        self.assertEqual(versions["OrthoDB"], "12")
        self.assertEqual(versions["BUSCO lineage"], "example_odb12")
        self.assertNotIn("BUSCO", versions)
        self.assertEqual(versions["BRAKER4"], "v1.1.1")

    def test_protein_and_lineage_releases_are_independent(self):
        jobs = [("braker4", "braker4.yml")]
        text, _ = self.report(jobs, orthodb="11", lineage="example_odb10")
        self.assertIn("10.1093/nar/gkac998", text)
        self.assertIn("10.1093/molbev/msab199", text)
        self.assertNotIn("gkae987", text)
        text, _ = self.report(jobs, orthodb="10", lineage="example_odb12.2")
        self.assertIn("gky1053", text)
        self.assertIn("gkae987", text)
        self.assertNotIn("msab199", text)
        text, _ = self.report(jobs, orthodb="99", lineage="custom")
        self.assertIn("OrthoDB releases", text)
        self.assertIn("BUSCO datasets", text)
        self.assertNotIn("gkae987", text)

    def test_busco_dependencies_by_mode(self):
        for mode in ("genome", "proteins"):
            text, _ = self.report([(f"busco_{mode}_mode", "busco.yml")], lineage="example_odb10")
            self.assertIn("| HMMER |", text)
            self.assertIn("gkae987", text)  # BUSCO 6
            self.assertIn("msab199", text)  # odb10 lineage
            self.assertEqual("| miniprot |" in text, mode == "genome")
            self.assertNotIn("| OrthoDB |", text)
            self.assertNotIn("| compleasm |", text)

    def test_optional_tools_are_selected_if_any_job_uses_them(self):
        for rule, flag, tool in (
            ("annotate_chloroplast_with_pga_v2", "fix_hifi_frameshifts_arg", "minimap2"),
            ("curate_organelle_rna_editing_sites", "reference_dir_arg", "Biopython"),
        ):
            disabled = (rule, None, {flag: ""})
            enabled = (rule, None, {flag: "--enabled"})
            text, _ = self.report([disabled])
            self.assertNotIn(f"| {tool} |", text)
            text, _ = self.report([enabled, disabled])
            self.assertEqual(text.count(f"| {tool} |"), 1)

    def test_supporting_rules(self):
        for rule, tool in (
            ("concatenate_organelle_genome", "SeqKit"),
            ("qc_organelle_feature_inventory", "Biopython"),
            ("format_organelle_with_annotation_for_submission", "Biopython"),
            ("plot_organelle_with_pycirclize", "Matplotlib"),
            ("oatk", "HMMER"),
            ("build_repeatmodeler_database", "RepeatModeler"),
        ):
            with self.subTest(rule=rule):
                text, _ = self.report([(rule, None)])
                self.assertIn(f"| {tool} |", text)

    def test_combine_envs_only_when_versions_match(self):
        _, rows = self.report([
            ("plot_organelle_with_pycirclize", "pycirclize.yml"),
            ("plot_organelle_with_gbdraw", "gbdraw.yml"),
            ("show_contig_lengths", "pybase.yml"),
            ("plot_gene_synteny", "gene_synteny.yml"),
            ("oatk", "oatk.yml"), ("braker4", "braker4.yml"),
            ("busco_genome_mode", "busco.yml"), ("meryl", "merqury.yml"),
        ])
        self.assertNotIn("unknown", {r["version"] for r in rows})
        for name, version in (("Biopython", "1.87"), ("Matplotlib", "3.10.6"), ("pandas", "2.2.3")):
            self.assertEqual([r["version"] for r in rows if r["tool"] == name], [version])
        bio = next(r for r in rows if r["tool"] == "Biopython")
        self.assertIn("pycirclize.yml", bio["source"])
        self.assertIn("gbdraw.yml", bio["source"])
        self.assertEqual(set(bio["rules"].split(",")),
                         {"plot_organelle_with_pycirclize", "plot_organelle_with_gbdraw"})
        self.assertEqual({r["version"]: r["rules"] for r in rows if r["tool"] == "HMMER"},
                         {"3.3.2": "braker4", "3.4": "busco_genome_mode,oatk"})

    def test_container_components_and_database_releases_are_independent(self):
        jobs = [("export_dfam_repeat_fasta", None), ("repeatmodeler", None),
                ("repeatmasker", None), ("omamer_search", "omamer.yml")]
        _, rows = self.report(jobs)
        versions = {r["tool"]: r["version"] for r in rows}
        self.assertEqual(versions["Dfam"], "4.0")
        self.assertEqual(versions["FamDB"], "3.0.0")
        self.assertEqual(versions["RepeatModeler"], "2.0.9")
        self.assertEqual(versions["RepeatMasker"], "4.2.4")
        self.assertEqual(versions["RMBlast"], "2.17.1+")
        self.assertEqual(versions["OMA"], "May2026")
        _, changed = self.report(jobs, image="docker://dfam/tetools:other")
        self.assertEqual(next(r["version"] for r in changed if r["tool"] == "FamDB"), "unknown")

    def test_installed_conda_versions_override_pins_and_do_not_cross_envs(self):
        with tempfile.TemporaryDirectory() as tmp:
            meta = Path(tmp) / "conda-meta"
            meta.mkdir()
            (meta / "matplotlib-base-3.10.8-py312_0.json").touch()
            env = SimpleNamespace(address=tmp, is_containerized=False)
            job = SimpleNamespace(rule=SimpleNamespace(name="plot_gene_synteny",
                                                       conda_env="gene_synteny.yml"), conda_env=env)
            workflow = SimpleNamespace(dag=SimpleNamespace(jobs=[job], targetjobs=[job]),
                                       deployment_settings=SimpleNamespace(deployment_method=["conda"]))
            _, versions = citations.reports(workflow, {}, {})
            self.assertIn("Matplotlib\t3.10.8\tconda-meta", versions)
            workflow.dryrun = True
            _, versions = citations.reports(workflow, {}, {})
            self.assertIn("Matplotlib\t3.10.6\tpin", versions)

    def test_container_inventory_reads_once_and_groups_by_prefix(self):
        listing = ("/conda-envs/a/conda-meta/matplotlib-base-3.10.6-py312_0.json\n"
                   "/conda-envs/b/conda-meta/matplotlib-base-3.11.0-py313_1.json\n")
        with patch.object(citations.shutil, "which", return_value="apptainer"), \
             patch.object(citations.subprocess, "run", return_value=SimpleNamespace(stdout=listing)) as run:
            self.addCleanup(citations.container_packages.cache_clear)
            for prefix, expected in (("a", "3.10.6"), ("b", "3.11.0")):
                packages = citations.container_packages("test.sif")
                self.assertEqual(packages[f"/conda-envs/{prefix}"]["matplotlib"], expected)
            run.assert_called_once()

    def test_release_reads_metadata_created_after_planning(self):
        with tempfile.TemporaryDirectory() as tmp:
            image = Path(tmp) / "image.sif"
            env = SimpleNamespace(address=tmp, is_containerized=True)
            job = SimpleNamespace(rule=SimpleNamespace(
                name="circos_plot", conda_env=ROOT / "workflow/envs/v0.11.7/pycirclize.yml"
            ), conda_env=env, container_img_path=image)
            workflow = SimpleNamespace(
                dag=SimpleNamespace(jobs=[job], targetjobs=[job]),
                deployment_settings=SimpleNamespace(deployment_method=["conda", "apptainer"]),
            )
            plan = citations.report_plan(workflow, {}, {})
            image.touch()
            meta = Path(tmp) / "conda-meta"
            meta.mkdir()
            for record in ("pandas-3.1.2-test.json", "matplotlib-base-3.11.0-test.json"):
                (meta / record).touch()
            direct = citations.render_reports(*plan, in_release=True)
            with patch.object(citations, "container_packages",
                              return_value={tmp: citations.conda_packages(meta.glob("*.json"))}):
                self.assertEqual(direct, citations.render_reports(*plan))
            self.assertIn("Matplotlib\t3.11.0\tconda-meta for v0.11.7/pycirclize.yml", direct[1])
            self.assertNotIn("unknown", direct[1])

    def test_dockerfile_prefixes_match_conda_specs(self):
        dockerfile = (ROOT / "Dockerfile").read_text()
        specs = re.findall(r"^COPY (workflow/envs/\S+) /conda-envs/(\w+)/environment.yaml$",
                           dockerfile, re.M)
        self.assertTrue(specs)
        referenced = set()
        for path in (ROOT / "workflow/rules").glob("*.smk"):
            referenced.update(re.findall(r'"\.\./(envs/[\w-]+\.yml)"', path.read_text()))
        self.assertEqual({f"workflow/{name}" for name in referenced}, {name for name, _ in specs})
        combined = sha256()
        for name, prefix in specs:
            data = (ROOT / name).read_bytes()
            self.assertEqual(md5(data, usedforsecurity=False).hexdigest(), prefix, name)
            combined.update(data)
        self.assertIn(f'conda_env_hash="{combined.hexdigest()}"', dockerfile)

    def test_organelle_and_hic_rules_are_independent(self):
        text, _ = self.report([("annotate_chloroplast_with_pga_v2", "pga_v2.yml")])
        self.assertIn("| PGA v2 |", text)
        self.assertNotIn("| PMGA |", text)
        self.assertNotIn("| YaHS |", text)
        text, _ = self.report([("yahs", "yahs.yml"), ("build_juicebox_hic", "juicebox.yml")])
        self.assertIn("| YaHS |", text)
        self.assertIn("| Juicer Tools |", text)
        self.assertNotIn("| PGA v2 |", text)


if __name__ == "__main__":
    unittest.main()
