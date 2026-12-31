"""Render the repository guide and per-target reports from the same tool registry."""
from collections import defaultdict
from configparser import ConfigParser
from functools import lru_cache
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


WORKFLOW = Path(__file__).resolve().parents[1]
CATALOG = WORKFLOW / "resources/citations.yml"


@lru_cache
def read_yaml(path):
    # Only the controller needs PyYAML. The release job consumes a plain plan.
    import yaml
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def registry():
    return read_yaml(CATALOG)


def select_tools(rules, varus=False, *, jobs=()):
    """Keep each tool once, including dependencies reused across samples."""
    for section, tools in registry().items():
        for name, entry in tools.items():
            if name in {"pyVARUS", "SRA"} and not varus:
                continue
            matched = rules.intersection(entry["rules"])
            # A single job can use this tool even if other assemblies skip it.
            optional = entry.get("optional_rules")
            if optional:
                for job in jobs:
                    param = optional.get(job.rule.name)
                    if param and getattr(job.params, param, None):
                        matched.add(job.rule.name)
            if matched:
                yield section, name, entry, sorted(matched)


def reference_links(entry, release=None):
    """Show all releases in the guide and only matching papers in run reports."""
    refs = {}
    for major, citations in entry.get("release_refs", {}).items():
        if release is None or major == release:
            refs.update(citations)
    refs.update(entry["refs"])
    return [link(label, ref) for label, ref in refs.items()]


def link(label, reference):
    url = f"https://doi.org/{reference}" if reference.startswith("10.") else reference
    return f"[{label}]({url})"


def markdown(selected, *, guide=False, targets=(), releases=None):
    lines = ["# Tool citations" if guide else "# Citation checklist", ""]
    if guide:
        lines += [
            "For your run, see `results/provenance/citations.md` or `CITATIONS.md` in the release directory.",
            "Please cite the tools and data you used, including external sources.",
            "",
        ]
    else:
        lines += [
            "**Targets**  " + ", ".join(f"`{t}`" for t in sorted(targets))
            + " · [Software versions](software_versions.tsv)", "",
            "Suggestions include reused results. Check logs for optional tools and installed versions. "
            "Please cite external data separately.",
            "",
        ]
    last_section = None
    for section, name, entry, _ in selected:
        if section != last_section:
            if last_section:
                lines.append("")
            lines += [f"## {section}", "",
                      "| Tool or resource | Use | References |",
                      "| --- | --- | --- |"]
            last_section = section
        links = reference_links(entry, None if guide else (releases or {}).get(name, ""))
        lines.append(f"| {name} | {entry['use']} | {'<br>'.join(links)} |")
    return "\n".join(lines) + "\n"


def guide():
    entries = [(section, name, entry, []) for section, tools in registry().items()
               for name, entry in tools.items()]
    return markdown(entries, guide=True)


@lru_cache
def pins(filename):
    """Read direct pins from the environment declared by the matching rule."""
    data = read_yaml(WORKFLOW / "envs" / filename)
    packages = {}
    for dep in data.get("dependencies", []):
        if isinstance(dep, str) and "=" in dep:
            name, value = dep.split("::")[-1].split("=", 1)
            packages["matplotlib" if name == "matplotlib-base" else name] = value
    return packages


@lru_cache
def image_versions():
    return read_yaml(WORKFLOW / "resources/container_versions.yml")


def conda_packages(paths):
    """Conda names its installed records <package>-<version>-<build>.json."""
    packages = {}
    for path in paths:
        parts = Path(path).stem.rsplit("-", 2)
        if len(parts) == 3:
            name, version, _ = parts
            packages[name] = version
    if "matplotlib-base" in packages:
        packages["matplotlib"] = packages["matplotlib-base"]
    return packages


@lru_cache
def container_packages(image):
    """Inspect an already deployed pipeline image once, without pulling images."""
    engine = shutil.which("apptainer") or shutil.which("singularity")
    if not engine:
        return {}
    try:
        listing = subprocess.run(
            [engine, "exec", "--cleanenv", image, "sh", "-c",
             r'printf "%s\n" /conda-envs/*/conda-meta/*.json'],
            capture_output=True, text=True, check=True, timeout=30,
        )
    except (OSError, subprocess.SubprocessError):
        return {}
    paths = defaultdict(list)
    for path in listing.stdout.splitlines():
        if path.startswith("/conda-envs/") and path.endswith(".json"):
            paths[str(Path(path).parent.parent)].append(path)
    return {prefix: conda_packages(files) for prefix, files in paths.items()}


def version_plan(workflow, selected, jobs, records):
    """Defer inspecting installed files until the environments have been deployed."""
    deployed = not getattr(workflow, "dryrun", False) and any(
        str(method) == "conda" for method in workflow.deployment_settings.deployment_method
    )
    prefixes = {}
    rows = []
    for _, name, entry, matched in selected:
        package = entry.get("package", name.lower())
        for rule in matched:
            record = records.get((name, rule), records.get(name))
            job = jobs.get(rule)
            filename = None
            if not record and job and job.rule.conda_env:
                path = Path(str(job.rule.conda_env))
                if path.is_absolute():
                    path = path.resolve()
                root = WORKFLOW / "envs"
                filename = str(path.relative_to(root)) if path.is_relative_to(root) else path.name
                if package in pins(filename):
                    record = pins(filename)[package], f"pin in workflow/envs/{filename}"
                if deployed and filename not in prefixes:
                    env = job.conda_env
                    if env is not None:
                        image = str(job.container_img_path) if env.is_containerized else None
                        prefixes[filename] = str(env.address), image
            value, source = record or ("unknown", "verify in tool logs")
            rows.append((name, rule, filename, package, value, source))
    return rows, prefixes


def render_reports(markdown_text, rows, prefixes, *, in_release=False):
    """The release job can read /conda-envs directly inside the pipeline image."""
    installed = {}
    for filename, (prefix, image) in prefixes.items():
        if image and not in_release:
            if Path(image).is_file():
                installed[filename] = container_packages(image).get(prefix, {})
        else:
            installed[filename] = conda_packages((Path(prefix) / "conda-meta").glob("*.json"))

    grouped = {}
    for name, rule, filename, package, value, source in rows:
        if package in installed.get(filename, {}):
            value, source = installed[filename][package], f"conda-meta for {filename}"
        key = name, " ".join(str(value or "unknown").split())
        sources, rules = grouped.setdefault(key, (set(), set()))
        sources.add(source)
        rules.add(rule)
    tsv = ["tool\tversion\tsource\trules"]
    for (name, value), (sources, rules) in grouped.items():
        label = "; ".join(sorted(sources))
        if len(sources) > 1 and all(s.startswith("pin in workflow/envs/") for s in sources):
            files = sorted(s.removeprefix("pin in workflow/envs/") for s in sources)
            label = f"pins in workflow/envs ({', '.join(files)})"
        tsv.append("\t".join((name, value, label, ",".join(sorted(rules)))))
    return markdown_text, "\n".join(tsv) + "\n"


def report_plan(workflow, config, sources):
    """Use the selected DAG. Scanning results/ would include unrelated earlier runs."""
    from snakemake import __version__ as snakemake_version

    jobs = {job.rule.name: job for job in workflow.dag.jobs}
    rules = set(jobs) | {"workflow"}
    varus = config.get("braker4_rnaseq_source") == "varus"
    selected = list(select_tools(rules, varus, jobs=workflow.dag.jobs))
    targets = {job.rule.name for job in workflow.dag.targetjobs}
    records = {
        "Snakemake": (snakemake_version, "running controller"),
        "Dfam": (config.get("dfam_version"), "configured release"),
        "OatkDB": (sources.get("OATKDB_VERSION"), "profile release"),
        "OMA": (sources.get("oma_release", config.get("oma_release")), "OMA LUCA release"),
        "SRA": ("unversioned", "run accessions in varus_runlist.tsv"),
        "BRAKER4": (sources.get("BRAKER4_VERSION"), "source tag"),
        "PMGA": (sources.get("PMGA_FIGSHARE_VERSION"), "Figshare revision"),
        "PGA v2": (sources.get("PGA_V2_COMMIT"), "PlastidHub commit"),
        "BUSCO lineage": (config.get("busco_lineage_dataset"), "configured dataset"),
    }
    if "braker4" in rules:
        records["OrthoDB"] = (config.get("orthodb_version"), "configured protein release")
        template = ConfigParser(interpolation=None)
        template.read(WORKFLOW / "config/braker4.ini")
        braker_image = template.get("containers", "braker3_image", fallback="")
        for name, version in image_versions().get(braker_image, {}).items():
            records[name, "braker4"] = (version, braker_image)
        if varus:
            image = template.get("containers", "varus_image", fallback="")
            tag = image.rsplit("/", 1)[-1].partition(":")[2]
            records["pyVARUS"] = (tag, "container tag in workflow/config/braker4.ini")
    if "fcs_pull_image" in jobs:
        for path in jobs["fcs_pull_image"].output:
            name, _, tag = Path(path).stem.rpartition("_")
            if name in {"fcs_adaptor", "fcs_gx"}:
                tool = "FCS-adaptor" if name == "fcs_adaptor" else "FCS-GX"
                records[tool] = (tag, "FCS image release")
    te_image = sources.get("TE_TOOLS_IMAGE")
    for name, version in image_versions().get(te_image, {}).items():
        records[name] = (version, te_image)
    # The BRAKER protein release and BUSCO lineage can differ.
    lineage = re.search(r"(?:^|_)odb(\d+)\b", str(config.get("busco_lineage_dataset", "")))
    releases = {
        "OrthoDB": str(config.get("orthodb_version", "")).lstrip("v").split(".")[0],
        "BUSCO lineage": lineage[1] if lineage else "",
    }
    rows, prefixes = version_plan(workflow, selected, jobs, records)
    return markdown(selected, targets=targets, releases=releases), rows, prefixes


def reports(workflow, config, sources):
    return render_reports(*report_plan(workflow, config, sources))


def write_provenance(content, directory=Path("results/provenance")):
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=directory) as tmp:
        for name, text in zip(("citations.md", "software_versions.tsv"), content, strict=True):
            path = Path(tmp) / name
            path.write_text(text, encoding="utf-8")
            path.replace(directory / name)


if __name__ == "__main__":
    print(guide(), end="")
