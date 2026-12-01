"""The Nextflow configuration agrees with the modules and the parameter schema."""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAX_HOURS = 72

SHOWN_PARAMETERS = {
    "input",
    "outdir",
    "assembly",
    "fasta",
    "gtf",
    "known_pacs",
    "chromosome_aliases",
    "layout",
    "strandedness",
    "library_profile",
    "endpoint_model",
    "evidence_source",
    "min_mapq",
    "excluded_contigs",
    "insufficient_replicates_policy",
    "pas_motif_catalog",
    "model_covariates",
    "min_gene_total",
    "gene_fdr",
    "site_fdr",
    "min_abs_delta_pau",
    "apa_pattern_min_change",
    "dm_bootstrap_replicates",
    "save_prepared_reference",
    "save_prepared_alignments",
    "save_intermediates",
    "statistics_cpus",
    "statistics_bootstrap_cpus",
    "statistics_bootstrap_batch_size",
    "statistics_bootstrap_max_forks",
    "slurm_account",
    "slurm_partition",
    "slurm_qos",
    "scratch",
    "bind_paths",
    "container",
}


def label_blocks(config_text: str) -> dict[str, str]:
    """The body of each ``withLabel: name { ... }`` block (no nested braces)."""
    return dict(re.findall(r"withLabel:\s*(\w+)\s*\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}", config_text))


def test_every_module_label_is_configured_and_every_label_is_used() -> None:
    used = {
        match
        for path in (ROOT / "modules" / "local").glob("*.nf")
        for match in re.findall(r"label '(\w+)'", path.read_text())
    }
    configured = set(label_blocks((ROOT / "conf" / "base.config").read_text()))
    assert used == configured


def test_memory_and_time_scale_with_the_attempt_within_the_ceiling() -> None:
    config = (ROOT / "conf" / "base.config").read_text()
    attempts = int(re.search(r"maxRetries\s*=\s*(\d+)", config).group(1)) + 1
    for label, body in label_blocks(config).items():
        assert re.search(r"memory\s*=\s*\{[^}]*\*\s*task\.attempt\s*\}", body), label
        time = re.search(r"time\s*=\s*\{\s*(\d+)\.h\s*\*\s*task\.attempt\s*\}", body)
        assert time, f"{label}: time must be {{ N.h * task.attempt }}"
        assert int(time.group(1)) * attempts <= MAX_HOURS, label


def test_nextflow_config_defaults_match_the_schema() -> None:
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    expected = {
        key: specification.get("default")
        for group in schema["definitions"].values()
        for key, specification in group["properties"].items()
    }
    config = (ROOT / "nextflow.config").read_text()
    block = re.search(r"^params \{\n(.*?)^\}", config, re.MULTILINE | re.DOTALL).group(1)
    observed = {}
    for key, value in re.findall(r"^\s+(\w+)\s*=\s*(.+?)\s*$", block, re.MULTILINE):
        # The container default is relative to the pipeline directory.
        value = value.replace('"${projectDir}/', '"')
        observed[key] = json.loads(value.replace("'", '"'))
    observed.pop("help")
    observed.pop("show_hidden")
    assert observed == expected


def test_help_shows_the_common_parameters_and_hides_the_rest() -> None:
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    groups = schema["definitions"].values()
    properties = {key: spec for group in groups for key, spec in group["properties"].items()}
    required = {key for group in groups for key in group.get("required", [])}
    shown = {key for key, spec in properties.items() if not spec.get("hidden")}
    assert shown == SHOWN_PARAMETERS
    assert required <= shown
    for key, spec in properties.items():
        assert spec.get("hidden", True) is True, f"{key}: hidden must be true or absent"
        if spec.get("hidden"):
            assert "default" in spec, f"{key}: a hidden parameter needs a default"
