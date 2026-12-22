"""Installed command-line entry point for PGGT."""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path


def workflow_root() -> Path:
    return Path(__file__).resolve().parent / "workflow"


def execute(script: Path) -> None:
    if not script.is_file():
        raise SystemExit(f"ERROR: packaged PGGT workflow is missing: {script}")

    bash = shutil.which("bash")
    if bash is None:
        raise SystemExit("ERROR: bash is required to run PGGT")

    environment = os.environ.copy()
    environment.setdefault("PYTHON", sys.executable)
    environment.setdefault(
        "PGGT_CACHE_DIR",
        str(Path.home() / ".cache" / "pggt"),
    )
    os.execve(
        bash,
        [bash, str(script), *sys.argv[1:]],
        environment,
    )


def main() -> None:
    execute(workflow_root() / "run_PGGT.sh")


def module5_main() -> None:
    execute(
        workflow_root()
        / "modules"
        / "allele_cnv_pav"
        / "run_allele_cnv_pav_module.sh"
    )


def module6_main() -> None:
    execute(
        workflow_root()
        / "modules"
        / "coding_gene_gff"
        / "run_coding_gene_gff_module.sh"
    )


def sv_main() -> None:
    execute(
        workflow_root()
        / "modules"
        / "component_sv"
        / "run_component_sv_module.sh"
    )


def gene_search_main() -> None:
    execute(
        workflow_root()
        / "modules"
        / "component_sv"
        / "run_gene_search_module.sh"
    )
