#!/usr/bin/env python3
"""Tests for the installed PGGT command wrapper."""

from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from pggt import cli  # noqa: E402


class PackageCliTests(unittest.TestCase):
    def test_default_cache_is_in_user_home(self):
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp) / "workflow.sh"
            script.write_text("#!/usr/bin/env bash\n", encoding="ascii")
            with mock.patch.dict(os.environ, {}, clear=True), mock.patch.object(
                cli.Path, "home", return_value=Path("/home/tester")
            ), mock.patch.object(
                cli.shutil, "which", return_value="/bin/bash"
            ), mock.patch.object(
                cli.os, "execve"
            ) as execve:
                cli.execute(script)

        environment = execve.call_args.args[2]
        self.assertEqual(environment["PYTHON"], sys.executable)
        self.assertEqual(
            environment["PGGT_CACHE_DIR"],
            "/home/tester/.cache/pggt",
        )

    def test_packaged_workflow_entry_exists(self):
        self.assertTrue(cli.workflow_root().joinpath("run_PGGT.sh").is_file())
        self.assertTrue(
            cli.workflow_root()
            .joinpath(
                "modules", "coding_gene_gff", "run_coding_gene_gff_module.sh"
            )
            .is_file()
        )
        self.assertTrue(
            cli.workflow_root()
            .joinpath("modules", "component_sv", "run_gene_search_module.sh")
            .is_file()
        )


if __name__ == "__main__":
    unittest.main()
