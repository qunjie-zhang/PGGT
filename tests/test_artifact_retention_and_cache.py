#!/usr/bin/env python3
"""Regression tests for PGGT artifact retention and shared caches."""

from __future__ import annotations

import os
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "src" / "pggt" / "workflow"
ARTIFACT_LIB = WORKFLOW / "lib" / "artifacts.sh"
MINIPROT_CACHE_LIB = WORKFLOW / "lib" / "miniprot_cache.sh"
GRAPH_RUNNER = (
    WORKFLOW / "modules" / "graph" / "run_graph_mapping_allgenome_noref.sh"
)


class ArtifactRetentionTests(unittest.TestCase):
    def test_only_selected_artifacts_are_published(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            work_root = root / "work"
            work = work_root / "module_01.test"
            retained = work / ".retained"
            final = root / "final"
            work.mkdir(parents=True)
            (work / "result.tsv").write_text("result\n")
            (work / "large.scratch").write_text("scratch\n")
            result = subprocess.run(
                [
                    "bash",
                    "-c",
                    'set -e; source "$1"; mkdir -p "$4"; '
                    'publish_required_artifact "$3" "$4" result.tsv; '
                    'write_artifact_manifest "$4"; mv "$4" "$5"; '
                    'cleanup_scratch_dir "$2" "$3"',
                    "_",
                    str(ARTIFACT_LIB),
                    str(work_root),
                    str(work),
                    str(retained),
                    str(final),
                ],
                check=False,
                capture_output=True,
                text=True,
            )
            self.assertEqual(
                result.returncode,
                0,
                msg=f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}",
            )
            self.assertTrue((final / "result.tsv").is_file())
            self.assertTrue((final / "artifact_manifest.tsv").is_file())
            self.assertEqual(
                (final / "artifact_manifest.tsv").read_text().splitlines(),
                ["relative_path\tsize_bytes", "result.tsv\t7"],
            )
            self.assertFalse((final / "large.scratch").exists())
            self.assertFalse(work.exists())

    def test_graph_runner_no_longer_creates_all_len_s(self):
        source = GRAPH_RUNNER.read_text(encoding="utf-8")
        self.assertNotIn("${PREFIX}.len.s", source)
        self.assertNotIn("1.count-seq-len.py", source)


class MiniprotCacheTests(unittest.TestCase):
    def test_index_is_reused_and_input_change_gets_new_cache_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fake = root / "miniprot"
            counter = root / "build.count"
            genome = root / "genome.fa"
            cache = root / "cache"
            genome.write_text(">chr1\nACGT\n")
            fake.write_text(
                "#!/usr/bin/env bash\n"
                "set -e\n"
                "if [[ ${1:-} == --version ]]; then echo 'fake-miniprot 1.0'; exit 0; fi\n"
                "out=''\n"
                "while [[ $# -gt 0 ]]; do\n"
                "  case $1 in -d) out=$2; shift 2;; *) shift;; esac\n"
                "done\n"
                "printf 'index\\n' > \"$out\"\n"
                "printf 'build\\n' >> \"$COUNTER\"\n"
            )
            fake.chmod(0o755)
            environment = dict(os.environ)
            environment["COUNTER"] = str(counter)

            command = [
                "bash",
                "-c",
                'set -e; source "$1"; '
                'first=$(ensure_miniprot_index "$2" "$3" 2 "$4"); '
                'second=$(ensure_miniprot_index "$2" "$3" 2 "$4"); '
                '[[ "$first" == "$second" && -s "$first" ]] || exit 9; '
                'printf "%s\\n" "$first"',
                "_",
                str(MINIPROT_CACHE_LIB),
                str(fake),
                str(genome),
                str(cache),
            ]
            first_run = subprocess.run(
                command,
                check=False,
                capture_output=True,
                text=True,
                env=environment,
            )
            self.assertEqual(
                first_run.returncode,
                0,
                msg=f"stdout:\n{first_run.stdout}\nstderr:\n{first_run.stderr}",
            )
            self.assertEqual(counter.read_text().splitlines(), ["build"])

            genome.write_text(">chr1\nACGTACGT\n")
            changed_run = subprocess.run(
                [
                    "bash",
                    "-c",
                    'set -e; source "$1"; '
                    'ensure_miniprot_index "$2" "$3" 2 "$4"',
                    "_",
                    str(MINIPROT_CACHE_LIB),
                    str(fake),
                    str(genome),
                    str(cache),
                ],
                check=False,
                capture_output=True,
                text=True,
                env=environment,
            )
            self.assertEqual(changed_run.returncode, 0, msg=changed_run.stderr)
            self.assertEqual(counter.read_text().splitlines(), ["build", "build"])


if __name__ == "__main__":
    unittest.main()
