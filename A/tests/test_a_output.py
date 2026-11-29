"""Exercise both verifier CLIs in a disposable copy, including under Python -O."""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


PAPER_DIR = Path(__file__).resolve().parents[1]
SCRIPT_NAMES = ("exact_cochains", "root_subsystems")


def snapshot(path):
    data = path.read_bytes()
    info = path.stat()
    return data, info.st_ino, info.st_mtime_ns, info.st_ctime_ns


class OutputTests(unittest.TestCase):
    def test_exclusive_output(self):
        scratch = Path(tempfile.mkdtemp(prefix="verifier output tests "))
        paper = scratch / "A"
        for name in ("scripts", "verification"):
            shutil.copytree(PAPER_DIR / name, paper / name)

        reference_dir = paper / "verification" / "ym2176"
        references = [reference_dir / f"{name}.json" for name in SCRIPT_NAMES]
        symlink = scratch / "symlink.json"
        symlink.symlink_to(references[0])
        hardlink = scratch / "hardlink.json"
        os.link(references[1], hardlink)
        directory_alias = scratch / "reference directory"
        directory_alias.symlink_to(reference_dir, target_is_directory=True)
        missing = scratch / "missing.json"
        dangling = scratch / "dangling.json"
        dangling.symlink_to(missing)
        existing = scratch / "existing.json"
        existing.write_bytes(b"preserve existing output\n")
        before = {path: snapshot(path) for path in (*references, existing)}

        for name, reference in zip(SCRIPT_NAMES, references):
            command = [sys.executable, "-B", "-O", str(paper / "scripts" / "ym2176" / f"{name}.py")]
            with self.subTest(verifier=name, output="read-only"):
                result = subprocess.run(command, cwd=paper, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("PASS", result.stdout)
            for target in (
                *references,
                reference_dir / "new_in_ref_dir.json",
                directory_alias / "new_via_alias.json",
                symlink,
                hardlink,
                directory_alias / reference.name,
                dangling,
                existing,
            ):
                with self.subTest(verifier=name, target=target):
                    result = subprocess.run(
                        [*command, "--out", os.path.relpath(target, paper)],
                        cwd=paper,
                        capture_output=True,
                        text=True,
                    )
                    self.assertEqual(result.returncode, 1, (result.stdout, result.stderr))
                    self.assertTrue(
                        ("output already exists" in result.stderr)
                        or ("immutable reference directory" in result.stderr),
                        result.stderr,
                    )
                    self.assertNotIn("PASS", result.stdout)
                    self.assertEqual({path: snapshot(path) for path in before}, before)
                    self.assertFalse(missing.exists())
                    self.assertFalse((reference_dir / "new_in_ref_dir.json").exists())
                    self.assertFalse((reference_dir / "new_via_alias.json").exists())

            with self.subTest(verifier=name, output="fresh"):
                fresh = scratch / "new directory" / reference.name
                result = subprocess.run(
                    [*command, "--out", str(fresh)], cwd=paper, capture_output=True, text=True
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(fresh.read_bytes(), before[reference][0])

            with self.subTest(verifier=name, output="concurrent"):
                target = scratch / "concurrent" / reference.name
                racers = [
                    subprocess.Popen(
                        [*command, "--out", str(target)], cwd=paper,
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                    )
                    for _ in range(2)
                ]
                outcomes = [process.communicate(timeout=30) for process in racers]
                self.assertEqual(sorted(process.returncode for process in racers), [0, 1], outcomes)
                _, rejected_stderr = outcomes[[process.returncode for process in racers].index(1)]
                self.assertIn("output already exists", rejected_stderr)
                self.assertEqual(target.read_bytes(), before[reference][0])
                self.assertEqual({path: snapshot(path) for path in before}, before)


if __name__ == "__main__":
    unittest.main(verbosity=2)
