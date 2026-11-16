"""Real Linux post-open disk failure regression for atomic VTK replacement."""

from __future__ import annotations

import resource
import signal
import subprocess
import sys
from typing import Final

from stl_particle_test_common import GeneratorIntegrationTest


OUTPUT_SIZE_LIMIT: Final = 128


def limit_child_output_size() -> None:
    """Make buffered VTK output fail only after the child opens its destination."""
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (OUTPUT_SIZE_LIMIT, OUTPUT_SIZE_LIMIT))


class ReviewOutputTest(GeneratorIntegrationTest):
    def test_validation_disk_full_preserves_original_and_cleans_temp(self) -> None:
        self.assertEqual(sys.platform, "linux")
        self.assertTrue(hasattr(resource, "RLIMIT_FSIZE"))
        self.assertTrue(hasattr(signal, "SIGXFSZ"))
        output = self.root / "existing particles.vtk"

        # Given a complete, independently valid VTK from a successful real run.
        first = self.assert_generated(
            self.generation_arguments(self.hollow_stl, output),
            output,
        )
        self.assertEqual(len(first.points), 99)
        original = output.read_bytes()
        self.assertGreater(len(original), OUTPUT_SIZE_LIMIT)
        self.assertTrue(output.is_file())
        self.assertFalse(output.is_symlink())
        entries_before = {path.name for path in self.root.iterdir()}

        # When replacement reaches a real post-open RLIMIT_FSIZE failure.
        replacement_arguments = self.generation_arguments(
            self.hollow_stl,
            output,
            bounds=((0.0, 0.0, 0.0), (1.0, 1.0, 1.0)),
        )
        result = subprocess.run(
            [self.executable, *replacement_arguments],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
            preexec_fn=limit_child_output_size,
        )

        # Then the failure preserves every byte and leaves no temporary file.
        diagnostic = f"exit={result.returncode}\n{result.stdout}{result.stderr}"
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertTrue(
            "Cannot write" in diagnostic or "Cannot close" in diagnostic,
            diagnostic,
        )
        self.assertNotIn("Output VTK:", diagnostic)
        entries_after = {path.name for path in self.root.iterdir()}
        self.assertEqual(entries_after, entries_before, diagnostic)
        actual = output.read_bytes()
        sizes = f"original-size={len(original)} actual-size={len(actual)}"
        self.assertEqual(actual, original, f"{diagnostic}{sizes}")
