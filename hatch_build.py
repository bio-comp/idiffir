"""Embed source and lock identity for installed-wheel discovery provenance."""

import hashlib
import json
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class CustomBuildHook(BuildHookInterface):  # type: ignore[type-arg]
    def initialize(self, version: str, build_data: dict[str, Any]) -> None:
        root = Path(self.root)
        name = "iDiffIR/_build_provenance.json"
        if (root / name).is_file() and not (root / ".git").exists():
            return  # Generated provenance already present in an sdist source tree.
        metadata = {
            "git_commit": None,
            "dirty": None,
            "lock_sha256": hashlib.sha256((root / "uv.lock").read_bytes()).hexdigest(),
        }
        if (root / ".git").exists():

            def git(*args: str) -> str:
                return subprocess.check_output(["git", "-C", self.root, *args], text=True).strip()

            metadata.update(
                git_commit=git("rev-parse", "HEAD"),
                dirty=bool(
                    git(
                        "status",
                        "--porcelain",
                        "--",
                        "iDiffIR",
                        "scripts",
                        "hatch_build.py",
                        "pyproject.toml",
                        "uv.lock",
                    )
                ),
            )
        self._temp = tempfile.TemporaryDirectory(prefix="idiffir-build-")
        path = Path(self._temp.name) / "provenance.json"
        path.write_text(json.dumps(metadata, sort_keys=True), encoding="utf-8")
        build_data["force_include"][str(path)] = name

    def finalize(self, version: str, build_data: dict[str, Any], artifact_path: str) -> None:
        if hasattr(self, "_temp"):
            self._temp.cleanup()
