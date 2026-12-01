#!/usr/bin/env python3
"""Create a separate checkout with the paths used by the frozen experiments."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
PRE_LAYOUT = "3252001"
SOURCE_PATHS = {
    "src/configs": "configs",
    "src/experiments": "experiments",
    "src/preprocessing": "preprocessing",
    "src/tests": "tests",
    "src/environment.yml": "environment.yml",
    "src/requirements-frozen-v2.txt": "requirements-frozen-v2.txt",
    "src/requirements-integration.txt": "requirements-integration.txt",
    "data/models": "models",
    "data/references": "references",
    "support/docs": "docs",
    "support/reports": "reports",
    "support/results": "results",
    "support/REPOSITORY_README.md": "README.md",
}


def git(root: Path, *args: str, **kwargs) -> bytes:
    return subprocess.check_output(["git", "-C", str(root), *args], **kwargs)


def tree_entries(root: Path, revision: str, *paths: str):
    raw = git(root, "ls-tree", "-rz", revision, "--", *paths)
    for entry in raw.split(b"\0"):
        if entry:
            metadata, name = entry.split(b"\t", 1)
            yield metadata, name.decode("utf-8")


def native_path(path: str) -> str | None:
    for current, native in SOURCE_PATHS.items():
        if path == current or path.startswith(current + "/"):
            return native + path[len(current):]
    if path.startswith(("data/", "src/gv_eval/")) or path in {".gitattributes", ".gitignore"}:
        return path
    return None


def make_native_tree(root: Path, revision: str) -> str:
    paths: dict[str, bytes] = {}
    for metadata, current in tree_entries(root, revision):
        destination = native_path(current)
        if destination is None:
            continue
        if destination in paths:
            raise ValueError(f"Conflicting source paths for {destination}")
        paths[destination] = metadata
    # The previous support index describes the native tree, so its links work there.
    for metadata, path in tree_entries(root, PRE_LAYOUT, "support"):
        paths[path] = metadata
    if "experiments/run_exploration.py" not in paths or "results/gv02_03_v2/d_evaluation_member_a_v1/manifest.json" not in paths:
        raise ValueError("This commit is missing the compact experiment layout")
    entries = b"".join(metadata + b"\t" + path.encode("utf-8") + b"\0"
                       for path, metadata in sorted(paths.items()))
    with TemporaryDirectory(prefix="gv02-03-index-") as tmp:
        env = dict(os.environ, GIT_INDEX_FILE=str(Path(tmp) / "index"))
        git(root, "update-index", "-z", "--index-info", input=entries, env=env)
        return git(root, "write-tree", env=env).decode().strip()


def restore(output: Path) -> str:
    output = output.resolve()
    if output.exists() or output == ROOT or ROOT in output.parents:
        raise ValueError("Choose a new directory outside this repository")
    if not output.parent.is_dir():
        raise ValueError("The destination's parent directory must exist")
    revision = git(ROOT, "rev-parse", "HEAD").decode().strip()
    git(ROOT, "cat-file", "-e", f"{revision}:support/REPOSITORY_README.md")
    git(ROOT, "clone", "--quiet", "--no-local", "--no-checkout", str(ROOT), str(output))
    tree = make_native_tree(output, revision)
    native = git(output, "-c", "user.name=GV02-03 reproduction", "-c", "user.email=reproduction@invalid",
                 "commit-tree", tree, "-p", revision,
                 input=f"Restore native experiment paths from {revision}\n".encode()).decode().strip()
    git(output, "checkout", "--quiet", "-b", "reproduction/native", native)
    return native


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New directory outside the delivery checkout")
    args = parser.parse_args()
    print(f"Restored original experiment paths in {args.destination.resolve()} ({restore(args.destination)[:7]})")
