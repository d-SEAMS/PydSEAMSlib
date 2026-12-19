#!/usr/bin/env python3
"""Synchronize the Meson and Nix engine pins with a released core tag."""

from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENGINE = "https://github.com/d-SEAMS/seams-core.git"
REVISION = re.compile(r"[0-9a-f]{40}")
WRAP_PIN = re.compile(r"(?m)^(revision\s*=\s*)([0-9a-f]{40})[ \t]*$")
FLAKE_PIN = re.compile(r"(github:d-SEAMS/seams-core/)([0-9a-f]{40})")


def _ls_remote(*patterns: str) -> dict[str, str]:
    output = subprocess.check_output(
        ["git", "ls-remote", "--tags", ENGINE, *patterns],
        text=True,
    )
    found: dict[str, str] = {}
    for line in output.splitlines():
        if not line.strip():
            continue
        sha, sep, ref = line.partition("\t")
        if sep and REVISION.fullmatch(sha):
            found[ref] = sha
    return found


def tag_revision(version: str) -> str:
    version = version.removeprefix("v")
    if not version or any(ch in version for ch in "*?[]^{} \t"):
        raise ValueError(f"version is not a single tag: {version!r}")
    tag = f"refs/tags/v{version}"
    refs = _ls_remote(tag, f"{tag}^{{}}")
    revision = refs.get(f"{tag}^{{}}", refs.get(tag, ""))
    if not REVISION.fullmatch(revision):
        raise RuntimeError(f"seams-core v{version} is not published")
    return revision


def pins(root: Path) -> tuple[str, str, str, str]:
    wrap = WRAP_PIN.search((root / "subprojects/seams-core.wrap").read_text())
    flake = FLAKE_PIN.search((root / "flake.nix").read_text())
    lock = json.loads((root / "flake.lock").read_text())["nodes"]["seams-core"]
    if wrap is None or flake is None:
        raise ValueError("the engine source pins must be full commit revisions")
    original = lock.get("original", {})
    original_rev = str(original.get("rev", ""))
    if not REVISION.fullmatch(original_rev):
        ref = str(original.get("ref", ""))
        if REVISION.fullmatch(ref):
            original_rev = ref
    return (
        wrap[2],
        flake[2],
        lock["locked"]["rev"],
        original_rev,
    )


def check(root: Path) -> str:
    revisions = pins(root)
    if len(set(revisions)) != 1:
        raise ValueError(
            "engine pins differ (Meson wrap, Nix input, lock, original): "
            + ", ".join(revisions)
        )
    return revisions[0]


def replace_pin(path: Path, pattern: re.Pattern[str], revision: str) -> None:
    text = path.read_text()
    updated, count = pattern.subn(lambda match: match[1] + revision, text)
    if count != 1:
        raise ValueError(f"expected one engine revision in {path}")
    if updated != text:
        path.write_text(updated)


def synchronize(root: Path, version: str) -> str:
    revision = tag_revision(version)
    prior = pins(root)
    targets = (
        (root / "subprojects/seams-core.wrap", WRAP_PIN),
        (root / "flake.nix", FLAKE_PIN),
    )
    backups = [(path, path.read_text()) for path, _pattern in targets]
    lock_path = root / "flake.lock"
    lock_backup = lock_path.read_text() if lock_path.is_file() else None
    try:
        for path, pattern in targets:
            replace_pin(path, pattern, revision)
        if prior[2:] != (revision, revision):
            subprocess.run(
                ["nix", "flake", "lock", "--update-input", "seams-core"],
                cwd=root,
                check=True,
            )
        if check(root) != revision:
            raise ValueError("engine pins do not match the released core")
    except BaseException:
        for path, text in backups:
            path.write_text(text)
        if lock_backup is not None:
            lock_path.write_text(lock_backup)
        raise
    return revision


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--version", help="published seams-core version to synchronize")
    args = parser.parse_args()
    if args.version:
        revision = synchronize(args.root, args.version)
    else:
        revision = check(args.root)
    print(f"Matching engine source revision: {revision}")


if __name__ == "__main__":
    main()
