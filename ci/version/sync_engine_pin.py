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
WRAP_PIN = re.compile(r"(?m)^(revision\s*=\s*)([0-9a-f]{40})$")
FLAKE_PIN = re.compile(r"(github:d-SEAMS/seams-core/)([0-9a-f]{40})")


def tag_revision(version: str) -> str:
    tag = f"refs/tags/v{version}"
    refs = dict(
        line.split("\t")[::-1]
        for line in subprocess.check_output(
            ["git", "ls-remote", "--tags", ENGINE, tag, f"{tag}^{{}}"],
            text=True,
        ).splitlines()
    )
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
    return (
        wrap[2],
        flake[2],
        lock["locked"]["rev"],
        lock["original"].get("rev", ""),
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
    replace_pin(root / "subprojects/seams-core.wrap", WRAP_PIN, revision)
    replace_pin(root / "flake.nix", FLAKE_PIN, revision)
    if prior[2:] != (revision, revision):
        subprocess.run(
            ["nix", "flake", "lock", "--update-input", "seams-core"],
            cwd=root,
            check=True,
        )
    if check(root) != revision:
        raise ValueError("engine pins do not match the released core")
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
