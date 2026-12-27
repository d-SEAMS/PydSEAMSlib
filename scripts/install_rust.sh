#!/usr/bin/env bash
# Copyright (c) d-SEAMS developers
# Install a pinned Rust toolchain in a manylinux image. cibuildwheel runs this
# before it builds the wheels (before-all in pyproject.toml).
set -euo pipefail

rustup=1.29.3
# The macOS wheels of .github/workflows/build_wheels.yml use the same release.
toolchain=1.91.1

host=$(uname -m)-unknown-linux-gnu
case $host in
  x86_64-*) sha256=b1c8cb14e30889e7e2999e6b69e62d9e9b9ffc0f4df8180564d306d9680e6c55 ;;
  aarch64-*) sha256=9f608c142e0e38a78957d0661ba1dfaf0b6fb37184cfaa4b9a0aa57af6184282 ;;
  *)
    printf '%s\n' "no checksum of rustup-init for $host" >&2
    exit 1
    ;;
esac

# rustup-init acts as the installer only under this name.
dir=$(mktemp -d)
trap 'rm -r "$dir"' EXIT
curl --proto '=https' --tlsv1.2 -fsS -o "$dir/rustup-init" \
  "https://static.rust-lang.org/rustup/archive/$rustup/$host/rustup-init"
printf '%s  %s\n' "$sha256" "$dir/rustup-init" | sha256sum -c -
chmod +x "$dir/rustup-init"
"$dir/rustup-init" -y --default-toolchain "$toolchain" --profile minimal
