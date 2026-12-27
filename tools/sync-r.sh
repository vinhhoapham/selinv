#!/bin/sh
# Copy the core crate into the R package so that the package builds on its own.
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
dst="$root/r/selinv/src/rust/selinv"
mkdir -p "$dst/src"
rsync -a --delete --exclude bin "$root/src/" "$dst/src/"
# Profiles are only honoured in the top-level crate; drop them to avoid a cargo warning.
sed "/^\[profile/,\$d" "$root/Cargo.toml" > "$dst/Cargo.toml"
