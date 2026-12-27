#!/bin/sh
# Copy the core crate into the R package so that the package builds on its own.
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
dst="$root/r/selinv/src/rust/selinv"
mkdir -p "$dst/src"
rsync -a --delete --exclude bin "$root/src/" "$dst/src/"
mkdir -p "$root/r/selinv/inst" && cp "$root/NOTICE" "$root/r/selinv/inst/NOTICE"
# Profiles are only honoured in the top-level crate; drop them to avoid a cargo warning.
sed "/^\[profile/,\$d" "$root/Cargo.toml" > "$dst/Cargo.toml"

# Bundle the dependencies (vendor.tar.gz), only when they changed.
rust="$root/r/selinv/src/rust"
cd "$rust"
cargo metadata --format-version 1 >/dev/null # refreshes Cargo.lock if needed
stamp=$(cksum < Cargo.lock)
if [ ! -f vendor.tar.gz ] || [ "$(cat vendor.lock-cksum 2>/dev/null)" != "$stamp" ]; then
  rm -rf vendor
  cargo vendor --locked vendor >/dev/null 2>&1
  tar -czf vendor.tar.gz vendor
  echo "$stamp" > vendor.lock-cksum
  mkdir -p "$root/r/selinv/inst"
  { echo "The package bundles these Rust crates in src/rust/vendor.tar.gz, each under its own licence:"; echo
    cargo metadata --format-version 1 --locked | python3 -c '
import json, sys
for p in sorted(json.load(sys.stdin)["packages"], key=lambda p: p["name"]):
    if p["source"]: print("{} {}: {}. Authors: {}. {}".format(p["name"], p["version"], p["license"], ", ".join(a.split(" <")[0] for a in p["authors"]) or "see repository", p["repository"]))'
  } > "$root/r/selinv/inst/COPYRIGHTS"
fi
