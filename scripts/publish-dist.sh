#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."

target=x86_64-unknown-linux-musl
target_dir=${CARGO_TARGET_DIR:-target}
cargo zigbuild --locked --release --target "$target" --target-dir "$target_dir" -p fqfold-cli

binary="$target_dir/$target/release/fqfold"
version_output=$("$binary" --version)
version=${version_output#fqfold }
destination="dist/fqfold-v${version}-x86_64-linux"

mkdir -p dist
staged=$(mktemp dist/.fqfold.XXXXXX)
trap 'rm -f -- "$staged"' EXIT
install -m 0755 -- "$binary" "$staged"
mv -fT -- "$staged" "$destination"
printf 'Published %s\n' "$destination"
