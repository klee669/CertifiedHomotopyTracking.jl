#!/bin/sh
# Linux x86-64-v3 reference. Do not replace an installed binary.
set -eu
root=$(CDPATH='' cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$root/dist"
test ! -e "$root/dist/algpath"
git clone https://gitlab.inria.fr/numag/algpath.git "$root/dist/algpath-source"
cd "$root/dist/algpath-source"
git checkout --detach af0f7d891710f9ac097fefc7138b34198f4365a9
export RUSTFLAGS="${RUSTFLAGS:--Ctarget-cpu=x86-64-v3}"
cargo build --release --bin algpath
cp target/release/algpath "$root/dist/algpath"
sha256sum "$root/dist/algpath"
