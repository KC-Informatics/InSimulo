#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
out="${1:-$root/output/rebuilt}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-$root/output/target}"
export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-3}" RUSTFLAGS=-Dwarnings
export KC_BODY_BUILD_GIT=707426b39fbb4738ec5ee4822070975b95ed8d5e
cd "$root/engine"
rustc --version
wasm-bindgen --version
cargo build --locked --release --target wasm32-unknown-unknown -p body-view
wasm-bindgen --target web --no-typescript --remove-name-section --remove-producers-section --out-dir "$out" "$CARGO_TARGET_DIR/wasm32-unknown-unknown/release/body_view.wasm"
cd "$out"
sha256sum -c <<'DIGESTS'
b8c5d6c449eb2c869bf0193ef2cc5e850ffe06c2ead32eac7a198150946ba527  body_view_bg.wasm
179d080f25d463e0306ca98a660524899c1f314c4878142cf22ea0299ac59f35  body_view.js
DIGESTS
