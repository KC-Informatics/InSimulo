# Rebuilding the v1.0 engine

The source fingerprint embedded in the paper binary is `707426b39fbb4738ec5ee4822070975b95ed8d5e`. It identifies the original scientific sources. The tag v1.0.0 identifies this distribution, including documentation and analysis tools. The two Git objects have different contents. No private repository or history is required to build this snapshot.

The input tree includes the Rust workspace, Cargo.lock, generated constants, generator descriptors, tests and the fixtures used for compilation. The body-view crate provides the JavaScript interface. Building does not require the hosted visual application.

## Reference toolchain

Use a Linux x86-64 environment. The reference check used Ubuntu 24.04 via WSL, rustc 1.100.1 (20ddd0171), Cargo 1.100.1 and wasm-bindgen CLI 0.2.130. Use a native Linux file system and leave line endings unchanged. With rustup installed, run in the release root

```sh
rustup toolchain install 1.100.1
export RUSTUP_TOOLCHAIN=1.100.1
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130 --locked
bash scripts/build.sh
```

A first install may need network access. Once the toolchain and locked dependencies are cached, set CARGO_NET_OFFLINE=true. The script compiles the release target with the locked dependencies. It runs wasm-bindgen in web mode and compares the SHA-256 digests of both outputs under output/rebuilt with the expected values below.

| File | SHA-256 |
|---|---|
| body_view_bg.wasm | `b8c5d6c449eb2c869bf0193ef2cc5e850ffe06c2ead32eac7a198150946ba527` |
| body_view.js | `179d080f25d463e0306ca98a660524899c1f314c4878142cf22ea0299ac59f35` |

The two replay input files with empty interaction lists are runtime data. Native tests for propagation require external network data. The unchanged binary and binding are included in Offline/inputs. The release script deliberately pins the source identifier and checksums for replication. When modifying the model, build on a separate branch with a new identifier and record new hashes. Do not describe a changed binary as the v1.0 reference.
