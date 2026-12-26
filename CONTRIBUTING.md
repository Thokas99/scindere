# Contributing

Scindere is scientific software. Changes to molecule assignment, count layers, barcode grouping, checkpoints or output layout need regression evidence for count values and identifiers.

## Development setup

Use Rust 1.89 or newer. The tests read outputs back with libhdf5, so running them needs the system HDF5 library and, on Unix, pkg-config. The `scindere` binary does not. On Debian or Ubuntu:

```sh
sudo apt-get install -y build-essential libhdf5-dev pkg-config
```

## Validation

Run these checks before proposing a change:

```sh
cargo fmt --all -- --check
cargo check --locked --all-targets --all-features
cargo clippy --locked --all-targets --all-features -- -D warnings
cargo test --locked --all-features
cargo check --locked --all-targets --no-default-features
cargo test --locked --no-default-features
cargo build --locked --release
cargo doc --locked --no-deps --all-features
cargo package --list
```

## Documentation site

Build the site with Python 3.11 or newer and the pinned Zensical release. Copy the generated Rust API reference into the site:

~~~sh
python3 -m venv .venv-docs
. .venv-docs/bin/activate
python -m pip install -r requirements-docs.txt
zensical build --clean --strict
cargo doc --locked --no-deps --all-features
mkdir -p target/zensical/api
cp -a target/doc/. target/zensical/api/
~~~

Run `zensical serve` to preview Markdown changes with live reload.

The published [Rust API reference](https://thokas99.github.io/scindere/api/scindere/) is generated from the public crate.

The library keeps a scoped Clippy allowlist for inherited translation-era lints. Keep it limited to the documented modules and remove allowances when those areas receive behavior-focused cleanup.

The regression suite covers generated BAM fixtures, checkpoint resume and corruption, and exact H5AD layer values. Do not commit private or identifiable sequencing data; use synthetic fixtures.

## Compatibility and attribution

Read [output and checkpoint recovery](https://thokas99.github.io/scindere/docs/user-guide/output/#checkpoint-format-and-compatibility) before changing serialization. Keep feature claims in the project README aligned with the implementation and [roadmap](ROADMAP.md). Preserve upstream notices and scientific credit; see [Citation and credits](https://thokas99.github.io/scindere/docs/about/citation/).

Releases are manual: CI neither publishes to crates.io nor creates GitHub releases. Do not do either as part of a routine code change. To publish, check with `cargo publish --dry-run --locked`, then run `cargo publish --locked`.
