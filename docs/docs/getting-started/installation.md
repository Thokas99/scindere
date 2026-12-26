---
title: Installation
---

Scindere installs from crates.io.

## Requirements

- Rust 1.89 or newer
- on Linux, a C linker (`build-essential` on Debian or Ubuntu)

HDF5, HTSlib and samtools are not needed.

## Install

```sh
cargo install --locked scindere
scindere --version
```

The development version, from Git:

```sh
cargo install --locked --git https://github.com/Thokas99/scindere --branch main
```

Or from a local checkout:

```sh
cargo install --locked --path .
```

## Apptainer

From the root of a checkout, build an image from the [definition file](https://github.com/Thokas99/scindere/blob/main/apptainer/scindere.def):

```sh
apptainer build scindere.sif apptainer/scindere.def
apptainer run scindere.sif --version
```
