---
title: Installation
---

Scindere installs from its Git repository; it is not on crates.io.

## Requirements

- Rust 1.89 or newer
- on Linux, a C linker (`build-essential` on Debian or Ubuntu)

HDF5, HTSlib and samtools are not needed.

## Install from Git

```sh
cargo install --locked \
  --branch main \
  --git https://github.com/Thokas99/scindere
scindere --version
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
