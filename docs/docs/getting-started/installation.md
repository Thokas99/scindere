---
title: Installation
---

Install Scindere from its Git repository. It is not published on crates.io.

## Requirements

- Rust 1.89 or newer
- on Linux, a C linker (`build-essential` on Debian or Ubuntu)

HDF5, HTSlib and samtools are not needed.

## Install from Git

```sh
cargo install --locked --git https://github.com/Thokas99/scindere --branch main
scindere --version
```

From a local checkout:

```sh
cargo install --locked --path .
```

The executable is named `scindere`.

## Apptainer

Build an image from the [definition file](https://github.com/Thokas99/scindere/blob/main/apptainer/scindere.def). Run this from the root of a checkout:

```sh
apptainer build scindere.sif apptainer/scindere.def
apptainer run scindere.sif --version
```
