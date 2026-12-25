---
title: Installation
---

Install Scindere from its Git repository. It is not published on crates.io.

## Requirements

- Rust 1.89 or newer
- HDF5 development headers and libraries
- pkg-config on Unix-like build hosts

On Debian or Ubuntu:

```sh
sudo apt-get update
sudo apt-get install -y build-essential libhdf5-dev pkg-config
```

The system HDF5 library is required even with `--no-default-features`. The executable links to it, so execution hosts need the HDF5 runtime library too. HTSlib and samtools are not needed.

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
