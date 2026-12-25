---
title: Citation and credits
---

## Scientific method

Scindere's spliced, unspliced and ambiguous states follow velocyto: La Manno et al.,
[“RNA velocity of single cells”](https://doi.org/10.1038/s41586-018-0414-6),
*Nature* 560, 494–498 (2018). Cite that paper for the method, and the software
references in [`CITATION.cff`](https://github.com/Thokas99/scindere/blob/main/CITATION.cff).
Scindere adds no new classifier.

## Software lineage

Scindere derives from [velocyto-rs](https://github.com/zqfang/velocyto-rs),
Zhuoqing Fang's Rust implementation, whose README credits Johan Henriksson for
original translation work. The `velocyto-rs-lite` project in between carried forward
barcode and UMI handling, BAM workflows, H5AD output, bounded counting, sparse
checkpoints, resume, streamed output and resource telemetry.

## Licensing and notices

Scindere is distributed under the [BSD 2-Clause License](https://github.com/Thokas99/scindere/blob/main/LICENSE).
Preserve required upstream notices when redistributing derived source or
binaries. See the [velocyto.py license](https://github.com/velocyto-team/velocyto.py/blob/master/LICENSE)
and [velocyto-rs license](https://github.com/zqfang/velocyto-rs/blob/main/LICENSE).
