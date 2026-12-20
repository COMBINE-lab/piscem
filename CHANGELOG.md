# Changelog

All notable changes to `piscem` are documented in this file.

## [0.26.0](https://github.com/COMBINE-lab/piscem/compare/v0.25.0...v0.26.0) (2026-12-20)

### Features

* **In-memory `seqproc` batch preprocessing pipeline (`map-sc`)**: added
  `--seqproc-geom` and `--seqproc-bind` to `piscem map-sc`, allowing complex
  multi-segment and variable-anchor single-cell chemistries (e.g., BD Rhapsody
  Enhanced Beads / V2, Parse Evercode, SPLiT-seq, Singleron, ScaleBio) to be
  parsed, corrected, and mapped in-memory in synchronized batches via `seqproc
  0.2.0` without writing temporary FASTQ files or using FIFOs
  ([#49](https://github.com/COMBINE-lab/piscem/pull/49)).
* **Optional memory-mapped index loading (`--mmap`)**: added `--mmap` to
  `map-sc`, `map-bulk`, and `map-sc-atac` for near-instant zero-copy index
  startup (`ctab` / `ectab`) and shared OS page-cache residency across
  concurrent `piscem` processes. Default loading remains owned-memory for
  maximum single-process steady-state throughput
  ([#49](https://github.com/COMBINE-lab/piscem/pull/49),
  [piscem-rs#31](https://github.com/COMBINE-lab/piscem-rs/pull/31)).
* **Index integrity checksums**: `piscem build` now writes
  `<prefix>.checksums.json` (CRC32 hashes and byte sizes for index files),
  verified on index load via `piscem-rs 0.14.0`.

### Dependencies & Fixes

* Updated to `piscem-rs 0.14.0` (with `rapidgzip-core 0.3.2` / `sirocco 0.4.2`,
  `sshash-lib`/`tiny-dict 0.8.3`, `paraseq 0.6.5`, `epserde 0.13.4`),
  `prepare_fasta 0.2.1`, and `cf1-rs 0.6.2` with `.synchronize_output(true)` to
  guarantee deterministic multi-file reference ordering during `piscem build`
  ([#49](https://github.com/COMBINE-lab/piscem/pull/49)).

### Acknowledgements

* Zero-copy memory-mapped index loading (`--mmap`) was inspired by
  [VERNIER](https://github.com/openevidence/vernier) (Alexander Tarashansky,
  OpenEvidence).
