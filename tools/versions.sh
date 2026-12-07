# The tools the benchmarks compare with and the runner that times them, each at
# its latest release on 2026-12-07, with that release's date. Downloads are
# checked by SHA-256.
# shellcheck shell=bash disable=SC2034
SAMTOOLS_VERSION="1.25" # 2026-10-27
SAMTOOLS_SHA256="8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1"
BEDTOOLS_VERSION="2.31.1" # 2023-11-07
BEDTOOLS_SHA256="fc7e660c2279b1e008b80aca0165a4a157daf4994d08a533ee925d73ce732b97"
SEQKIT_VERSION="2.14.0" # 2026-09-24
SEQKIT_SHA256="3d664ffb48438d1fbd3f3cfc060c71d00368a26435f1c876944aea7fcdff86b5"
SEQTK_VERSION="1.5" # 2025-06-01
SEQTK_SHA256="384aa1e3cecf4f70403839d586cbb29d469b7c6f773a64bc5af48a6e4b8220a6"
FASTAHACK_VERSION="1.0.0" # 2019-09-04
FASTAHACK_SHA256="cc1c04729b0c8ba3647cbb7e15e2b490ce701d73773f30f5892d68c36a1dceae"
PYFAIDX_VERSION="0.9.4" # 2026-12-01
# Libraries: tools/wrappers/Cargo.toml pins the same versions.
NOODLES_VERSION="0.70.0" # noodles-fasta, 2026-12-03
RUSTBIO_VERSION="4.2.2" # 2026-10-12
# Times the runs.
ZEBRAC_VERSION="0.6.3" # 2026-09-30
ZEBRAC_SHA256="ec3d25b8e008f8c821d4853f51facd3455ad5d6efb3e63d32e3139c5c43cefbc"
# Draws the figures.
MATPLOTLIB_VERSION="3.11.2" # 2026-09-11
