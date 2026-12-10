# Tools

What the [benchmarks](../bench/README.md) need besides z-fasta. Nothing here is part of z-fasta, and nothing is installed outside this folder.

```bash
tools/install.sh all       # install what is missing
tools/install.sh --check   # say what is missing
```

- `versions.sh`: the version of every tool, each the latest release when it was set, with that release's date. A benchmark number means something only for a known version, so nothing is taken from the system.
- `install.sh`: installs [samtools](https://github.com/samtools/samtools), [bedtools](https://github.com/arq5x/bedtools2), [SeqKit](https://github.com/shenwei356/seqkit), [seqtk](https://github.com/lh3/seqtk), [fastahack](https://github.com/ekg/fastahack), [pyfaidx](https://github.com/mdshw5/pyfaidx), [zebrac](https://github.com/eneskemalergin/zebrac), which times the runs, and Matplotlib for the figures. Linux x86-64 only.
- `wrappers/`: one small program each around [noodles](https://github.com/zaeleus/noodles) and [rust-bio](https://github.com/rust-bio/rust-bio), which are libraries. The library reads the FASTA and its index through the calls its documentation shows; the wrapper parses arguments, prints, and, for `stats`, counts. The benchmarks build both.
- `wiki_figures.py`: draws the figures in `wiki/assets/`, light and dark, from the examples on the wiki pages.
