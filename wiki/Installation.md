# Installation

z-fasta is one executable with nothing to install around it: download it, put it on your `PATH`, and run it.

## Download a release

The [Releases page](https://github.com/eneskemalergin/z-fasta/releases) has an archive for each system:

- Linux on Intel or AMD: `z-fasta_0.5.0_linux_x86_64.tar.gz`
- Linux on Arm: `z-fasta_0.5.0_linux_arm64.tar.gz`
- macOS on Apple Silicon: `z-fasta_0.5.0_macos_arm64.tar.gz`
- macOS on Intel: `z-fasta_0.5.0_macos_x86_64.tar.gz`

```bash
tar -xzf z-fasta_0.5.0_linux_x86_64.tar.gz
mkdir -p ~/.local/bin
mv z-fasta ~/.local/bin/
z-fasta --version
```

The last command prints `z-fasta 0.5.0`. If the shell cannot find it, `~/.local/bin` is not on your `PATH` yet.

**Which processors.** The x86-64 archives need AVX2, which most Intel processors since 2013 and AMD processors since 2015 have; on an older one, z-fasta stops with `Illegal instruction`. The Arm archives run on any 64-bit Arm processor. For an older processor, or to use everything a newer one offers, such as AVX-512, build from source: a build is tuned to the machine it runs on.

### Windows through WSL

I would like to support Windows properly, but keeping the native builds reliable currently takes more time than I can justify. I would rather be honest about that than publish an executable I cannot support well. I am sorry for the extra step.

For now, install [Windows Subsystem for Linux](https://learn.microsoft.com/windows/wsl/install), open its Linux shell, and use the Linux archive matching the WSL architecture. Run the Linux installation and verification commands above inside WSL.

## Build from source

You need [Zig 0.16.0](https://ziglang.org/download/), exactly that version.

```bash
git clone https://github.com/eneskemalergin/z-fasta.git
cd z-fasta
zig build -Doptimize=ReleaseFast
./zig-out/bin/z-fasta --version
```

`git clone` gives the newest commit. For a release, add `--branch v0.5.0` to it. [For contributors](For-Contributors#build-and-test) has the tests.

Next: [Getting started](Getting-Started), all four commands on one small file.
