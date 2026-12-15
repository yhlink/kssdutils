# kssdutils

`kssdutils` is a Python package for KSSDstrain client genome sketching.

## Installation

### Linux

```bash
pip install kssdutils==1.2.0
```

### macOS

`kssdutils` is compiled with OpenMP support on macOS and uses
`/opt/homebrew/bin/gcc-12`. Install GCC 12 before installing the package.

```bash
# Install GCC 12 (provides /opt/homebrew/bin/gcc-12)
brew install gcc@12

# Create a virtual environment
conda create --name kssdutils python=3.10

# Activate the virtual environment
conda activate kssdutils

# Install kssdutils
pip install kssdutils==1.2.0
```

### Windows

```bash
# Create a virtual environment
conda create --name kssdutils python=3.6.13

# Activate the virtual environment
conda activate kssdutils

# Install the C compiler toolchain (if needed)
conda install libpython m2w64-toolchain -c msys2

# Install kssdutils
pip install kssdutils==1.2.0
```

## Usage

Import `kssdutils` and provide a dimensionality-reduction level (`.shuf`)
file, an input genome/read file, and an output sketch directory. Set
`abundance=False` for FASTA assemblies. For FASTQ reads, set `abundance=True`
to retain abundance information for downstream metagenomic species-abundance
calculation (profiling).

```python
import kssdutils

shuf_file = "shuf_files/L3K10.shuf"

# A single FASTA/FASTQ file, or a directory containing input files.
genome_files = "sample.fasta"
# genome_files = "genomes/"

# Output directory for the generated sketch.
output_sketch = "output_sketch"

# FASTA: create a sketch.
kssdutils.sketch(shuf_file=shuf_file, genome_files=genome_files, output=output_sketch, abundance=False)

# FASTQ: create an abundance-aware sketch for downstream metagenomic profiling.
kssdutils.sketch(shuf_file=shuf_file, genome_files=genome_files, output=output_sketch, abundance=True)
```

Supported input suffixes are `.fa`, `.fasta`, `.fna`, `.fastq`, and `.fq`,
with optional `.gz` compression.
