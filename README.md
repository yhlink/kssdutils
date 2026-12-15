# kssdutils

`kssdutils` is a Python package for genome analysis, including genome sketching
and distance calculation.

## Installation

### Linux

```bash
pip install kssdutils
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
pip install kssdutils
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
pip install kssdutils
```
