<div align="center">

<img src="resource/vpmr.svg" width="140" alt="VPMR logo"/>

# VPMR

**Approximate any smooth kernel as a sum of exponentials.**

*Parallel · arbitrary precision · C++17 core · Python bindings · CLI · Docker · AppImage*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7770193.svg)](https://doi.org/10.5281/zenodo.7770193)
[![codecov](https://codecov.io/gh/TLCFEM/vpmr/branch/master/graph/badge.svg?token=9QE6SQC3ZG)](https://codecov.io/gh/TLCFEM/vpmr)
[![PyPI version](https://badge.fury.io/py/pyvpmr.svg)](https://pypi.org/project/pyvpmr/)
[![Docker](https://img.shields.io/docker/image-size/tlcfem/vpmr/latest)](https://hub.docker.com/r/tlcfem/vpmr/tags)
[![GitHub stars](https://img.shields.io/github/stars/TLCFEM/vpmr?style=flat)](https://github.com/TLCFEM/vpmr/stargazers)
[![License: GPL v3+](https://img.shields.io/badge/license-GPL--3.0--or--later-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html)

[Overview](#overview) · [Install](#installation) · [Quick start](#quick-start) · [Python API](#python-api) · [CLI](#command-line-interface) · [Build](#building-from-source) · [Contributing](#contributing)

</div>

---

## Overview

VPMR finds a compact exponential sum that reproduces an arbitrary smooth kernel to a prescribed tolerance.
In other words, it looks for a set of $m_j$ and $s_j$ such that

$$
\max_{t\in{}I}\left\|g(t)-\sum_jm_j\exp(-s_jt)\right\|<\epsilon,
$$

where $g(t)$ is the given kernel and $\epsilon$ is the target accuracy.

The result is a small, closed-form approximation — ideal for convolution, damping, and other integral kernels that would otherwise be expensive to evaluate.

> **Read more**
> - 📄 Reference paper: [10.1007/s10915-022-01999-1](https://doi.org/10.1007/s10915-022-01999-1)
> - 🧪 Original MATLAB implementation: [ZXGao97/VPMR](https://github.com/ZXGao97/VPMR)

## Status

VPMR is actively maintained and publishes date-based releases to GitHub and PyPI, plus continuous Docker images to Docker Hub and GHCR.
The native core uses TBB parallelism and switches to a randomized SVD for large Hankel matrices.
CI builds Linux and macOS wheels, Windows binaries, an AppImage, a multi-arch Docker image, and coverage reports.
The Python package requires CPython 3.11 or newer.

## Highlights

| | Feature | What it gives you |
|---|---|---|
| ⚡ | **Parallel by design** | TBB-backed quadrature and matrix kernels, with a randomized SVD path for large problems. |
| 🎯 | **Arbitrary precision** | GMP/MPFR arithmetic, with automatic precision derived from `n` and the multiplier. |
| 🔁 | **Deterministic** | Fixed-seed randomization and ordered reductions keep repeated parallel runs identical. |
| 🧮 | **Kernel as an expression** | Write `exp(-t*t/10)` in a text file — no recompilation needed. |
| 🐍 | **Pythonic API** | `vpmr`, `evaluate`, `plot`, `split`, and suanPan damping helpers. |
| 📦 | **Ready-to-run artifacts** | Wheels, AppImage, Windows archive, standalone binary, and a multi-arch Docker image. |
| 🖥️ | **Portable** | Builds on Linux, macOS, and Windows via MSYS2/WSL. |

## Installation

### Dependencies

The following system libraries are required to build the native core from source:

| Library | Purpose |
|---|---|
| [gmp](https://gmplib.org/) | Multiple precision arithmetic |
| [mpfr](https://www.mpfr.org/) | Multiple-precision floating-point computations |
| [tbb](https://github.com/oneapi-src/oneTBB) | Parallel computing |

The following libraries are bundled as submodules:

| Library | Purpose |
|---|---|
| [mpreal](http://www.holoborodko.com/pavel/mpfr/) | `mpreal` type C++ wrapper |
| [Eigen](https://eigen.tuxfamily.org/) | Matrix decomposition |
| [exprtk](https://github.com/ArashPartow/exprtk.git) | Expression parsing |
| [exprtk-custom-types](https://github.com/ArashPartow/exprtk-custom-types.git) | `mpreal` support for exprtk |
| [pybind11](https://github.com/pybind/pybind11) | Python bindings (build only) |

Install the toolchain and system libraries:

```bash
# RPM-based Linux (dnf)
sudo dnf install -y gcc-c++ tbb-devel mpfr-devel gmp-devel

# DEB-based Linux (apt)
sudo apt install -y g++ libtbb-dev libmpfr-dev libgmp-dev

# macOS (Homebrew)
brew install gcc tbb mpfr gmp
```

Release artifacts bundle `gmp`, `mpfr`, and `tbb`, so only source builds need these packages installed system-wide.

> [!WARNING]
> Windows source builds need a working [MSYS2](https://www.msys2.org/) environment — see [Building from source](#building-from-source).
> The Windows release archive does not require MSYS2.

### 📦 Prebuilt binaries

GitHub [releases](https://github.com/TLCFEM/vpmr/releases/latest) provide a Linux x86_64 AppImage and a Windows x86_64 archive.

Download `vpmr-<version>-x86_64.AppImage` for Linux, then run:

```bash
chmod +x vpmr-<version>-x86_64.AppImage
./vpmr-<version>-x86_64.AppImage -n 30
```

The AppImage ships with zsync update metadata and runs on most glibc-based distributions.

Download `vpmr-<version>-win.7z` for Windows, extract it, and run `vpmr.exe`.
The archive includes the required runtime DLLs.

### 🐳 Docker

Pull and run the image:

```bash
docker pull tlcfem/vpmr
# or from GitHub Container Registry
docker pull ghcr.io/tlcfem/vpmr

docker run --rm tlcfem/vpmr -n 30
```

Images are published for `linux/amd64` and `linux/arm64`.

Build it locally with the provided `Dockerfile`:

```bash
wget -q https://raw.githubusercontent.com/TLCFEM/vpmr/master/resource/Dockerfile
docker build -t vpmr -f Dockerfile .
```

### 🐍 Python package

Wheels are available for CPython 3.11+ on Linux (x86_64 and aarch64, glibc and musl) and macOS (Apple silicon):

```bash
pip install pyvpmr
```

Wheels bundle `gmp`, `mpfr`, and `tbb`, so they need no extra system packages at run time.
`pyvpmr` depends on NumPy and Matplotlib, which `pip` installs automatically.

If no wheel matches your platform, `pip` builds the package from source, which takes a few minutes and requires the system libraries above.

## Quick start

```python
import numpy as np

from pyvpmr import evaluate, plot, vpmr


def kernel(x):
    return np.exp(-(x**2) / 4)


if __name__ == "__main__":
    result = vpmr(n=50, k="exp(-t*t/4)")

    # The result is a named tuple, so both styles are valid:
    #   m, s = result
    #   result.m, result.s
    approximation = evaluate(result.m, result.s, np.linspace(0, 10, 401))

    plot(result.m, result.s, kernel)
```

One call gives you the coefficients; `evaluate` and `plot` let you inspect the fit.

## Python API

`pyvpmr` exposes the algorithm through a small, typed API.

### `vpmr(...)`

```python
from pyvpmr import vpmr

result = vpmr(
    n=20,          # maximum number of terms
    c=4,           # maximum exponent
    d=0,           # precision bits, 0 selects the required precision
    q=500,         # Gauss-Legendre quadrature order
    m=1.05,        # precision multiplier
    e=1e-8,        # tolerance
    k="",          # kernel expression in t, empty uses exp(-t*t/4)
    omit=True,     # omit numerically trivial terms
    verbose=False, # print progress information
)
```

All arguments are keyword-only.
The return value is a `VPMRResult`, a named tuple of two complex NumPy arrays.
Unpacking works as before:

```python
m, s = vpmr(n=50)
```

Both arrays satisfy

$$
g(t)\approx\sum_j m_j\exp(-s_jt).
$$

Arguments are validated: invalid input raises `TypeError` or `ValueError`, and an invalid kernel expression raises `RuntimeError`.
Progress output is off by default; pass `verbose=True` to see the effective parameters and each step.
Each call resets the internal configuration, so successive calls with different kernels are independent.

### `evaluate`

```python
import numpy as np

from pyvpmr import evaluate, vpmr

result = vpmr(n=50)
t = np.linspace(0, 10, 401)
y = evaluate(result.m, result.s, t)

# Compare with the reference kernel
error = np.abs(np.exp(-(t**2) / 4) - y)
```

`evaluate` accepts a scalar or an array and returns a complex scalar or array.

### `plot`

```python
from pyvpmr import plot, vpmr

result = vpmr(n=50)
fig, ax, error_ax = plot(
    result.m,
    result.s,
    lambda t: np.exp(-(t**2) / 4),
    xlim=(0, 10),
    show=False,
    save_to="approximation.png",
)
```

`plot` lazily imports Matplotlib and returns the figure and both axes, so the result can be customized further.
Matplotlib is a regular dependency — no extra installation step.

### `split`

Convert the textual `M` and `S` blocks printed by the standalone binary into arrays:

```python
from pyvpmr import split

with open("vpmr-output.txt") as output:
    result = split(output.read())
```

### suanPan damping commands

`to_global_damping` and `to_elemental_damping` generate suanPan commands from the approximation.
They accept `(m, s)`, `((m, s),)`, or a single `VPMRResult`:

```python
from pyvpmr import to_elemental_damping, to_global_damping, vpmr

result = vpmr(n=60)
print(to_global_damping(result))
print(to_elemental_damping(result.m, result.s))
```

### Running the tests

```bash
pip install pytest
python -m pytest
```

The test suite stubs `_pyvpmr` when the compiled extension is unavailable, so the API-level tests still run.
Numerical tests are skipped automatically in that case.

## Command-line interface

```text
Usage: vpmr [options]

Options:

    -n, --max-terms             <int>     number of terms (default: 20)
    -c, --max-exponent          <int>     maximum exponent (default: 4)
    -d, --precision-bits        <int>     number of precision bits (default: automatic)
    -q, --quadrature-order      <int>     quadrature order (default: 500)
    -m, --precision-multiplier  <float>   precision multiplier (default: 1.05)
    -e, --tolerance             <float>   tolerance (default: 1E-8)
    -k, --kernel                <string>  file name of kernel function (default uses: exp(-t*t/4))
        --no-omit                         do not omit trivial terms
    -s, --singular-values                 print singular values
    -w, --weights                         print weights
    -h, --help                            print this help message
```

The standalone binary reads kernel expressions from a file with `-k`, while the Python API accepts the expression string directly.

### Choosing the precision

The automatic estimate starts from $n$ and reserves enough bits for the largest combinatorial coefficient:

$$
4n+\log_2 C(4n,2n).
$$

The implementation applies an effective multiplier of $\max(1.5,m)$ and enforces a 64-bit minimum.
Passing `d=0` selects the automatic value; explicit values below the estimate are raised to it, and values at or below the estimate trigger a warning.

## Examples

### Default kernel

The default kernel is `exp(-t^2/4)`:

```bash
./vpmr -n 30
```

<details>
<summary><strong>Show sample output</strong></summary>

```text
Using the following parameters:
       terms = 30.
    exponent = 4.
   precision = 355.
 quad. order = 500.
  multiplier = 1.0500e+00.
   tolerance = 1.0000e-08.
      kernel = exp(-t*t/4).

[1/6] Computing weights... [60/60]
[2/6] Solving Lyapunov equation...
[3/6] Solving SVD...
[4/6] Transforming (P=+11)...
[5/6] Solving eigen decomposition...
[6/6] Done with 11 final terms.

M = 
+2.3132795624027843e+01+2.4922383935806541e-107j
-1.1577262084341791e+01+1.2090452276583802e+01j
-1.1577262084341791e+01-1.2090452276583802e+01j
-1.5851302320725189e-01-6.1693935774113049e+00j
-1.5851302320725189e-01+6.1693935774113049e+00j
+7.3529608789080758e-01+7.5750401981444826e-01j
+7.3529608789080758e-01-7.5750401981444826e-01j
-6.6807894973445789e-02+1.0261046127616165e-02j
-6.6807894973445789e-02-1.0261046127616165e-02j
+8.8910267130166227e-04+2.2917413353544907e-04j
+8.8910267130166227e-04-2.2917413353544907e-04j
S = 
+2.0729003493223046e+00-0.0000000000000000e+00j
+2.0678102376264844e+00+5.6013827527099969e-01j
+2.0678102376264844e+00-5.6013827527099969e-01j
+2.0525987009658504e+00+1.1331825286710235e+00j
+2.0525987009658504e+00-1.1331825286710235e+00j
+2.0268328442850030e+00+1.7349515655325254e+00j
+2.0268328442850030e+00-1.7349515655325254e+00j
+1.9884208893185553e+00-2.3916428623487698e+00j
+1.9884208893185553e+00+2.3916428623487698e+00j
+1.9308657198606518e+00-3.1676394099761902e+00j
+1.9308657198606518e+00+3.1676394099761902e+00j

Running time: 494 ms.
```

</details>

![exp(-t^2/4)](resource/example.png)

### Arbitrary kernel

Provide the kernel in a text file as a function of `t`.
Expressions are parsed with [exprtk](https://www.partow.net/programming/exprtk/) — see its documentation for the supported syntax.

For example, to approximate `exp(-t^2/10)`, create `kernel.txt`:

```text
exp(-t*t/10)
```

```bash
echo "exp(-t*t/10)" > kernel.txt
./vpmr -n 40 -c 10 -k kernel.txt -e 1e-12
```

![exp(-t^2/10)](resource/arbitrary.png)

## Performance

Most of the algorithm is parallelized with TBB, including quadrature, moment generation, and Lyapunov assembly.
Large problems switch to a randomized SVD and fall back to the dense solver when randomization would not pay off.
Below is a typical profile on an i7-10750H with `./vpmr -n 80`:

![profiling](resource/profile.png)

## Building from source

> [!WARNING]
> The application relies on Eigen and exprtk, which use templates heavily.
> Compilation takes minutes and around 2 GB of memory.
> Install `gmp`, `mpfr`, and `tbb` first.

### Windows

Use [MSYS2](https://www.msys2.org/), or follow the Linux instructions below with WSL.

```bash
# install necessary packages
pacman -S git mingw-w64-x86_64-cmake mingw-w64-x86_64-tbb mingw-w64-x86_64-gcc mingw-w64-x86_64-ninja mingw-w64-x86_64-gmp mingw-w64-x86_64-mpfr
# clone the repository
git clone --recurse-submodules --depth 1 https://github.com/TLCFEM/vpmr.git
cd vpmr
# apply patch to enable parallel evaluation of some loops in SVD
cd eigen && git apply --ignore-space-change --ignore-whitespace ../parallelize.patch && cd ..
# configure and compile
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Pass `-DUSE_PYTHON3=OFF` to build only the CLI.

### Linux

The following is based on Fedora:

```bash
sudo dnf install gcc g++ cmake git tbb-devel mpfr-devel gmp-devel -y
git clone --recurse-submodules --depth 1 https://github.com/TLCFEM/vpmr.git
cd vpmr
cd eigen && git apply --ignore-space-change --ignore-whitespace ../parallelize.patch && cd ..
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j "$(nproc)"
```

Pass `-DUSE_PYTHON3=OFF` to build only the CLI.

### Python package from source

Install Python 3.11+ with development headers and the system libraries above, then build the binding with `pip`:

```bash
git clone --recurse-submodules --depth 1 https://github.com/TLCFEM/vpmr.git
cd vpmr
cd eigen && git apply --ignore-space-change --ignore-whitespace ../parallelize.patch && cd ..
pip install .
```

The build uses `pybind11` from the Python build environment and produces the `_pyvpmr` extension.

## Contributing

Contributions are welcome!
Help is especially wanted with:

- [ ] **Faster SVD fallback** — randomized SVD now covers large Hankel matrices, but the dense fallback and range search still dominate the largest cases
- [ ] **Alternative integration** — currently only Gauss-Legendre quadrature is available

Open an [issue](https://github.com/TLCFEM/vpmr/issues) to discuss ideas, or submit a pull request.

## License & citation

Licensed under [GPL-3.0-or-later](https://www.gnu.org/licenses/gpl-3.0.en.html).

If VPMR is useful in your work, please cite the [reference paper](https://doi.org/10.1007/s10915-022-01999-1) and archive [10.5281/zenodo.7770193](https://doi.org/10.5281/zenodo.7770193).

<div align="center">

**[⬆ Back to top](#vpmr)**

</div>
