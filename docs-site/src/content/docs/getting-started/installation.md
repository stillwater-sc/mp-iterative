---
title: Installation
description: How to build mp-iterative and integrate it into your project
---

mp-iterative is a header-only C++20 library. Its two dependencies,
[MTL5](https://github.com/stillwater-sc/mtl5) (linear algebra) and
[Universal](https://github.com/stillwater-sc/universal) (number types), are
header-only too. CMake first looks for installed copies with `find_package`,
and fetches whatever it does not find from GitHub with FetchContent, so you do
not need to install them separately.

## Requirements

| Requirement | Minimum version |
|-------------|----------------|
| C++ standard | C++20 |
| CMake | 3.22 |
| MTL5 (when installed) | 5.27 |

CI builds with MSVC, GCC, Clang and Apple Clang.

## Clone and build

```bash
git clone https://github.com/stillwater-sc/mp-iterative.git
cd mp-iterative

cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Run the tests

```bash
ctest --test-dir build --output-on-failure
```

## Build options

| Option | Default | Builds |
|--------|---------|--------|
| `MPITERATIVE_BUILD_APPLICATIONS` | ON | the demonstration programs under `applications/` |
| `MPITERATIVE_BUILD_TESTS` | ON | the tests under `tests/` |
| `MPITERATIVE_BUILD_BENCHMARKS` | OFF | the measurement drivers under `benchmarks/` |

The benchmarks are measurement drivers, not CI gates, so they are off by
default to keep a normal build fast.

## Use local MTL5 and Universal checkouts

To build against local checkouts instead of fetching from GitHub, point
FetchContent at them:

```bash
cmake -B build \
  -DFETCHCONTENT_SOURCE_DIR_MTL5=../mtl5 \
  -DFETCHCONTENT_SOURCE_DIR_UNIVERSAL=../universal
```

These variables apply only on the FetchContent path. If `find_package` finds an
installed MTL5 or Universal, the installed copy takes precedence. Add
`-DCMAKE_DISABLE_FIND_PACKAGE_MTL5=ON -DCMAKE_DISABLE_FIND_PACKAGE_universal=ON`
to make CMake use the checkouts.

