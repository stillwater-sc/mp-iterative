# CLAUDE.md

Guidance for Claude Code (claude.ai/code) when working in this repository.

## Project Overview

mp-iterative is the **integration layer** for mixed-precision iterative methods.
It composes two header-only sister libraries:

- [MTL5](https://github.com/stillwater-sc/mtl5) — C++20 linear algebra.
- [Universal](https://github.com/stillwater-sc/universal) — parameterized number
  systems (`cfloat`, `posit`, ...).

**Architectural rule:** MTL5 is the general linear-algebra layer and MUST NOT
depend on Universal. All MTL5 + Universal coupling lives here in mp-iterative.

## Build Commands

```bash
# Dependencies are pulled automatically via FetchContent.
cmake -B build -DCMAKE_BUILD_TYPE=Release -Wno-dev
cmake --build build -j
ctest --test-dir build --output-on-failure

# Use local sister checkouts instead of fetching from GitHub:
cmake -B build -DFETCHCONTENT_SOURCE_DIR_MTL5=../mtl5 \
               -DFETCHCONTENT_SOURCE_DIR_UNIVERSAL=../universal
```

## Architecture

- Header-only composition under `include/sw/mp_iterative/`. Namespace:
  `sw::mp_iterative`.
- CMake: INTERFACE library `sw::mp_iterative` linking MTL5 + Universal. Options:
  `MPITERATIVE_BUILD_APPLICATIONS`, `MPITERATIVE_BUILD_TESTS`.
- `applications/` and `tests/` are organized by iterative-method category, in
  this order: `stationary/` (Jacobi, Gauss-Seidel, SOR), `krylov/` (CG,
  BiCGSTAB, GMRES, ...), `multigrid/`.
- `applications/` — demonstration programs (each its own CMakeLists).
- `tests/` — lightweight self-checking executables (no external framework);
  register with `mpiterative_add_test`.
- `docs/roadmap.md` — milestones and known integration work.

### Documentation Site Architecture

The docs site (`docs-site/`) is an Astro/Starlight site deployed to GitHub Pages
(https://stillwater-sc.github.io/mp-iterative/).

**CRITICAL RULE: `docs-site/src/content/docs/` is 100% GENERATED — NEVER write or edit files there.**

All documentation content lives in `docs/`:

- `docs/site/` — Starlight-specific MDX pages (the splash landing page, etc.)
- `docs/getting-started/` — Installation, quick start
- `docs/benchmarks-stationary.md` — the stationary methods study (`/stationary/characterization/`)
- `docs/roadmap.md` — milestones (`/roadmap/milestones/`)
- `docs/img/` — Images (copied to `docs-site/public/img/`)
- `docs/sessions/` — working logs, NOT published

The build pipeline (`npm run build` in `docs-site/`):
1. `sync-content.mjs` wipes `src/content/docs/` and `public/img/` (the tracked `public/favicon.svg` stays)
2. Copies `docs/site/*.mdx` verbatim (already have frontmatter; an `editUrl` is added if missing)
3. Transforms `docs/**/*.md` → adds YAML frontmatter from H1 and an `editUrl`, rewrites links/images
4. Copies `docs/img/` → `public/img/`
5. Astro builds the static site from the generated content

To add a new doc page:
1. Write the `.md` file in `docs/<category>/` (pure markdown, H1 heading, no frontmatter needed)
2. Add the mapping to `FILE_MAP` in `docs-site/sync-content.mjs`
3. If it's a new sidebar section, add to `sidebar` in `docs-site/astro.config.mjs`

Math is KaTeX (`$...$`, `$$...$$`). Link between pages with relative `.md`
paths; the sync rewrites them to site URLs.

```bash
# Preview locally
cd docs-site && npm install && npm run dev
```

## Conventions

- C++20, header-only. Match the sister repos (mtl5, mp-spice) for style and
  CMake structure.
- Conventional Commits. Feature branches + PRs to `main`; CI must pass.
- Never commit build artifacts or downloaded matrices.
