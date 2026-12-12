# ViennaRay upstream report: MSVC `/openmp:llvm` abort in `TraceKernel::apply()`

Status: **not yet filed upstream**. Prepared 2026-12-11 while fixing the six
failing ray-tracing tests in this fork.

| File | Purpose |
|---|---|
| `PR.md` | Pull-request description for `ViennaTools/ViennaRay`. |
| `ISSUE.md` | Short bug report, usable on its own if the PR is not accepted. |
| `0001-raytracekernel-avoid-omp-reduction-clause.patch` | The patch. One file, `include/viennaray/rayTraceKernel.hpp`, 39 insertions / 4 deletions. |

## Validation done here

- Cloned upstream at tag `v4.5.0` (`82b7034`): the target header's blob is
  `6819acb`, identical to the `index` line of the patch, so the patch applies
  to the released file.
- `git apply --check --ignore-whitespace` then `git apply`: succeeds;
  `git diff --stat` reports exactly one file changed.
- The upstream file is clang-format clean (LLVM style) before and after the
  patch.
- Behavioural evidence from this fork: with the patch, the six previously
  aborting tests pass and the full suite is green; without it, every
  participating thread prints `OMP: Error #132: Thread identifier invalid`
  and the process exits 3.

## Why this fork carries the patch locally

`cmake/viennaray.cmake` applies the patch at configure time (idempotent, with a
`threadCounters` marker check) because the fork links Release MSVC builds
against `libomp140`. When upstream carries the fix, delete
`cmake/patches/viennaray-4.5.0-omp-reduction.patch`, delete
`cmake/viennaray.cmake`, and remove its `include(...)` and call from
`CMakeLists.txt`.
