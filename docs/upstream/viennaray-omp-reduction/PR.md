# Fix `OMP: Error #132` abort under MSVC /openmp:llvm by avoiding a `reduction` clause on the split `parallel` region in `TraceKernel::apply()`

## Problem

`TraceKernel::apply()` (include/viennaray/rayTraceKernel.hpp) places a `reduction(+ : ...)` clause with nine `size_t` counters on a **split** `#pragma omp parallel` region — the work loop inside it is a bare `#pragma omp for schedule(guided, 64)`, not a fused `parallel for`. On Windows with MSVC's LLVM-based OpenMP runtime (`/openmp:llvm`, `libomp140.dll`), the reduction finalization mis-identifies every thread in the team and the process aborts:

```
OMP: Error #132: Thread identifier invalid
```

Exit code: **3** (process abort, not a ViennaRay exception). The error appears as soon as the team actually spans all hardware threads (e.g. 24 logical cores). It is not visible on Linux/GCC or on MSVC with the default (`/openmp:llvm` off, i.e. vcomp) runtime, and the previous 4.3.1 kernel structure did not trigger it.

## Minimal evidence

| Configuration | Result |
|---|---|
| Pristine ViennaRay @ v4.5.0 (7a8b17fb) + MSVC `/openmp:llvm`, 24 threads | `OMP: Error #132`, exit 3 (fluxEngines and others) |
| Same + this patch (no `reduction` clause, explicit aggregation) | exit 0, correct statistics |
| ViennaRay 4.3.1, same toolchain | passes |
| Standalone OpenMP probes: fused `parallel for` + 9 `size_t` reductions + guided; split region; nested regions; entry from a foreign `std::thread`; concurrent teams; trip counts 5..200000 | all pass — libomp itself is healthy for ordinary usage |
| Removing only the `reduction` clause from the kernel | fixes it |
| `OMP_THREAD_LIMIT<=16` or `KMP_DEVICE_THREAD_LIMIT=1` | works around it |
| `OMP_NUM_THREADS=1` or `4` | does **not** fix it (team size alone is not the trigger; the *thread identifiers used during reduction finalization* are) |

A standalone libomp repro could **not** be reduced: every minimal probe passes. ViennaRay's kernel is, as far as we can tell, the reproducer — which is why the fix lives here.

## Why the reduction clause, not libomp

The bug only shows when libomp executes the reduction finalization for this particular region (split `parallel` + nested `omp for` + nine 8-byte reductions + guided scheduling + a large team). Independent probes of each ingredient pass; the combination aborts. Rather than wait for a runtime fix, the kernel can compute identical results without a reduction clause at all, which is both trivially portable and (marginally) faster — no runtime lock step in the finalization.

## What the patch changes

One file: `include/viennaray/rayTraceKernel.hpp`.

1. Adds a small local `struct ThreadStats` with the nine counters and a `std::vector<ThreadStats> threadCounters(numThreads)` allocated before the parallel region.
2. Drops the `reduction(+ : ...)` clause; the region stays `#pragma omp parallel shared(threadLocalData, threadCounters)`.
3. Each thread zeroes its own local counters (`#ifdef _OPENMP`, alongside `threadID`) and stores them into `threadCounters[threadID]` at the end of the region.
4. After the region, the master thread sums the per-thread stats into the existing outer counters.

Semantics are identical to the `reduction` clause (sum), no atomics, no locks, no change to the loop schedule or RNG seeding. `#pragma omp critical` sections around per-thread data merging are untouched.

## Risk / verification

- **Behaviour:** pure counter aggregation; results are bit-identical to the reduction semantics (integer sum). No atomics added.
- **Verified with the patch applied:**
  - Upstream `fluxEngines` example builds and exits 0 under the failing toolchain (MSVC 2022, `/openmp:llvm`, 24 logical cores).
  - A downstream consumer's full 45-test suite (ViennaPS with ViennaRay 4.5.0 as dependency) is green; the six tests that previously aborted with exit 3 (`cpuDiskEngine`, `fluxEngines`, `multiParticleProcess`, `process`, `rngSeed`, `singleParticleProcess`) all pass.
- **Portability:** plain `std::vector` + loop; compiles identically with GCC/Clang on Linux where the reduction clause worked; the `#ifdef _OPENMP` guards keep the serial path unchanged.
- The patched header is clang-format clean (LLVM style).

## Environment

- Windows 11 (build 26300), x64
- MSVC 2022 (cl 19.4x), `/openmp:llvm` → LLVM OpenMP runtime `libomp140.x86_64.dll`
- ViennaRay 4.5.0, Embree 4.x
