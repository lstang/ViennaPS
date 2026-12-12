# [OpenMP] `OMP: Error #132: Thread identifier invalid` abort with MSVC `/openmp:llvm` in `TraceKernel::apply()`

## Symptom

Any ViennaRay 4.5.0 application built with MSVC and the LLVM OpenMP runtime (`/openmp:llvm`, `libomp140.x86_64.dll`) aborts during `TraceKernel::apply()`:

```
OMP: Error #132: Thread identifier invalid
```

Process exit code **3**. Reproduces when the OpenMP team spans all hardware threads (e.g. 24 logical cores). Affects, among others, the `fluxEngines`, `process`, `rngSeed`, `singleParticleProcess`, `multiParticleProcess`, `cpuDiskEngine` examples/tests of a downstream consumer.

## Environment / toolchain

- Windows 11 x64, MSVC 2022, `/openmp:llvm` (LLVM libomp runtime, `libomp140.x86_64.dll`)
- ViennaRay 4.5.0 (commit 7a8b17fb), Embree 4
- Not reproducible with GCC/Clang on Linux, or ViennaRay 4.3.1 on the same toolchain

## Repro

Build any example that traces rays (e.g. `examples/fluxEngines`) with `/openmp:llvm` on a many-core Windows machine and run it with the default team size. Alternatively run with `OMP_THREAD_LIMIT=16` (works around it) and without (aborts).

## Evidence

- Pristine v4.5.0 with 24 threads: aborts, exit 3. 4.3.1: passes.
- Standalone libomp probes of every ingredient in isolation pass: fused `parallel for` with nine `size_t` reductions and `schedule(guided)`, split `parallel` region with bare `omp for`, nested regions, entry from a foreign `std::thread`, concurrent teams, trip counts 5..200000. The runtime is healthy for ordinary usage.
- Removing only the `reduction(+ : ...)` clause from the kernel's split `#pragma omp parallel` fixes the abort; results are unchanged.
- `OMP_NUM_THREADS=1/4` does **not** help; `OMP_THREAD_LIMIT<=16` or `KMP_DEVICE_THREAD_LIMIT=1` does — so it is tied to the thread identifiers used during reduction finalization, not to team size per se.
- A standalone repro could not be reduced; the ViennaRay kernel (split parallel region + `omp for guided` + nine 8-byte reductions + large team) is the reproducer.

## Workaround

Do not place a `reduction` clause on the split `parallel` region. Accumulate the counters per thread into a `std::vector<std::array<size_t, 9>>(numThreads)` (indexed by `omp_get_thread_num()`) and sum after the region — identical sum semantics, no atomics, no locks. A candidate patch:

```cpp
// before the region
struct ThreadStats { size_t geoHits = 0, nonGeoHits = 0, particleHits = 0,
    totalTraces = 0, totalBoundaryHits = 0, totalReflections = 0,
    totalBackfaceHits = 0, totalDiskHits = 0, raysTerminated = 0; };
std::vector<ThreadStats> threadCounters(numThreads);

// region: #pragma omp parallel shared(threadLocalData, threadCounters)
//   each thread zeroes local counters, then at the end of the region:
threadCounters[threadID] = { /* nine counters */ };

// after the region
for (const auto &s : threadCounters) { geoHits += s.geoHits; /* ... */ }
```
