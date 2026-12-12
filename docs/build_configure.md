# Configure speed on this workstation

Measured 2026-12-12 on the fork (MSVC 19.44, CMake + Visual Studio 17 generator,
MFEM 4.9.1 prebuilt at `F:/dev/mfem/build`, deps pre-installed in
`F:/dev/vcpkg/installed/x64-windows`).

| Configure | Wall time |
|---|---|
| `find_package(mfem)` alone, prebuilt MFEM, no toolchain | **14 s** |
| Same 2-file probe **with** the vcpkg toolchain | **> 583 s** (killed, still detecting compiler features) |
| Full project, **no** vcpkg toolchain, `CMAKE_PREFIX_PATH` to the installed tree | **108 s** (cold), **65 s** (re-run) |
| Full project **with** the vcpkg toolchain (`build/`) | **698 s, 922 s, 1251 s** (three runs) |

The MFEM package config does run `find_dependency(CUDAToolkit)` whenever MFEM
was built with CUDA (`F:/dev/mfem/build/mfemConfig.cmake:116`), but that is
*not* the cost: the MFEM-only probe above includes it and finishes in 14 s.
The cost is **measured on the vcpkg toolchain path**: the same probe with the
toolchain does not finish in ten minutes, and the full project is 11-19x slower
with it than without. The exact mechanism was not isolated beyond that (it
re-runs compiler checks and resolves every package, and its PowerShell
machinery is visible in the process list while it runs).

## Recommended command (pre-installed deps)

```powershell
cmake -B build -DCMAKE_PREFIX_PATH=F:/dev/vcpkg/installed/x64-windows -DVIENNAPS_BUILD_TESTS=ON
```

This is enough on this machine: `CMakeLists.txt` already hardcodes the MFEM
path, the vcpkg ZLIB/`VTK` locations and the SUNDIALS install
(`F:/dev/sundials_build/install`), and the configure log confirms the same
capabilities as the toolchain variant:

```
-- [ViennaPS] Found MFEM 4.9.1 for multiphysics fields at f:/dev/mfem/build
-- [ViennaPS] MFEM built with CUDA support; CUDAToolkit probe skipped (VIENNAPS_USE_GPU=OFF)
-- [ViennaPS] Found SUNDIALS for time integration
-- [ViennaPS] Using system VTK 9.3.20231030
-- [ViennaPS] Applied ViennaRay OpenMP reduction patch (MSVC libomp 'OMP: Error #132')
```

Add `-DVIENNAPS_BUILD_EXAMPLES=ON` when examples are needed; every other
option from the documented build command still applies.

## When the toolchain is still the right choice

- `VCPKG_MANIFEST_INSTALL=ON`, i.e. vcpkg builds the `vcpkg.json` dependencies
  from scratch (clean-room machines, CI images).
- A machine where the dependency tree lives somewhere the toolchain computes
  but `CMAKE_PREFIX_PATH` does not cover.
- Building against a vcpkg triplet other than `x64-windows`.

In all three cases the toolchain is what supplies the triplet and the
`installed/` layout, and the slower configure is the price of that.

## Switching an existing build directory

The generator files are tied to the configure that produced them. To move an
existing tree from the toolchain to the prefix-path variant, delete the build
directory (or at least its `CMakeCache.txt` and `CMakeFiles/`) and configure
fresh; an in-place reconfigure keeps the old toolchain cache entries. A fresh
directory then needs one full rebuild, which is the usual cost.

## Residual items

- `find_dependency(CUDAToolkit)` in MFEM's package config still runs when
  `VIENNAPS_USE_GPU=ON`; that path is unchanged and appropriate there.
- If a future dependency starts relying on a variable only the vcpkg toolchain
  defines, the fast command will fail at configure time with a normal
  `find_package` error, not silently.

## Runtime DLLs (fast configure)

The vcpkg toolchain also stages runtime DLLs next to the executables
(applocal). Without the toolchain that step is absent, so a test that links
MFEM/Sundials/VTK aborts at load with `0xc0000135`
(STATUS_DLL_NOT_FOUND). Measured on the five MFEM tests (`testDiffusion`,
`testImplantDamageCoupling`, `testFlashAnneal`,
`testDiffusionProcessModel`, `domain`).

Remedy: put the runtime directories on the search path when running, or copy
the DLLs once next to the test executables:

```powershell
$env:PATH = "F:/dev/vcpkg/installed/x64-windows/bin;F:/dev/mfem/build;F:/dev/sundials_build/install/bin;$env:PATH"
ctest -E "Benchmark|Performance" --test-dir build -C Release
```

MFEM was built with MPI (`MFEM_USE_MPI`), so **`msmpi.dll` is also
required**, and it is not part of the vcpkg-installed tree on this machine.
The toolchain-configured tree already has a copy at `build/tests/msmpi.dll`:
copy it next to the fast tree's executables (`build/tests/`). Verified
2026-12-12: PATH alone still failed for those five tests; after copying
`msmpi.dll`, the whole suite was 45/45 in 43.6 s.

`tests/CMakeLists.txt` now stages `msmpi.dll` automatically: it searches
`VIENNAPS_MSMPI_DLL` (cache path), the Microsoft MPI install directories and
a copy left in `build/tests`, and copies the file next to the test
executables as a `POST_BUILD` step of `ViennaPS_Tests`. The configure log
prints `[ViennaPS] Staging msmpi.dll for the test executables`; when MFEM is
MPI-enabled and no copy is found it warns with the
`-DVIENNAPS_MSMPI_DLL=<path>` remedy instead of failing.

Verified 2026-12-12 in a prefix-path tree with the hand-copied DLL deleted:
configure 67 s printed the staging line, the build placed `msmpi.dll` in
`build/tests`, and the suite ran 45/45.
