# KMC calibration toolchain (P0 / P1 / P2)

The BKL KMC engine (`fields/kmc/`) is calibrated in three stages. Each stage
lives in one header; none of them contains experimental constants — every
empirical number enters through a user-supplied CSV (P0's output format) or
through provenance-marked parameters.

| Stage | Header | Content | Status |
|---|---|---|---|
| P0 — provenance, sweeps, ensembles, CSV | `include/viennaps/fields/kmc/KmcCalibration.hpp` | parameter provenance, `runEnsemble`, `ensembleStats`, `writeSweepCsv`, the calibration refusal rule | **this change** |
| P1 — analytic validation | `include/viennaps/fields/kmc/KmcValidation.hpp` | Arrhenius ratio identity, random-walk diffusivity, event-list rate multiplicity; every target analytic | done |
| P2 — the fit | — | fits calibrated values to user data, gated by `mayCalibrate` | not implemented |

## Provenance rule

`KmcParameterProvenance` records, per `KmcRateKind` (Hop, Recomb, Cluster,
Dissoc, Attach, Desorb, Twin), where the backing parameter pair
(prefactor + barrier) came from:

> **A value with `placeholder == true` is an engine default (the
> `KmcParameters` in-class initialiser), never a calibrated one.**

Only `KmcParameterProvenance::set(kind, source)` marks a kind calibrated,
and it requires the source (experiment or literature) the value came from.
Freshly constructed `KmcParameters` are placeholders everywhere; the record
matching that state is `KmcParameterProvenance::engineDefaults()`. (The
factory is not named `allPlaceholder()` because C++ cannot overload a
static member function against the const predicate of the same name and an
empty parameter list.)

The refusal rule:

```cpp
bool mayCalibrate(const KmcParameterProvenance &provenance, KmcRateKind kind);
```

returns `false` for placeholder kinds. **P2 (the fit) must call
`mayCalibrate()` for every rate kind it intends to adjust before touching
any data**; calibrating a placeholder would fabricate a parameter value.

## CSV schema

`writeSweepCsv(path, point, params, provenance, runs)` writes one sweep:
comment lines start with `#`; the first non-comment line is the header;
then exactly one data row per run; then the parameter echo and the
provenance lines. Doubles are written with `setprecision(17)`
(`max_digits10` for `double`) so values round-trip.

```
# T,nx,ny,nz,maxSteps,xGe,diamond,seed,time,steps,hop,recomb,cluster,dissoc,deposit,desorb,twin,occupied
<one row per run, same column order>
# params <Kind> prefactor=<Hz> barrier=<eV>      (the active parameter set, 7 lines)
# provenance <Kind>=<source>|<1 placeholder, 0 calibrated>   (7 lines)
```

- `T` is the engine temperature in K (the sweep point overrides
  `params.T`), `diamond` is 0/1 for the neighbour mode, `seed` is the
  per-run RNG seed (`seedBase + s`).
- `time` is the engine time when the run stopped (seconds), `steps` the
  KMC events fired, the following columns the event counts, `occupied` the
  occupied sites at the end.
- `hop` is derived as `steps - (recomb + cluster + dissoc + deposit +
  desorb + twin)`; the engine counts all events in `steps()` and has no
  dedicated hop counter, and every `step()` fires at most one event.
- A `|` or newline inside a `source` string would break the provenance
  format; sources are plain identifiers by convention.

## Running a sweep

```cpp
using namespace viennaps;

KmcParameters params;                 // engine defaults (all placeholder)
KmcParameterProvenance provenance = KmcParameterProvenance::engineDefaults();
// provenance.set(KmcRateKind::Attach, "experiment A");  // mark calibrated kinds

KmcSweepPoint point;
point.T = 1273.0;                    // sweep point is authoritative for T
point.nx = point.ny = point.nz = 8;
point.maxSteps = 200;                // KMC events per run
point.xGe = 0.0;
point.diamondNeighbors = true;
// point.recombination / point.clustering / point.epitaxy default to true

auto runs = runEnsemble(params, provenance, point, /*seeds=*/8, /*seedBase=*/900);
KmcEnsembleStats stats = ensembleStats(runs);   // mean / sample std / sem
writeSweepCsv("kmc_sweep.csv", point, params, provenance, runs);
```

`runEnsemble` builds one `KmcAtomisticEngine<double>` per seed on a fresh
lattice seeded with a full Si floor at k=0 (the substrate; the empty sites
at k=1 become the deposit candidates, and an unseeded lattice would have an
empty event list). Each run steps until `steps() >= point.maxSteps` or the
total event rate hits zero. It is deterministic: identical arguments
reproduce identical observations, so a fit can re-derive any row.

`ensembleStats` returns, per observable (`time`, `hop`, `recomb`,
`cluster`, `dissoc`, `deposit`, `desorb`, `twin`), the arithmetic mean, the
Bessel-corrected sample standard deviation, and the standard error of the
mean (`std / sqrt(N)`) — the error bar a fit should attach to an ensemble
mean. Note that with a fixed step budget the event counts scale with their
share of the total event rate, not with their rates; `time` is the
Arrhenius-sensitive observable in that setup.

The tool contains **no experimental constants**. Fitting (P2) requires a
user-supplied CSV in the schema above whose `source` fields say where each
value came from; kinds left as placeholders are refused by `mayCalibrate`.

## Tests

`tests/diffusion/testKmcEpitaxy.cpp` Test 12 exercises the whole P0 layer:
provenance/refusal, sweep determinism, ensemble statistics with error
bars, the CSV round-trip, and a controlled temperature-trend experiment
(desorption switched off; the default-parameter sweep is written to
`kmc_sweep_p0.csv` as reported data).
