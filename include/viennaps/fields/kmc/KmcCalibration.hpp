#pragma once

/// KmcCalibration — parameter provenance, sweep runner, seed ensembles and
/// CSV reporting for the BKL KMC engine (P0 of the calibration toolchain).
/// Header-only; depends only on the KMC engine headers, no MFEM.
///
/// Toolchain status: P0 (this header) = provenance + sweeps + ensembles +
/// CSV; P1 (KmcValidation.hpp) = analytic validation; P2 (the fit) = NOT
/// implemented. This header contains NO experimental constants: every
/// number a fit consumes must come from a user-supplied CSV whose `source`
/// fields say where it came from.
///
/// PROVENANCE RULE: a rate kind with placeholder == true carries an ENGINE
/// DEFAULT (the KmcParameters in-class initialiser), never a calibrated
/// value. Only KmcParameterProvenance::set() marks a kind as calibrated,
/// and it requires the source (experiment or literature) the value came
/// from. P2 must call mayCalibrate() before touching any data.

#include "KmcAtomisticEngine.hpp"
#include "KmcValidation.hpp" // KmcRateKind, shared with P1

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

namespace viennaps {

/// Provenance of one rate kind's parameter pair (prefactor + barrier).
struct KmcRateProvenance {
  std::string source;      ///< experiment/literature the value came from
  bool placeholder = true; ///< true: engine default, never calibrated
};

/// Per-rate-kind provenance record for one KmcParameters set. Indexed by
/// static_cast<int>(KmcRateKind): Hop, Recomb, Cluster, Dissoc, Attach,
/// Desorb, Twin.
struct KmcParameterProvenance {
  std::array<KmcRateProvenance, 7> byKind;

  /// A record whose every kind is an engine default (the state of freshly
  /// constructed KmcParameters). Not named allPlaceholder() because C++
  /// cannot overload a static member function against the const predicate
  /// of the same name and an empty parameter list.
  static KmcParameterProvenance engineDefaults() { return {}; }

  /// Mark one kind as CALIBRATED, recording where the value came from.
  void set(KmcRateKind kind, std::string source) {
    auto &entry = byKind[static_cast<std::size_t>(kind)];
    entry.source = std::move(source);
    entry.placeholder = false;
  }

  bool isPlaceholder(KmcRateKind kind) const {
    return byKind[static_cast<std::size_t>(kind)].placeholder;
  }

  bool allPlaceholder() const {
    for (const auto &entry : byKind)
      if (!entry.placeholder)
        return false;
    return true;
  }
};

/// Refusal rule for empirical calibration: a kind may only be fitted if it
/// carries a real (non-placeholder) source. P2 (the fit) MUST call this for
/// every rate kind it intends to adjust BEFORE touching any data; false
/// means the kind is an engine default and calibrating on it would
/// fabricate a parameter value.
inline bool mayCalibrate(const KmcParameterProvenance &provenance,
                         KmcRateKind kind) {
  return !provenance.isPlaceholder(kind);
}

/// Prefactor (Hz) backing the selected rate; mirrors kmcActivationEnergy
/// (kept here so the calibration layer does not extend the P1 header).
inline double kmcPrefactor(const KmcParameters &p, KmcRateKind kind) {
  switch (kind) {
  case KmcRateKind::Hop:
    return p.hopPreFactor;
  case KmcRateKind::Recomb:
    return p.recombPreFactor;
  case KmcRateKind::Cluster:
    return p.clusterPreFactor;
  case KmcRateKind::Dissoc:
    return p.dissocPreFactor;
  case KmcRateKind::Attach:
    return p.attachPreFactor;
  case KmcRateKind::Desorb:
    return p.desorbPreFactor;
  case KmcRateKind::Twin:
    return p.twinPreFactor;
  }
  return 0.;
}

/// Name of a rate kind, as written into CSV provenance lines.
inline const char *kmcRateKindName(KmcRateKind kind) {
  switch (kind) {
  case KmcRateKind::Hop:
    return "Hop";
  case KmcRateKind::Recomb:
    return "Recomb";
  case KmcRateKind::Cluster:
    return "Cluster";
  case KmcRateKind::Dissoc:
    return "Dissoc";
  case KmcRateKind::Attach:
    return "Attach";
  case KmcRateKind::Desorb:
    return "Desorb";
  case KmcRateKind::Twin:
    return "Twin";
  }
  return "Unknown";
}

/// One experiment description: engine setup + stop criterion for a sweep.
/// The toggles default to the full-physics configuration (all enabled).
struct KmcSweepPoint {
  double T;              ///< engine temperature [K]; overrides params.T
  int nx, ny, nz;        ///< lattice dimensions [sites]
  long maxSteps;         ///< KMC events per run (engine stops at >= maxSteps)
  double xGe;            ///< Ge mole fraction of the deposited material
  bool diamondNeighbors; ///< diamond (4 body-diagonal) vs cubic (6) hops
  bool recombination = true;
  bool clustering = true;
  bool epitaxy = true;
};

/// Result of one run: engine time, step count and the event counters. The
/// engine has no dedicated hop counter; `hop` is derived as
/// steps - (recomb + cluster + dissoc + deposit + desorb + twin), exact
/// because every step() fires at most one event (the rare sampled
/// zero-rate site fires none and inflates `hop` by one at most).
struct KmcRunObservation {
  unsigned seed = 0;
  double time = 0.; ///< engine time when the run stopped [s]
  long steps = 0;   ///< KMC events fired (engine steps())
  int hop = 0, recomb = 0, cluster = 0, dissoc = 0, deposit = 0, desorb = 0,
      twin = 0;
  int occupied = 0; ///< occupied sites at the end (lattice scan)
};

/// Snapshot one finished engine into an observation (the caller fills
/// `seed`; runEnsemble does). Counters come from the engine accessors,
/// time/steps/occupied from KmcReport::fromEngine — the report adds the
/// occupied-site count, which needs the lattice scan; the report is built
/// from a const reference, nothing is copied.
inline KmcRunObservation observe(KmcAtomisticEngine<double> &eng) {
  KmcRunObservation obs;
  const KmcReport rep = KmcReport::fromEngine(eng);
  obs.time = rep.time;
  obs.steps = rep.steps;
  obs.recomb = eng.recombCount();
  obs.cluster = eng.clusterCount();
  obs.dissoc = eng.dissocCount();
  obs.deposit = eng.depositCount();
  obs.desorb = eng.desorbCount();
  obs.twin = eng.twinCount();
  obs.hop =
      static_cast<int>(obs.steps) - (obs.recomb + obs.cluster + obs.dissoc +
                                     obs.deposit + obs.desorb + obs.twin);
  obs.occupied = rep.occupied;
  return obs;
}

/// Run one seed ensemble for a sweep point: one engine per seed
/// (seed = seedBase + s, s = 0..seeds-1), each on a fresh lattice seeded
/// with a full Si floor at k=0 (the substrate; with the default
/// minCoordination 1 the empty sites at k=1 become the deposit candidates,
/// and an unseeded lattice would have an empty event list). Each run steps
/// until steps() >= point.maxSteps (or until the total event rate hits
/// zero, whichever first). The sweep point is authoritative for T (it
/// overrides params.T) so one fixed parameter set can sweep temperature.
///
/// `provenance` is accepted so the sweep and its CSV report share one
/// record; the runner does not gate on it — sweeping on engine defaults is
/// legitimate, only P2 calibration must refuse placeholders (mayCalibrate).
/// Deterministic: identical arguments produce identical observations.
inline std::vector<KmcRunObservation>
runEnsemble(const KmcParameters &params,
            const KmcParameterProvenance &provenance,
            const KmcSweepPoint &point, int seeds, unsigned seedBase) {
  (void)provenance; // caller-side record; see comment above
  std::vector<KmcRunObservation> runs;
  runs.reserve(seeds > 0 ? static_cast<std::size_t>(seeds) : 0u);
  for (int s = 0; s < seeds; ++s) {
    KmcLattice lat;
    lat.resize(point.nx, point.ny, point.nz);
    for (int i = 0; i < lat.nx(); ++i)
      for (int j = 0; j < lat.ny(); ++j) {
        auto &site = lat.at(i, j, 0);
        site.occupied = true;
        site.species = KmcSi;
      }
    KmcParameters runParams = params;
    runParams.T = point.T;
    KmcAtomisticEngine<double> eng(seedBase + static_cast<unsigned>(s));
    eng.setLattice(std::move(lat));
    eng.setParameters(runParams);
    eng.setGeFraction(point.xGe);
    eng.setDiamondNeighbors(point.diamondNeighbors);
    eng.setRecombinationEnabled(point.recombination);
    eng.setClusteringEnabled(point.clustering);
    eng.setEpitaxyEnabled(point.epitaxy);
    while (eng.steps() < point.maxSteps)
      if (!eng.step()) // total event rate hit zero; the run cannot advance
        break;
    KmcRunObservation obs = observe(eng);
    obs.seed = seedBase + static_cast<unsigned>(s);
    runs.push_back(obs);
  }
  return runs;
}

/// Mean, sample standard deviation and standard error of one observable.
/// Definitions: mean = (1/N) * sum x_i; std = sqrt(sum (x_i - mean)^2 /
/// (N - 1)) — the Bessel-corrected (unbiased-variance) sample estimator,
/// computed via the sum/sum2 identity with a round-off clamp at zero;
/// sem = std / sqrt(N) — the standard error of the mean, the error bar a
/// fit (P2) should attach to the ensemble mean. N = 0 -> zeros; N = 1 ->
/// mean only (no spread is estimable from a single run).
struct KmcObservableStats {
  double mean = 0., std = 0., sem = 0.;
};

/// Ensemble statistics per observable. `time` is included because with a
/// fixed step budget it is the Arrhenius-sensitive observable (all event
/// rates scale with T); the event counts scale with their share of the
/// total rate instead.
struct KmcEnsembleStats {
  KmcObservableStats time, hop, recomb, cluster, dissoc, deposit, desorb, twin;
};

namespace detail {
/// One-pass accumulator for a single observable selected by `get`.
template <class Getter>
inline KmcObservableStats
observableStats(const std::vector<KmcRunObservation> &runs, Getter get) {
  const double n = static_cast<double>(runs.size());
  if (runs.empty())
    return {};
  double sum = 0., sum2 = 0.;
  for (const auto &run : runs) {
    const double x = static_cast<double>(get(run));
    sum += x;
    sum2 += x * x;
  }
  KmcObservableStats s;
  s.mean = sum / n;
  double variance = 0.;
  if (runs.size() > 1) // Bessel correction; the identity can go slightly
    variance =
        std::max(0., (sum2 - n * s.mean * s.mean) / (n - 1.)); // negative
  s.std = std::sqrt(variance);
  s.sem = runs.size() > 1 ? s.std / std::sqrt(n) : 0.;
  return s;
}
} // namespace detail

/// Mean / sample std / sem of every observable over one seed ensemble.
inline KmcEnsembleStats
ensembleStats(const std::vector<KmcRunObservation> &runs) {
  KmcEnsembleStats st;
  st.time = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.time; });
  st.hop = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.hop; });
  st.recomb = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.recomb; });
  st.cluster = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.cluster; });
  st.dissoc = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.dissoc; });
  st.deposit = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.deposit; });
  st.desorb = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.desorb; });
  st.twin = detail::observableStats(
      runs, [](const KmcRunObservation &r) { return r.twin; });
  return st;
}

/// Write one sweep to a CSV file. Layout: comment lines (starting with
/// '#') may precede the header line; exactly one data row per run; the
/// provenance lines are appended after the rows. Doubles are written with
/// setprecision(17) (max_digits10 for double) so values round-trip.
///   # T,nx,ny,nz,maxSteps,xGe,diamond,seed,time,steps,hop,recomb,cluster,
///     dissoc,deposit,desorb,twin,occupied          (single header line)
///   <one row per run, same column order>
///   # params <Kind> prefactor=<..> barrier=<..>    (active parameter set)
///   # provenance <Kind>=<source>|<1 placeholder, 0 calibrated>
/// A '|' or newline inside a source string would break the provenance
/// format; sources are plain identifiers by convention. Returns false if
/// the file could not be written.
inline bool writeSweepCsv(const std::string &path, const KmcSweepPoint &point,
                          const KmcParameters &params,
                          const KmcParameterProvenance &provenance,
                          const std::vector<KmcRunObservation> &runs) {
  std::ofstream os(path);
  if (!os)
    return false;
  os << std::setprecision(17);
  os << "# KMC calibration sweep (P0, KmcCalibration.hpp); '#' lines are "
        "comments. T is the engine temperature [K].\n";
  os << "# T,nx,ny,nz,maxSteps,xGe,diamond,seed,time,steps,hop,recomb,cluster,"
        "dissoc,deposit,desorb,twin,occupied\n";
  for (const auto &run : runs) {
    os << point.T << ',' << point.nx << ',' << point.ny << ',' << point.nz
       << ',' << point.maxSteps << ',' << point.xGe << ','
       << (point.diamondNeighbors ? 1 : 0) << ',' << run.seed << ',' << run.time
       << ',' << run.steps << ',' << run.hop << ',' << run.recomb << ','
       << run.cluster << ',' << run.dissoc << ',' << run.deposit << ','
       << run.desorb << ',' << run.twin << ',' << run.occupied << '\n';
  }
  for (int k = 0; k < 7; ++k) {
    const auto kind = static_cast<KmcRateKind>(k);
    os << "# params " << kmcRateKindName(kind)
       << " prefactor=" << kmcPrefactor(params, kind)
       << " barrier=" << kmcActivationEnergy(params, kind) << '\n';
  }
  for (int k = 0; k < 7; ++k) {
    const auto kind = static_cast<KmcRateKind>(k);
    os << "# provenance " << kmcRateKindName(kind) << '='
       << provenance.byKind[static_cast<std::size_t>(kind)].source << '|'
       << (provenance.byKind[static_cast<std::size_t>(kind)].placeholder ? 1
                                                                         : 0)
       << '\n';
  }
  os.close();
  return os.good();
}

} // namespace viennaps
