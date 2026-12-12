# Multiphysics field layer — user guide

This guide covers `include/viennaps/fields/` and its process-model wrappers.
All names, signatures and paths are taken from the headers as they exist in
this tree.

---

## 1. Orientation: two stacks

Two coexisting stacks live under `viennaps::`. They do not share state.

| | Stack A: profile/1D (MOOSE-style) | Stack B: parallel FEM (MFEM) |
|---|---|---|
| Core classes | `PhysicsField`, `PhysicsKernel`, `SundialsTimeIntegrator` | `DiffusionPhysics`, `DiffusionModel`, `DiffusionEngine` |
| State | Packed 1D profile vectors per species (`PhysicsField`) | `mfem::ParGridFunction` per species on an `mfem::ParMesh` |
| Time integration | `SundialsTimeIntegrator` (CVODE, serial) or explicit `evolve(dt)` | MFEM's native `CVODESolver` (BDF), or implicit-Euler fallback |
| Mesh | Rectilinear depth profile / small MFEM mesh built by `PhysicsField::initMeshFromBounds` | Any `mfem::Mesh`, typically `mfem::Mesh::MakeCartesian2D` or `LevelSetToMeshConverter` |
| Users | `models/psBasicDiffusion.hpp`, `fields/BandLimitedSolver.hpp`, `ProcessOrchestrator.hpp` | `models/psDiffusion.hpp`, `fields/FlashAnnealFlow.hpp`, `fields/ImplantDamageCoupler.hpp` |

`PhysicsKernel<NumericType>` is an abstract hook object: `setup()`,
`computeResidual()`, `addToRHS(...)`, `addToFieldRHS(...)`, `evolve(dt)`.
Kernels are collected into a `std::vector<std::shared_ptr<PhysicsKernel>>`
and driven by `SundialsTimeIntegrator` over the packed `PhysicsField` state.
`BandLimitedSolver` restricts such profile solves to a depth band
(`setBand(yMin, yMax)` + `diffuseSpeciesBand`, amgcl/CG outside MFEM).

**Start with stack B (`DiffusionPhysics` + `DiffusionEngine`).** It is the
complete multi-species system on a real FEM mesh, is the path wrapped by the
`psDiffusion` process model (so it runs inside `Process::apply()`), and is
where new model families are being added. Stack A remains for lightweight
1D profile work and legacy orchestration; its state never mixes with the
engine's grid functions (see pitfalls, §8).

---

## 2. The engine workflow

Header: `fields/DiffusionEngine.hpp`. Class:
`template <class NumericType, int D> class DiffusionEngine`.

Step by step:

1. **Build a mesh.** Either create it directly, e.g.
   `mfem::Mesh::MakeCartesian2D(nx, ny, mfem::Element::QUADRILATERAL, true, xMax, yMax)`,
   or convert a level-set domain:
   `LevelSetToMeshConverter<NumericType, 2> conv;` then
   `auto res = conv.convert(domain)` or
   `conv.convert(domain, std::array<NumericType,4>{xMin, xMax, yMin, yMax})`
   (3D: six bounds). Only the 2D/3D specializations exist.
2. **`setMesh(std::unique_ptr<mfem::Mesh>, const MeshAttributes&)`.** The
   engine stores `const MeshAttributes *attrs_` **by reference**: the
   attributes object must outlive the engine. The engine wraps the mesh as
   `mfem::ParMesh(MPI_COMM_SELF, *mesh)`, builds an order-1 `H1_FECollection`
   and a `ParFiniteElementSpace`.
3. **`setPhysics(DiffusionPhysics<NumericType> &physics)`** — also stored by
   reference. The physics holds the species list, model list, BCs and
   temperature; it must outlive the engine too.
4. **Initialize species.** Several overloads:
   - `initializeSpecies(name, value)` — uniform value.
   - `initializeSpecies(name, std::function<NumericType(const mfem::Vector&)>)`
     — projected via `mfem::FunctionCoefficient`.
   - `projectIntegralPreserving(name, samples, targetDose)` — interpolate a
     1D sample vector onto the DOF axis, then rescale so
     `getIntegral(name) == targetDose` exactly (dose conservation).
   - `initializeSpeciesOnAttribute(name, value, attribute)` — set one
     material region only.
   - Depth seeding uses the physical depth axis, not the dof axis:
     `Diffusion::seedFromBca`/`seedDepthProfile` through the `psDiffusion`
     process model, or `ImplantDamageCoupler::seedFromBca` directly on an
     engine (`fields/DepthProfileSeed.hpp` holds the shared projection, §7).
5. **`solve(tStart, tEnd, dtMax)`.** With MFEM built with SUNDIALS
   (`MFEM_USE_SUNDIALS`) the engine integrates the packed multi-species
   state with `mfem::CVODESolver` (BDF, adaptive) via an internal
   `DiffusionRHSOperator`. Otherwise, or when
   `setForceImplicitEuler(true)` is set, it steps implicit Euler
   `(M + dt K) u_{n+1} = M u_n + dt R` with the eliminated matrix cached
   per dt. Check `usedImplicitEulerPath()` to see which path ran.
   `setSubCycles(n)` splits each interval into n sub-steps;
   `setPicardReassembly(true)` rebuilds K each step for
   concentration-dependent D.
6. **Read results.** `getSolution(name)` returns `const mfem::ParGridFunction&`;
   `getIntegral(name)` returns the mass (`ParLinearForm` of ones times the
   grid function); `usedImplicitEulerPath()` as above.

Limitation: the mesh is wrapped on **`MPI_COMM_SELF`** — the engine is
serial (one rank) even though MFEM's parallel classes are used. No
distributed-mesh support exists in the headers.

Sketch:

```cpp
viennaps::MeshAttributes attrs;
attrs.setAttributeName(1, "Silicon");
auto mesh = mfem::Mesh::MakeCartesian2D(32, 32, mfem::Element::QUADRILATERAL,
                                        true, 1.0, 1.0);
viennaps::DiffusionPhysics<double> physics;
physics.addSpecies("Boron");
auto model = std::make_shared<viennaps::ConstantDiffusion<double>>("Boron");
model->setDiffusivity(/*D0*/ 1e-12, /*Ea_eV*/ 3.4);
physics.addModel(model);
physics.addDirichletBC("Boron", "all", 0.0);
physics.setTemperature(1273.15);

viennaps::DiffusionEngine<double, 2> engine;
engine.setMesh(std::move(mesh), attrs);   // attrs must outlive engine
engine.setPhysics(physics);
engine.initializeSpecies("Boron", 1e18);
engine.solve(0.0, 10.0, 0.1);
double dose = engine.getIntegral("Boron");
```

`PdeApi.hpp` offers a declarative shortcut: build a `PdeEquation` with
`DiffusionPdeTerm(species, D)` / `ReactionPdeTerm(species, k)`, `PdeIC`s and
`PdeBC`s, then `buildModels<NumericType>()` and `applyBCs(physics)` to feed
the same engine workflow. Helpers like
`makeConstantDiffusionEquation(species, D)` build a complete equation.

---

## 3. Model matrix (`fields/models/`)

All models derive from `DiffusionModel<NumericType>` and register with
`DiffusionPhysics::addModel(std::shared_ptr<DiffusionModel<NumericType>>)`.
The engine loops species-outer, models-inner; each model targets its species
via `speciesNames()`. Setters are shown in the order that matters.

| Family | Class (file) | Constructor | Key setters |
|---|---|---|---|
| Constant | `ConstantDiffusion` (`ConstantDiffusion.hpp`) | `(const std::string& species = "Dopant")` | `setDiffusivity(D0, Ea_eV)`, `setApplicableAttributes(...)` |
| Fermi | `FermiDiffusion` (`FermiDiffusion.hpp`) | `(const std::string& species = "Boron")` | `setDiffusivity(D_i, alpha)`, `setIntrinsicCarrierConcentration(ni)`, `setNiFromMaterial("Si")` |
| Charged Fermi | `ChargedFermiDiffusion` (`ChargedFermiDiffusion.hpp`) | `(const std::string& species = "Boron")` | `setDiffusivity(D0)`, `setChargeStates(z, Dz)`, `setIntrinsicCarrierConcentration(ni)` |
| Pair (TED) | `PairDiffusion` (`PairDiffusion.hpp`) | `(std::string dopant = "Boron", std::string interstitial = "Interstitial")` | `setPairDiffusivity(D_pair)`, `setCIEq(Ceq)`, `setSupg(on, hmin)` |
| Charged pair | `ChargedPairDiffusion` (`ChargedPairDiffusion.hpp`) | `(dopant, interstitial)` (delegates to `PairDiffusion`) | `setFermiEnhancement(alpha, ni)` + `PairDiffusion` setters |
| React (I–V) | `ReactDiffusion` (`ReactDiffusion.hpp`) | `(std::string interstitial = "Interstitial", std::string vacancy = "Vacancy")` | `setDiffusivities(D_I, D_V)`, `setRecombinationRate(k)` |
| Charged react | `ChargedReactDiffusion` (`ChargedReactDiffusion.hpp`) | `(interstitial, vacancy)` (delegates to `ReactDiffusion`) | `setChargeEnhancement(gamma, ni)`, `setDopantConcentration(C)`, `setDopantSpecies(name)` |
| Neutral react | `NeutralReactDiffusion` (`NeutralReactDiffusion.hpp`) | `(interstitial, vacancy)` (delegates to `ReactDiffusion`) | inherits `ReactDiffusion` |
| Linear reaction | `LinearReactionDiffusion` (`LinearReactionDiffusion.hpp`) | `(std::string species, NumericType k)` | value-only |
| CDD | `CddDiffusion` (`CddDiffusion.hpp`) | `()` — builds default Boron/I/V term set | `addTerm(KernelTerm)`, `addReaction(ReactionSpec)`, `setPairDiffusivity`, `setRecombinationRate`, `setCIEq`, `setSupg(on)`, `enableClusters(on)` |
| Charged equilibrium | `ChargedEquilibriumDiffusion` (`ChargedEquilibriumDiffusion.hpp`) | `(const std::string& species = "Boron")` | `setD0(D0)`, `setChargeStates(z, Dz)`, `setNi(ni)` |
| {311} cluster | `Cluster311` (`Cluster311.hpp`) | `(std::string cluster = "311", std::string interstitial = "Interstitial")` | `setRates(kf, kr, n = 2)` |
| Vacancy cluster | `VacancyCluster` (`VacancyCluster.hpp`) | `(std::string cluster = "VC", std::string vacancy = "Vacancy")` | `setRates(kf, kr, m = 2)` |
| BIC | `ImpurityCluster` (`ImpurityCluster.hpp`) | `(std::string bic = "BIC", std::string boron = "Boron", std::string interstitial = "Interstitial")` | `setRates(kf, kr)` |
| Dislocation loop | `DislocationLoop` (`DislocationLoop.hpp`) | `(std::string loop = "DislocationLoop", std::string interstitial = "Interstitial")` | `setGrowth(k, p)`, `setCIEq(Ceq)` |
| Carbon | `CarbonDiffusion` (`CarbonDiffusion.hpp`) | `(std::string carbon = "Carbon", std::string interstitial = "Interstitial", std::string complex = "CI")` | `setTrapRate(kf)`, `setReverseRate(kr)`, `setDiffusivities(D_C, D_I)` |
| Nitrogen | `NitrogenDiffusion` (`NitrogenDiffusion.hpp`) | `()` — `ConstantDiffusion("Nitrogen")` specialization | inherits |
| Copper | `CopperDiffusion` (`CopperDiffusion.hpp`) | alias `MobileImpurity<NumericType, CopperTag>` (D0=1e-5, charge +1 defaults) | `MobileImpurity` setters below |
| Mobile impurity (generic) | `MobileImpurity<NumericType, SpeciesTag>` (`MobileImpurity.hpp`) | `(std::string species = SpeciesTag::name, std::string pairSpecies = ...)` | `setD0`, `setIonPairing(beta)`, `setDopantConcentration`, `setChargeState(z)`, `setElectricField(Ex, Ey, Ez)`, `setDriftEnabled(on)`, `setPairingRates(kPair, kDiss)`, `setAcceptorSpecies` |
| Solid solubility | `SolidSolubility` (`SolidSolubility.hpp`) | `(const std::string& species = "Boron", ...)` | `setSolidSolubility(Css0, Ea_eV)`, `setTimeScale(tau)` |
| SiGe | `SiGeDiffusion` (`SiGeDiffusion.hpp`) | `()` | `setGeDiffusivity(D0, Ea)`, `setDefectMediated(D_Istar, D_Vstar)`, `setBoronBaseDiffusivity(D0)`, `setInterstitialName`, `setVacancyName` |
| SiGeC | `SiGeCDiffusion` (`SiGeCDiffusion.hpp`) | `()` | `setGeFraction(x)`; the file also defines `GeBPairingModel(boron, germanium, pair)` with `setRates(kf, kr)` and `StrainDiffusionModel(species)` with `setD0`, `setStrain(eps)`, `setAlpha(a)` |
| III-V | `IIIVDiffusion` (`IIIVDiffusion.hpp`) | `(std::string material = "GaAs", std::string species = ...)`; mechanism auto-detected for Si/Se/Ge donors | `setMechanism(Mechanism::Donor/Acceptor)`, `setDiffusivity(D0, Ea)`, `enableSublatticeDefects(on)` |
| Polysilicon | `PolysiliconDiffusion` (`PolysiliconDiffusion.hpp`) | `(std::string species = "Boron")` | `setMode(Mode::Isotropic/Anisotropic)`, `setDiffusivities(D_bulk, D_gb)`, `setGrainModel(GrainModel)`, `setBoundaryWidth(w)`, `setSegregationCoefficient(m)`, `setAttributes(interiorAttr, boundaryAttr)`, `enableGbSegregationSpecies(gbSpecies)` |
| OED | `OedSource` (`OedSource.hpp`) | `(std::string interstitial = "Interstitial")` | `setInjectionEfficiency(theta)`, `setOxidationRate(v_ox)`, `setBoundary(b)`; also `registerWith(physics)` |
| TED init | `TedInitializer` (`TedInitializer.hpp`) | static utility, no constructor | `projectIntegralPreserving(DamageProfile, target)`, `projectToGridFunction(...)`, `totalDose(...)` |
| Segregation | `Segregation` (`Segregation.hpp`) | `(std::string speciesMat1 = "Boron_Si", ...)` | `setSegregationCoefficient(m, k0)`; the low-level two-sided residual helper is `SegregationCondition` |
| Dose loss | `DoseLossBC` (`DoseLossBC.hpp`) | `(std::string species = "Boron")` | `setTransferCoefficient(h)`, `setDiffusivity(D)`, `setBoundary(b)`, `registerWith(physics)`; companion `DissociationLossBC(species, Kd)` with `setKd` |
| Flash anneal | `HeatTransfer`, `MeltingPhaseFieldFEM`, `MeltDiffusion`, `CrystallinityPhaseFieldFEM`, `SolidificationTrapping` (`FlashLaserAnneal.hpp`) | default-constructible | `setThermalDiffusivity`, `setLatentHeat`, `setMeltingPoint`, `setMobility`, `setGradientEnergy`, `setCoupling`, `setSolidD`/`setLiquidD`, `setTrappingStrength`, `setPreviousPhi`, `setDt` — normally configured via `FlashAnnealFlow` (§7) |

Also in the directory but not per-species diffusion models:
`MobileImpurityTags.hpp` (compile-time tag defaults for `MobileImpurity`),
`psAnalyticImplant.hpp`, `psAnneal*.hpp`, `psImplant*.hpp`,
`psImplantConstants.hpp`, `psIonModelUtil.hpp`, `psModelDbLookup.hpp`,
`psModelNames.hpp`, and the etch/deposition/lithography process models
(`psCF4O2Etching.hpp` … `psWetEtching.hpp`), which are surface-advance
process models, not `DiffusionModel` subclasses.

---

## 4. Boundary conditions

BCs are registered per species on `DiffusionPhysics<NumericType>`:

```cpp
struct BCSpec {
  std::string boundary;  // "all" or a numeric attribute as a string
  std::string type;      // "neumann", "dirichlet", "segregation", "robin"
  NumericType value;
};
void addDirichletBC(const std::string& sp, const std::string& bnd, NumericType val);
void addNeumannBC(const std::string& sp, const std::string& bnd, NumericType flux);
void addRobinBC(const std::string& sp, const std::string& bnd, NumericType h);
```

- `boundary` is either the literal `"all"` (every boundary attribute on the
  mesh) or a boundary-attribute **index encoded as a string** (`"1"`,
  `"2"`, ...). Name-based lookup (`"top"`, `"interface"`) is **not**
  supported; `MeshAttributes` has no boundary registry.
- **Dirichlet** is essential: boundary DOFs are eliminated from the matrix
  and prescribed on the RHS/initial state.
- **Neumann** is natural; `value == 0` (the default) adds nothing, a
  non-zero flux adds a `BoundaryLFIntegrator` RHS term on the matching
  attributes.
- **Robin** is the dose-loss form `-D dC/dn = h C`; the engine adds a
  boundary mass term `∫_Γ h u v` with `value` = h.
- **Segregation** two-sided interface residuals are assembled by the
  `Segregation` model; the engine treats unhandled segregation specs as
  natural with a warning.

Inspect BCs via `boundaryConditions(sp)` (per species) or
`allBoundaryConditions()` (flat, tagged with species).

---

## 5. AMR

The engine supports a runtime AMR box on the CVODE path:

```cpp
engine.setRuntimeAmr(true);
engine.setRuntimeAmrBox(x0, x1, y0, y1, /*everyNSteps*/ 10);
```

During a `solve()`, every `everyNSteps` steps the engine checks elements
inside the box, refines those exceeding the marking criterion (this drives
`AdaptiveMeshRefiner.hpp`), rebuilds species grids, and restarts the CVODE
segment: the state is copied back out of the packed vector, the integrator
is rebuilt (`buildIntegrator`), and integration continues from the current
time toward the same target. `runtimeAmrRefineCount()` and
`lastAmrMarkCount()` report activity.

Caveat (tracked, not a promise): the internal AMR step counter is not reset
at the start of each `solve()`, so after multiple `solve()` calls on the
same engine the box check fires at offsets inherited from earlier calls.
Treat box timing across consecutive solves as approximate.

---

## 6. Kinetic Monte Carlo (`fields/kmc/`)

| Class (file) | Role |
|---|---|
| `KmcLattice` (`KmcLattice.hpp`) | cubic site lattice (`resize(nx, ny, nz, a0)`), `KmcSite{x,y,z,species,occupied}`, `countSpecies(code)`, `sublattice(i,j,k)`, `profile1D(code)`; `KmcVisibility` z-buffer shadowing |
| `KmcEvent` (`KmcEvent.hpp`) | `KmcEventType {Hop, Recombine, Cluster, Dissociate, Deposit, Desorb, Twin}`; `KmcParameters` holds Arrhenius prefactors/barriers and `hopRate()`-style accessors; `KmcSpeciesCode` enumerates site codes (0 empty/Si … 8 amorphous) |
| `KmcAtomisticEngine<Real>` (`KmcAtomisticEngine.hpp`) | BKL engine: accumulates per-site rates into a `FenwickTree` for O(log n) total-rate selection and event sampling; `setLattice`, `setParameters`, `setGeFraction`, `setMinCoordination`, toggles for visibility / diamond neighbors / recombination / clustering / epitaxy, `run(maxSteps)`, `time()`, event counters |
| `KmcAtomize` / `KmcDeatomize` (same file) | continuum coupling: `atomize` converts a concentration vector to stochastic site occupations (Poisson per site); `deatomize`/`deatomizeIDW` convert occupations back to continuum bins |
| `KmcReport` (same file) | `fromEngine(engine, C_I_eq)` snapshot: time, steps, hop/recomb/cluster/dissociation counts, supersaturation, depth profile, cluster size histogram |
| `KmcEpitaxyModel` (`KmcEpitaxy.hpp`) | epitaxy rates and growth modes (below) |

Workflow with `KmcEpitaxyModel`:

```cpp
viennaps::KmcLattice lat;
lat.resize(20, 20, 40);                       // diamond-Si spacing a0 default
viennaps::KmcEpitaxyModel epi;
epi.setGrowthRate(1.0);
epi.setGeFraction(0.25);
epi.setSurfaceSegregation(0.5);
int deposited = epi.planarGrow(lat, viennaps::KmcGe, 3);  // or coordinationGrow
epi.surfaceSegregate(lat);                    // swap subsurface Ge to surface
int twins    = epi.formTwin(lat);
int deposits = epi.runRateBased(lat, 5000);   // full BKL rate-based path
```

`runRateBased` internally constructs a `KmcAtomisticEngine<double>`, sets
`KmcParameters` scaled by the model's growth rate, enables epitaxy and
diamond neighbors, runs `maxSteps`, and returns the deposit count.

`KmcValidation.hpp` (P1 of the calibration toolchain) holds analytic
checks that need no experimental data: `analyticDiffusivity()` (cubic
`D = rHop·a0²`, diamond `D = 2·rHop·a0²`, derived from the engine's
one-event-per-vacant-neighbour hop model), `arrheniusRatioCheck()` (the
`exp(-Ea/kB·(1/T1-1/T2))` identity, `relErr = 0` for pure Arrhenius rates),
and `msdExperiment()` (single-particle squared displacement; the caller
forms the seed ensemble, and the result reports whether the walker touched a
wall). A wall-free measurement needs `sqrt(6Dt) <= min(nx,ny,nz)/4 · a0`;
`testKmcEpitaxy` prints that margin for every run and asserts only on
margin-compliant boxes.

`KmcCalibration.hpp` (P0 of the calibration toolchain, see
`docs/kmc_calibration.md`) sits on top for empirical work: parameter
provenance per rate kind (`KmcParameterProvenance`, with the rule that a
`placeholder` value is an engine default, never calibrated), the
`runEnsemble` sweep runner (one engine per seed on a Si-floored lattice,
step-budgeted, deterministic), seed-ensemble statistics with mean / sample
std / standard error, the `writeSweepCsv` report consumed by a later fit
(P2), and the refusal rule `mayCalibrate()` — P2 must call it before
touching data, and it returns false for every engine-default kind. The
calibration layer contains no experimental constants: fitting requires a
user-supplied CSV with `source` fields.

---

## 7. Process-level entry points

### `models/psDiffusion.hpp` — `Diffusion<NumericType, D>`

Process model wrapping `DiffusionEngine` so a level-set `Domain` can be
annealed through `Process<T,D>(domain, model, duration).apply()`. It
manages its own physics (`managesOwnPhysics() == true`): `applyModel`
converts the domain via `LevelSetToMeshConverter`, projects initial
conditions, and integrates all species to the process duration. Configure
with `addSpecies`, `addConstantDiffusion(species, D0, Ea_eV)`,
`addFermiDiffusion(species, Di, alpha)`, `addPairDiffusion(dopant,
interstitial, Dpair, CIeq)`, `addChargedReactDiffusion(interstitial,
vacancy, k0, gamma, ni)`, `addModel`, `setTemperature(kelvin)`,
`setTimeStep(dtMax)`, `setProcessTime(seconds)`, IC setters
(`setUniformInitialCondition`, `setInitialCondition`,
`setGaussianInitialCondition`), and the BC setters of §4. Results:
`getDose(species)`, `getSolution(species)` (returns the engine's
`ParGridFunction`), `usedImplicitEulerPath()`, `appliedDuration()`,
`species()`. They are **not** written into `PhysicsField`.

Depth-axis contract: the `D-1` coordinate (y in 2D, z in 3D) is depth; the
surface sits at coordinate 0 and the substrate extends into **negative**
coordinates, so physical depth is `-(x(D-1))`. Without `setMeshBounds` the
converted mesh is a slab around the stored level-set band (the level-set
grid spans roughly one cell either side of the surface along a growth
axis). `setMeshBounds(const std::array<NumericType, 2*D>&)` declares an
explicit physical box; cells outside the stored band get attributes by
clamping the lookup to the nearest stored cell. When a depth seed is
present, `applyModel` **refuses to run** without `setMeshBounds`, and
refuses when the declared depth extent is smaller than a seed's `depthMax`.

Implant seeding: `seedDepthProfile(species, profile, depthMax)` and
`seedFromBca(const MCBcaResult<NumericType>&)` (seeds `"Dopant"`,
`"Interstitial"`, `"Vacancy"`). Profile index `i` covers the physical bin
`[i*dz, (i+1)*dz)` with `dz = depthMax / profile.size()`; samples are
linearly interpolated between bin centres, zero outside `[0, depthMax)`,
and the projected field is rescaled so the engine integral equals
`sum(profile)` exactly. A species accepts exactly one initial-data source:
combining a depth seed with any IC setter throws. Without MFEM the setters
still compile but `applyModel` is a logged no-op (use `psBasicDiffusion`
then).

### `models/psCMP.hpp` — `CMP<NumericType, D>`

Chemical-mechanical planarization, Preston law `V = K_p · P · v_rel ·
selectivity · f_pattern(h)` with pattern-density factor clamped to
[0.1, 2.0]. Needs `setPressure`, `setRelativeVelocity`,
`setPrestonCoefficient`, `setPatternDensity(alpha, planarizationLength)`,
`setReferenceHeight(hRef)`, and materials via
`addPolishingMaterial(Material, selectivity)` plus
`setHardStopMaterials(std::vector<Material>)`. It is a velocity-field
process model (`ProcessModelCPU`): it advances the level-set surface, it
does not solve a PDE.

### `fields/FlashAnnealFlow.hpp` — `FlashAnnealFlow<NumericType>`

End-to-end flash/laser anneal orchestration on top of one
`DiffusionEngine<NumericType, 2>`. It builds a physics with four species
(`Temperature`, `MeltFraction`, `Crystallinity`, `Dopant`) and five models
(`HeatTransfer`, `MeltingPhaseFieldFEM`, `MeltDiffusion`,
`CrystallinityPhaseFieldFEM`, `SolidificationTrapping`). Configure pulse
and physics via `setPulse(Tpeak, duration)`, `setLaserAbsorption(alpha)`,
`setLatentHeat(rhoL)`, `setDopantDiffusivities(Ds, Dl)`,
`setTrappingStrength(r)`, `setMeltParameters(Tm, L, kappa, lambda)`. Usage:
set up the mesh and physics yourself, optionally
`seedLaserPulse(engine, T0, I0)` (Beer's-law surface profile via
`projectIntegralPreserving`), then `apply(engine, dt, nSteps)` runs `nSteps`
segmented `engine.solve(t, t+dt, dt)` calls, refreshing the previous
melt-fraction copy between segments for the latent-heat and trapping
terms. Access the underlying physics with `physics()` if you need to add
BCs or extra models.

### `fields/ImplantDamageCoupler.hpp` — `ImplantDamageCoupler<NumericType>`

Stateless bridge from an MCBca implant result to engine initial conditions.
Seeding is physical: the depth axis is coordinate `D-1` (y in 2D, z in 3D),
the surface sits at 0 and the substrate extends into negative coordinates.
`seedFromBca(engine, result)` seeds `"Dopant"`, `"Interstitial"`,
`"Vacancy"`; `seedSpecies(engine, name, profile)` treats its profile as
spanning the full mesh depth along `D-1`. Both derive the physical box from
the engine mesh vertices and project through `projectDepthProfile`
(`fields/DepthProfileSeed.hpp`) — the same implementation used by
`psDiffusion` — then rescale each field so its integral equals
`sum(profile)` exactly (dose conservation).

The profile range must fit inside the mesh: seeding throws when `depthMax`
(or, for `seedSpecies`, the full box depth) exceeds the mesh extent along
the depth axis, naming the species, the required depth and the declared
depth. The caller must build a deeper mesh, e.g. via
`LevelSetToMeshConverter::convert(domain, bounds)` or
`psDiffusion::setMeshBounds`. It also offers model factories:
`makeTedPair(dopant, interstitial, D_pair, C_Ieq)` returns a configured
`PairDiffusion`; `makeDefectTransport(species, D0, Ea_eV)` a configured
`ConstantDiffusion`. Needs an engine with mesh and physics already set;
produces seeded species fields ready for `solve`.

### `ProcessOrchestrator.hpp` (repo root, `viennaps/`)

Demonstration driver for the stack-A path:
`runMultiStepExample(field, ...)` runs a scripted multi-step sequence over a
shared `PhysicsField<NumericType>` with kernels and prints progress to
stdout. It is example/orchestration code, not a reusable solver; treat it
as a template for chaining profile-stack steps.

### `fields/PdeApi.hpp`

Declarative layer over the engine (§2): `PdeEquation` collects `PdeTerm`s
(`DiffusionPdeTerm(species, D)`, `ReactionPdeTerm(species, k)`), `PdeIC`s
and `PdeBC`s (`Type::{Dirichlet, Neumann, Robin, Flux, Segregation}`, with
`partnerSpecies`/`segregationM` for segregation). `buildModels<N>()` turns
terms into `DiffusionModel` shared pointers, `applyBCs(physics)` registers
BCs on a `DiffusionPhysics`, `applyICs(engine)` projects initial conditions
onto a compatible engine. `ResultsExtractor`, `CalibratedParameters` and
`FittingUtilities` support result extraction and parameter fitting;
`makeConstantDiffusionEquation(species, D)` is a ready-made equation.

---

## 8. Pitfalls

- **Attributes must outlive the engine.** `setMesh(mesh, attrs)` stores
  `const MeshAttributes *attrs_` — no copy. A temporary `MeshAttributes`
  passed inline leaves the engine with a dangling pointer at the first
  material-name lookup.
- **The physics must outlive the engine too.** `setPhysics` stores a
  reference; the engine reads species, models, BCs and temperature from it
  on every `solve()`.
- **`PhysicsField` is not written by the engine.** Stack B results live in
  `mfem::ParGridFunction`s owned by the engine (`getSolution`). Copying raw
  DOFs into the stack-A `PhysicsField` profile, or between the two stacks'
  meshes, would be silently wrong (different meshes, different DOF
  ordering). Use `projectIntegralPreserving` on each stack separately if
  you must move data.
- **Level-set meshes span the stored band only.** Without
  `Diffusion::setMeshBounds`, `LevelSetToMeshConverter` produces a slab
  around the stored level-set data; a depth-resolved anneal needs
  `setMeshBounds` at least as deep as any seeded profile (`psDiffusion`
  refuses to run otherwise).
- **MSVC Debug against Release MFEM is unsupported.** Build Debug MFEM for
  Debug builds; mixed configurations fail on iterator/ABI mismatches.
- **`VIENNAPS_HAS_MFEM` gating.** The whole MFEM stack — `DiffusionEngine`,
  the `assemble*` hooks of every model, `FlashAnnealFlow`'s segment loop,
  and `psDiffusion::applyModel` — is compiled only when MFEM is available.
  Configuration APIs remain callable without it; engine execution does not.
  Similarly `VIENNAPS_HAS_SUNDIALS` gates `SundialsTimeIntegrator`, and
  `MFEM_USE_SUNDIALS` decides CVODE vs. implicit Euler inside the engine.
- **MPI_COMM_SELF only.** The engine wraps every mesh into a
  `mfem::ParMesh` on `MPI_COMM_SELF`; there is no distributed-mesh path in
  the headers.
