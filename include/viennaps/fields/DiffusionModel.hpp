#pragma once

#include "MeshAttributes.hpp"

#include <string>
#include <vector>

#ifdef VIENNAPS_HAS_MFEM
#include <map>
#include <mfem.hpp>
#endif

namespace viennaps {

/// Abstract base for all diffusion physics models.
///
/// Design reference: MOOSE `Kernel`. Each concrete model operates on one
/// species at a time, located by named GridFunction lookup rather than by
/// manual offset arithmetic into a packed vector. Concrete subclasses
/// declare the species they own via `numSpecies()` / `speciesNames()` and
/// contribute to the global system by overriding the MFEM-gated
/// `assembleStiffness` / `assembleReaction` / `assembleMass` hooks.
///
/// \section jacobian-strategy Jacobian strategy (Phase 1 Task 5 spec)
///
/// MOOSE computes Jacobians automatically via forward-mode AD
/// (`DerivativeMaterialInterface<Kernel>`,
/// `framework/include/materials/DerivativeMaterialInterface.h`). MFEM has
/// no equivalent automatic mechanism, so the engine and model must agree
/// explicitly on how concentration-dependent D(C,T) enters the Jacobian.
///
/// Three strategies (per Phase 1 Task 5 "Jacobian strategy" decision):
/// - **(a) Picard iteration** *(Phase 1 default)* — the engine lags D from
///   the previous Newton/step state; the model's `assembleStiffness` is
///   re-evaluated each iteration. Trivially correct for any model; slower
///   Newton convergence for strongly concentration-dependent D
///   (extrinsic regime). `ConstantDiffusion` is linear so this is exact.
/// - **(b) Manual Jacobian** — the model supplies a `dD/dC` coefficient
///   (e.g. via `mfem::MixedGradGradIntegrator` with a
///   `QuadratureFunctionCoefficient` updated each Newton step). Required
///   for strongly nonlinear D (Phase 2 FermiDiffusion at extrinsic doping
///   opts in here; see Phase 2 Task 2's `FermiDdCCoef`).
/// - **(c) MFEM nonlinear kernel** — use the pattern from MOOSE's
///   `framework/include/mfem/kernels/MFEMNLDiffusionKernel.h`. Only
///   relevant if architecture (B) from ADR-0001 is later adopted.
///
/// **Phase 1 default: (a) Picard.** Models that opt into (b) MUST declare
/// so in their header doc-comment so the engine knows to call the
/// additional Jacobian-contribution virtual (added in Phase 2).
template <class NumericType>
class DiffusionModel {
public:
  virtual ~DiffusionModel() = default;

  /// Type tag: does this model implement two-material interface
  /// segregation? The engine consults this at solve() time to auto-enable
  /// its operator-split exchange; an explicit
  /// DiffusionEngine::setEnableSegregationSplit() call takes precedence.
  virtual bool isSegregation() const { return false; }

  virtual void setup(const MeshAttributes& attrs, NumericType T) {
    attrs_ = &attrs;
    T_ = T;
  }

#ifdef VIENNAPS_HAS_MFEM
  /// Optional mesh pointer for interface / face assembly (segregation).
  virtual void setMesh(mfem::ParMesh *mesh) { mesh_ = mesh; }
  mfem::ParMesh *mesh() const { return mesh_; }

  /// Contribute to stiffness matrix K for this species.
  /// speciesGF: this species' GridFunction (for concentration-dependent D)
  /// allSpecies: map of all species GridFunctions (for coupled models)
  virtual void assembleStiffness(
      mfem::ParBilinearForm& K,
      const mfem::ParGridFunction& speciesGF,
      const std::map<std::string, mfem::ParGridFunction*>& allSpecies,
      const mfem::ParGridFunction* temp) const {}

  /// Optional analytic Jacobian contribution dK/dC for strategy (b).
  /// Default: no-op (engine uses Picard lag of assembleStiffness).
  /// Models that opt into (b1) override this and document the choice.
  virtual void assembleStiffnessJacobian(
      mfem::MixedBilinearForm& /*dKdC*/,
      const mfem::ParGridFunction& /*speciesGF*/) const {}

  /// Contribute to nonlinear reaction RHS R for this species.
  /// Integrators registered here are applied during LinearForm::Assemble().
  virtual void assembleReaction(
      mfem::ParLinearForm& R,
      const mfem::ParGridFunction& speciesGF,
      const std::map<std::string, mfem::ParGridFunction*>& allSpecies,
      const mfem::ParGridFunction* temp) const {}

  /// Post-Assemble reaction contributions that write residual DOFs directly
  /// (e.g. interior-face segregation). Called AFTER LinearForm::Assemble()
  /// so entries are not zeroed.
  virtual void finalizeReaction(
      mfem::ParLinearForm& /*R*/,
      const mfem::ParGridFunction& /*speciesGF*/,
      const std::map<std::string, mfem::ParGridFunction*>& /*allSpecies*/,
      const mfem::ParGridFunction* /*temp*/) const {}

  /// Contribute to mass matrix M.
  virtual void assembleMass(mfem::ParBilinearForm& M) const {}
#endif

  virtual int numSpecies() const = 0;
  virtual std::vector<std::string> speciesNames() const = 0;
  virtual std::vector<int> applicableAttributes() const { return {}; }

  void setName(const std::string& n) { name_ = n; }
  const std::string& getName() const { return name_; }

protected:
  const MeshAttributes* attrs_ = nullptr;
  NumericType T_ = NumericType(1273.15);
  std::string name_;
#ifdef VIENNAPS_HAS_MFEM
  mfem::ParMesh *mesh_ = nullptr;
#endif
};

} // namespace viennaps
