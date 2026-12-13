#pragma once

/// DepthProfileSeed — the single implementation of physical 1D depth-profile
/// seeding into a `DiffusionEngine` field.
///
/// A diffusion depth profile is indexed by depth below the surface, not by
/// degree of freedom: projecting it along the dof axis is only correct on a
/// 1D mesh. `projectDepthProfile` maps profile samples to physical depth
/// instead, so the seeded field is spatially meaningful on any 2D/3D mesh:
///
///   * the depth axis is coordinate `D-1` (y in 2D, z in 3D);
///   * the surface is at coordinate 0 and the substrate extends into
///     NEGATIVE coordinates, so physical depth is `-(x(D-1))`;
///   * profile index `i` covers the physical bin `[i*dz, (i+1)*dz)` with
///     `dz = depthMax / profile.size()`, centred at `(i + 0.5) * dz`;
///   * samples are linearly interpolated between bin centres and the
///     profile is zero outside `[0, depthMax)`;
///   * the projected field is rescaled so `engine.getIntegral(species)`
///     equals `sum(profile)` exactly (dose conservation).
///
/// Inputs are validated before any field is touched: the profile must be
/// non-empty with finite, non-negative samples, `depthMax` must be finite
/// and positive, the depth extent of `bounds` must cover `depthMax`, and
/// the depth axis must end at the surface (top = 0): a domain extending
/// above the surface leaves a zero-seeded region and the dose rescale then
/// inflates the covered part, while a top below the surface clips the
/// shallowest bins — both silently distort the spatial profile while the
/// dose invariant still holds. The function throws `std::runtime_error`
/// naming the species, the required depth and the declared depth when the
/// range exceeds the mesh, and naming the offending bounds when the
/// surface position is violated. It also throws when the projected field
/// has a non-positive integral (nothing to rescale from).
///
/// Without MFEM the header is empty.

#ifdef VIENNAPS_HAS_MFEM

#include "DiffusionEngine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace viennaps {

/// Project `profile` onto `species` as a function of physical depth, then
/// rescale the field so its integral equals `sum(profile)`. `bounds` is the
/// engine mesh box ({xMin, xMax, yMin, yMax(, zMin, zMax)}); its extent
/// along the depth axis (`D-1`) must be at least `depthMax`, and its top
/// must be the surface (depth-axis coordinate 0, substrate negative).
/// Returns the applied rescale factor. See the header comment for the full
/// contract.
template <class NumericType, int D>
NumericType projectDepthProfile(DiffusionEngine<NumericType, D> &engine,
                                const std::string &species,
                                const std::vector<NumericType> &profile,
                                NumericType depthMax,
                                const std::array<NumericType, 2 * D> &bounds) {
  if (profile.empty())
    throw std::runtime_error("projectDepthProfile: profile for '" + species +
                             "' is empty");
  if (!std::isfinite(depthMax) || !(depthMax > NumericType(0)))
    throw std::runtime_error("projectDepthProfile: depthMax for '" + species +
                             "' must be finite and positive");
  for (const auto &v : profile) {
    if (!std::isfinite(v) || v < NumericType(0))
      throw std::runtime_error("projectDepthProfile: profile for '" + species +
                               "' contains a negative or non-finite sample");
  }

  const NumericType declaredDepth =
      std::abs(bounds[2 * (D - 1) + 1] - bounds[2 * (D - 1)]);
  if (depthMax > declaredDepth)
    throw std::runtime_error(
        "projectDepthProfile: depth seed for species '" + species +
        "' requires depth " + std::to_string(static_cast<double>(depthMax)) +
        " but the mesh is only " +
        std::to_string(static_cast<double>(declaredDepth)) +
        " deep along the depth axis; build a deeper mesh");

  // Surface-position contract: the surface sits at depth-axis coordinate 0
  // and the substrate extends into negative coordinates, so the domain must
  // END at the surface (top = 0). A top above 0 leaves a zero-seeded region
  // above the surface and the dose rescale inflates the covered part; a top
  // below 0 clips the shallowest bins. Both silently distort the spatial
  // profile while the dose invariant holds, so reject them. The tolerance
  // only absorbs floating-point noise from mesh construction (~1e-15
  // relative); genuine surface offsets are O(depthMax), many orders larger.
  const NumericType depthTop = bounds[2 * (D - 1) + 1];
  const NumericType depthBottom = bounds[2 * (D - 1)];
  const NumericType surfaceTol =
      NumericType(1e-9) *
      std::max(std::max(NumericType(1), depthMax),
               std::max(std::abs(depthTop), std::abs(depthBottom)));
  if (!(std::abs(depthTop) <= surfaceTol))
    throw std::runtime_error(
        "projectDepthProfile: surface-position violation for species '" +
        species +
        "': the depth axis must end at the surface (top = 0, "
        "substrate negative), but the bounds span depth-axis [" +
        std::to_string(static_cast<double>(depthBottom)) + ", " +
        std::to_string(static_cast<double>(depthTop)) + "]");

  const NumericType dz = depthMax / static_cast<NumericType>(profile.size());
  engine.initializeSpecies(
      species, [&profile, dz, depthMax](const mfem::Vector &x) {
        const NumericType depth = -static_cast<NumericType>(x(D - 1));
        if (depth < NumericType(0) || depth >= depthMax)
          return NumericType(0);
        NumericType t = depth / dz - NumericType(0.5);
        t = std::max(NumericType(0),
                     std::min(static_cast<NumericType>(profile.size() - 1), t));
        const std::size_t i0 = static_cast<std::size_t>(t);
        const std::size_t i1 =
            std::min(i0 + 1, static_cast<std::size_t>(profile.size() - 1));
        const NumericType w =
            t - static_cast<NumericType>(static_cast<std::size_t>(t));
        return profile[i0] * (NumericType(1) - w) + profile[i1] * w;
      });

  NumericType targetDose = NumericType(0);
  for (const auto &v : profile)
    targetDose += v;
  const NumericType integral = engine.getIntegral(species);
  if (!(integral > NumericType(0)))
    throw std::runtime_error(
        "projectDepthProfile: projected depth seed for species '" + species +
        "' has a non-positive integral (" +
        std::to_string(static_cast<double>(integral)) +
        "); cannot restore the seeded dose of " +
        std::to_string(static_cast<double>(targetDose)));

  const NumericType factor = targetDose / integral;
  engine.scaleSpecies(species, factor);
  return factor;
}

} // namespace viennaps

#endif // VIENNAPS_HAS_MFEM
