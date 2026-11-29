#pragma once

#include "sirius/render/session/point_source_detector.h"

#include <memory>

namespace sirius::backend {
struct DetectorLaunchFrame;
}

namespace sirius::core {
struct CameraConfig;
class ICamera;
enum class LensType;
}  // namespace sirius::core

namespace sirius::render {

class KerrDetectorCatalogue;

// The certificates use the built-in continuous projection and a single
// launch event and tetrad for all film coordinates at the selected pupil.
[[nodiscard]] std::optional<core::LensType> FixedPointDetectorLens(const core::ICamera& camera);

// Prepare the immutable sky data once for the fixed render catalogue.
[[nodiscard]] std::shared_ptr<const KerrDetectorCatalogue> PrepareKerrDetectorCatalogue(
    const core::StarfieldSpatialIndex& stars);

// Sources enclosed by the continuous sky window of a film rectangle.
// Each queried catalogue entry is charged to the caller.
[[nodiscard]] std::optional<PointDetectorCandidates> QueryKerrSkyCandidates(
    const KerrDetectorCatalogue& catalogue, core::LensType lens, const core::CameraConfig& camera,
    const backend::DetectorLaunchFrame& launch, const DetectorCoordinate& film_origin,
    const PointDetectorCell& cell, const std::function<bool()>& cancelled, std::size_t& remaining,
    PointDetectorQueryMode mode, std::span<const std::uint32_t> containing_sources = {});

// Bound one or more cells of the same original Gaussian using a single
// inverse chart and catalogue search. Cells must be interior-disjoint.
[[nodiscard]] std::optional<std::array<double, 3>> BoundKerrDetectorCells(
    const KerrDetectorCatalogue& catalogue, double brightness, core::LensType lens,
    const core::CameraConfig& camera, const backend::DetectorLaunchFrame& launch,
    const DetectorCoordinate& film_origin, const PointDetectorFootprint& footprint,
    std::span<const PointDetectorCell> cells, const std::function<bool()>& cancelled,
    std::size_t& remaining);

// Bound one common film cell and apply each original beam's own Gaussian
// normalization and standard-to-film determinant to the common result.
[[nodiscard]] std::optional<std::vector<std::array<double, 3>>> BoundKerrSharedDetectorCell(
    const KerrDetectorCatalogue& catalogue, double brightness, core::LensType lens,
    const core::CameraConfig& camera, const backend::DetectorLaunchFrame& launch,
    const DetectorCoordinate& film_origin, const PointDetectorCell& film,
    std::span<const PointDetectorBoundBeam> beams, const std::function<bool()>& cancelled,
    std::size_t& remaining);

}  // namespace sirius::render
