#pragma once

#include "sirius/app/config/config_schema.h"
#include "sirius/base/error.h"
#include "sirius/render/session/render_session.h"

#include <iostream>

namespace sirius::app {

// Resolve a named finish first, then apply only controls the operator actually
// supplied. This keeps preset identity intact across JSON/CLI projection.
[[nodiscard]] base::Expected<render::FilmConfig> ProjectFilmFinishConfig(
    const FilmFinishConfig& config);

[[nodiscard]] base::Expected<render::SessionCamera> MakeSessionCamera(const SiriusConfig& config);

// Whether the CPU session renders this scene with the separated image path
// (RenderSession's separated_sky_, or flat texture escape) instead of
// integrating every ray. It mirrors the whole-scene conditions only; single
// rays may still fall back to the full tracer.
[[nodiscard]] bool UsesFastCpuImagePath(const render::SessionConfig& session);

// Cross the operator/renderer boundary exactly once. Strings and compatibility
// spellings end here; the render layer receives closed enums and typed values.
// When backend 'auto' is resolved, one line saying why goes to `log`; pass
// nullptr for a repeated resolution of the same render.
[[nodiscard]] base::Expected<render::SessionConfig> MakeSessionConfig(
    const SiriusConfig& config, std::ostream* log = &std::clog);

}  // namespace sirius::app
