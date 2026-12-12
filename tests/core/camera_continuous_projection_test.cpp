#include "sirius/core/camera.h"
#include "sirius/core/camera_sampling.h"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <limits>

namespace sirius::core::test {
namespace {
using Vector = std::array<double, 3>;

Vector Unit(Vector v) {
    const double norm = std::hypot(v[0], v[1], v[2]);
    for (double& value : v) value /= norm;
    return v;
}

// Independent geometric oracle: spherical angles for fisheye, intersection of
// the fixed pupil/focus plane for ThinLens, successive plane rotations for
// Pinhole. Stored float lens coefficients remain the represented intrinsics.
Vector Reference(const ICamera& camera, double x, double y, const CameraRay& pupil) {
    const auto& c = camera.GetConfig();
    const double aspect = static_cast<float>(c.width) / c.height;
    const double right = (2 * x / c.width - 1) * aspect, up = 1 - 2 * y / c.height;
    const double tangent = std::tan(c.fov * static_cast<float>(std::numbers::pi) / 360.0f);
    if (camera.GetLensType() == LensType::Equirectangular) {
        const auto phi = (2 * x / c.width - 1) * std::numbers::pi;
        const auto theta = (90 - up * c.fov / 2) * std::numbers::pi / 180;
        return {-std::sin(theta) * std::cos(phi), -std::cos(theta),
                std::sin(theta) * std::sin(phi)};
    }
    if (camera.GetLensType() == LensType::Fisheye) {
        const double theta = std::hypot(right, up) * c.fov *
                             static_cast<double>(static_cast<float>(std::numbers::pi)) / 360;
        const double phi = std::atan2(up, right);
        return {-std::cos(theta), -std::sin(theta) * std::sin(phi),
                std::sin(theta) * std::cos(phi)};
    }
    if (camera.GetLensType() == LensType::ThinLens)
        return Unit({-c.focus_distance, pupil.aperture_up - up * tangent * c.focus_distance,
                     right * tangent * c.focus_distance - pupil.aperture_right});
    Vector v{right * tangent, up * tangent, -1};
    const auto rotate = [&](unsigned i, unsigned j, float angle) {
        const double old = v[i], cosine = std::cos(angle), sine = std::sin(angle);
        v[i] = cosine * old - sine * v[j];
        v[j] = sine * old + cosine * v[j];
    };
    rotate(0, 1, c.roll);
    rotate(1, 2, c.pitch);
    rotate(2, 0, c.yaw);
    return Unit({v[2], -v[1], v[0]});
}

void SameRay(const CameraRay& a, const CameraRay& b) {
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(a.origin(i), b.origin(i));
        EXPECT_EQ(a.direction(i), b.direction(i));
    }
    EXPECT_EQ(a.active, b.active);
    EXPECT_EQ(a.aperture_up, b.aperture_up);
    EXPECT_EQ(a.aperture_right, b.aperture_right);
    EXPECT_EQ(a.beta_forward, b.beta_forward);
    EXPECT_EQ(a.beta_up, b.beta_up);
    EXPECT_EQ(a.beta_right, b.beta_right);
}
}  // namespace

TEST(CameraContinuousProjection, OpticalRollRotatesPupilAndAllFourColumns) {
    CameraConfig config;
    config.width = 320;
    config.height = 180;
    config.beta_y = .04;
    config.beta_z = -.12;
    for (auto lens :
         {LensType::Pinhole, LensType::ThinLens, LensType::Fisheye, LensType::Equirectangular}) {
        auto camera = CreateCamera(lens, config);
        const auto a = camera->ProjectFilmForObserver(97.25, 71.5, .36f, .18f);
        const auto b = camera->ProjectFilmForObserver(97.25, 71.5, .36f, .18f, FilmRoll(450));
        ASSERT_TRUE(a && b && a->ray.phase_space && b->ray.phase_space);
        ASSERT_TRUE(a->differential && b->differential);
        EXPECT_EQ(a->ray.beta_up, b->ray.beta_up);
        EXPECT_EQ(a->ray.beta_right, b->ray.beta_right);
        EXPECT_NEAR(b->ray.aperture_right, -a->ray.aperture_up, 1e-15);
        EXPECT_NEAR(b->ray.aperture_up, a->ray.aperture_right, 1e-15);
        EXPECT_NEAR(b->ray.direction(1), a->ray.direction(1), 1e-15);
        EXPECT_NEAR(b->ray.direction(2), -a->ray.direction(3), 1e-15);
        EXPECT_NEAR(b->ray.direction(3), a->ray.direction(2), 1e-15);
        EXPECT_NEAR(b->differential->signed_solid_angle_density,
                    a->differential->signed_solid_angle_density, 1e-18);
        const auto& before = *a->ray.phase_space;
        const auto& after = *b->ray.phase_space;
        for (unsigned j = 0; j < 4; ++j) {
            EXPECT_NEAR(after.direction[0][j], before.direction[0][j], 1e-14);
            EXPECT_NEAR(after.direction[1][j], -before.direction[2][j], 1e-14);
            EXPECT_NEAR(after.direction[2][j], before.direction[1][j], 1e-14);
            EXPECT_NEAR(after.pupil_right[j], -before.pupil_up[j], 1e-15);
            EXPECT_NEAR(after.pupil_up[j], before.pupil_right[j], 1e-15);
        }
    }
}

TEST(CameraContinuousProjection, RolledFixedPupilAndOffsetProbesAgreeAcrossFilm) {
    CameraConfig config;
    config.width = 401;
    config.height = 189;
    for (const auto lens : {LensType::Pinhole, LensType::ThinLens}) {
        if (lens == LensType::ThinLens) config.focus_distance = 30;
        auto camera = CreateCamera(lens, config);
        for (double angle : {-397., 90., 23.75}) {
            const FilmRoll roll(angle);
            const auto centre = camera->ProjectFilmForObserver(201, 91, .71f, .32f, roll);
            ASSERT_TRUE(centre);
            for (const auto point :
                 {std::array{48.25, 17.125}, std::array{201., 91.}, std::array{403.5, 190.25}}) {
                const auto offset = camera->ProjectFilmOffsetForObserver(
                    201, 91, point[0] - 201, point[1] - 91, .71f, .32f, roll);
                ASSERT_TRUE(offset && offset->differential);
                const auto& ray = offset->ray;
                EXPECT_EQ(ray.aperture_right, centre->ray.aperture_right);
                EXPECT_EQ(ray.aperture_up, centre->ray.aperture_up);
                const auto q = camera_detail::FixedPupilFilmVector(
                    point[0], point[1], camera->GetConfig(), lens, centre->ray);
                const auto direction = Unit(q);
                for (int j = 0; j < 3; ++j) EXPECT_NEAR(ray.direction(j + 1), direction[j], 1e-15);
            }
        }
    }
}

TEST(CameraContinuousProjection, GeometryAndDifferentialAcrossOutputCrop) {
    CameraConfig c;
    c.width = 1280;
    c.height = 640;
    c.yaw = .13f;
    c.pitch = -.21f;
    c.roll = .09f;
    for (auto lens :
         {LensType::Pinhole, LensType::ThinLens, LensType::Fisheye, LensType::Equirectangular}) {
        auto lens_config = c;
        if (lens == LensType::ThinLens) lens_config.focus_distance = 30;
        const auto camera = CreateCamera(lens, lens_config);
        for (const auto film : {std::array<double, 2>{-12.25, -8.75},
                                {1291.3, 649.1},
                                {437.375, 255.125},
                                {640, 320}}) {
            SCOPED_TRACE(::testing::Message()
                         << camera->GetName() << ' ' << film[0] << ',' << film[1]);
            const auto projected = camera->ProjectFilmForObserver(film[0], film[1], .2f, .7f);
            ASSERT_TRUE(projected);
            ASSERT_TRUE(projected->ray.active);
            ASSERT_TRUE(projected->differential);
            const auto expected = Reference(*camera, film[0], film[1], projected->ray);
            for (unsigned i = 0; i < 3; ++i)
                EXPECT_NEAR(projected->ray.direction(i + 1), expected[i], 5e-15);
            constexpr double h = .002;
            for (unsigned col = 0; col < 2; ++col) {
                auto plus = film, minus = film;
                plus[col] += h;
                minus[col] -= h;
                const auto p = camera->ProjectFilmForObserver(plus[0], plus[1], .2f, .7f);
                const auto m = camera->ProjectFilmForObserver(minus[0], minus[1], .2f, .7f);
                ASSERT_TRUE(p);
                ASSERT_TRUE(m);
                for (unsigned i = 0; i < 3; ++i) {
                    const double fd = (p->ray.direction(i + 1) - m->ray.direction(i + 1)) / (2 * h);
                    EXPECT_NEAR(projected->differential->direction_derivative[i][col], fd, 3e-12);
                }
            }
            const auto& d = projected->differential->direction_derivative;
            const Vector cross{d[1][0] * d[2][1] - d[2][0] * d[1][1],
                               d[2][0] * d[0][1] - d[0][0] * d[2][1],
                               d[0][0] * d[1][1] - d[1][0] * d[0][1]};
            EXPECT_NEAR(projected->differential->solid_angle_density,
                        std::hypot(cross[0], cross[1], cross[2]), 2e-20);
        }
    }
}

TEST(CameraContinuousProjection, FixedPupilAndObserverArePreserved) {
    CameraConfig c;
    c.width = 1280;
    c.height = 640;
    c.focus_distance = 30;
    c.beta_x = .2;
    c.beta_y = -.1;
    c.beta_z = .3;
    ThinLensCamera camera(c);
    ForEachCameraSample(4, [&](const CameraSample& sample) {
        const auto legacy = camera.GenerateRayForObserver(0, 0, sample.image_u, sample.image_v,
                                                          sample.pupil_u, sample.pupil_v);
        const auto projection =
            camera.ProjectFilmForObserver(-3.25, 650.75, sample.pupil_u, sample.pupil_v);
        ASSERT_TRUE(projection);
        const auto& ray = projection->ray;
        EXPECT_EQ(ray.aperture_up, legacy.aperture_up);
        EXPECT_EQ(ray.aperture_right, legacy.aperture_right);
        EXPECT_EQ(ray.beta_forward, c.beta_x);
        EXPECT_EQ(ray.beta_up, c.beta_y);
        EXPECT_EQ(ray.beta_right, c.beta_z);
        for (int i = 0; i < 4; ++i) EXPECT_EQ(ray.origin(i), legacy.origin(i));
        const double distance = -c.focus_distance / ray.direction(1);
        const double t = std::tan(c.fov * static_cast<float>(std::numbers::pi) / 360.0f);
        EXPECT_NEAR(ray.aperture_right + distance * ray.direction(3),
                    (2 * -3.25 / c.width - 1) * 2 * t * c.focus_distance, 2e-13);
        EXPECT_NEAR(ray.aperture_up - distance * ray.direction(2),
                    (1 - 2 * 650.75 / c.height) * t * c.focus_distance, 2e-13);
    });
}

TEST(CameraContinuousProjection, EquirectangularSeamPolesAndSolidAngle) {
    CameraConfig config;
    config.width = 800;
    config.height = 400;
    config.fov = 180;
    config.beta_z = .2;
    auto camera = CreateCamera(LensType::Equirectangular, config);
    for (double x : {0., 12.5, 400., 799.75}) {
        for (double y : {0., 400.}) {
            auto pole = camera->ProjectFilmForObserver(x, y);
            ASSERT_TRUE(pole && pole->ray.active);
            EXPECT_EQ(pole->ray.direction(2), y == 0 ? -1 : 1);
            EXPECT_EQ(pole->ray.direction(1), 0);
            EXPECT_EQ(pole->ray.direction(3), 0);
            EXPECT_FALSE(pole->differential);
        }
        for (double y : {0.5, 100., 200., 399.5}) {
            const auto a = camera->ProjectFilmForObserver(x, y);
            const auto b = camera->ProjectFilmForObserver(x - 800, y);
            ASSERT_TRUE(a && b && a->differential && b->differential);
            SameRay(a->ray, b->ray);
            EXPECT_EQ(a->differential->direction_derivative, b->differential->direction_derivative);
            const double dy = std::numbers::pi / 400;
            EXPECT_NEAR(a->differential->solid_angle_density, dy * dy * std::sin(y * dy), 1e-18);
        }
    }
    SameRay(camera->GenerateRayForObserver(722, 215),
            camera->ProjectFilmForObserver(722.5, 215.5)->ray);
    EXPECT_EQ(camera->GenerateRay(722, 215).beta_right, 0);
    EXPECT_EQ(camera->ProjectFilmForObserver(400, 200)->ray.direction(1), -1);
    EXPECT_EQ(camera->ProjectFilmForObserver(0, 200)->ray.direction(1), 1);
    config.fov = 181;
    EXPECT_TRUE(CameraConfigIssue(LensType::Equirectangular, config));
}

TEST(CameraContinuousProjection, FisheyeCropMaskCentreAndAntipodalRim) {
    CameraConfig c;
    c.width = 100;
    c.height = 100;
    c.fov = 60;
    FisheyeCamera camera(c);
    const auto outside_crop = camera.ProjectFilmForObserver(150, 50);
    ASSERT_TRUE(outside_crop);
    EXPECT_TRUE(outside_crop->ray.active);
    EXPECT_TRUE(outside_crop->differential);
    // theta=pi occurs at normalized radius six for FOV60, rather than one.
    const auto rim = camera.ProjectFilmForObserver(350, 50);
    ASSERT_TRUE(rim);
    EXPECT_TRUE(rim->ray.active);
    EXPECT_FALSE(rim->differential);
    const auto outside_optics = camera.ProjectFilmForObserver(350.1, 50);
    ASSERT_TRUE(outside_optics);
    EXPECT_FALSE(outside_optics->ray.active);
    EXPECT_FALSE(outside_optics->differential);
    EXPECT_TRUE(IsRepresentedCameraRay(outside_optics->ray));
    c.fov = 360;
    camera.SetConfig(c);
    const auto full_rim = camera.ProjectFilmForObserver(100, 50);
    ASSERT_TRUE(full_rim);
    EXPECT_TRUE(full_rim->ray.active);
    EXPECT_FALSE(full_rim->differential);
    const auto centre = camera.ProjectFilmForObserver(50, 50);
    ASSERT_TRUE(centre);
    ASSERT_TRUE(centre->differential);
    EXPECT_EQ(centre->ray.direction(1), -1);
    const double a = static_cast<float>(std::numbers::pi);
    EXPECT_NEAR(centre->differential->solid_angle_density, a * a * .02 * .02, 2e-18);
}

TEST(CameraContinuousProjection, RefinementDeclinesLostCoordinatesAndDirections) {
    PinholeCamera camera;
    const auto small = camera.ProjectFilmOffsetForObserver(960, 540, 1e-8, -1e-8);
    ASSERT_TRUE(small);
    EXPECT_TRUE(small->differential);
    const auto zero = camera.ProjectFilmOffsetForObserver(960, 540, 0, 0);
    ASSERT_TRUE(zero);
    EXPECT_NE(small->ray.direction(3), zero->ray.direction(3));
    const auto lost = camera.ProjectFilmOffsetForObserver(960, 540, 1e-20, 0);
    ASSERT_FALSE(lost);
    EXPECT_EQ(lost.error(), CameraProjectionFailure::Unrepresentable);
    const auto partially_lost = camera.ProjectFilmOffsetForObserver(960, 540, 1e-20, .25);
    ASSERT_FALSE(partially_lost);
    EXPECT_EQ(partially_lost.error(), CameraProjectionFailure::Unrepresentable);
    const auto lost_direction =
        camera.ProjectFilmOffsetForObserver(0, 540, std::numeric_limits<double>::denorm_min(), 0);
    ASSERT_FALSE(lost_direction);
    EXPECT_EQ(lost_direction.error(), CameraProjectionFailure::Unrepresentable);
}

TEST(CameraContinuousProjection, AngularProjectionPreservesGeometricZerosForDetectorOffsets) {
    CameraConfig config;
    config.width = 4;
    config.height = 2;
    config.fov = 2;
    config.focus_distance = 50;
    const auto camera = CreateCamera(LensType::ThinLens, config);
    const auto projection = camera->ProjectFilmForObserver(.5, .5, .2f, .7f);
    ASSERT_TRUE(projection);
    ASSERT_TRUE(projection->differential);
    const auto& p = projection->differential->angular_jacobian;
    // Here y is the least-aligned reference. The second celestial axis is
    // proportional to n cross y, while vertical film displacement changes q_y.
    EXPECT_EQ(p[1][1], 0);
    const double determinant = std::fma(p[0][0], p[1][1], -p[0][1] * p[1][0]);
    ASSERT_NE(determinant, 0);
    const double sigma = (2 * std::numbers::pi / 180) / 2 * .3;
    for (const std::array<double, 2> z : {std::array<double, 2>{4, 0}, {0, 4}}) {
        const double dx = sigma * (p[1][1] * z[0] - p[0][1] * z[1]) / determinant;
        const double dy = sigma * (-p[1][0] * z[0] + p[0][0] * z[1]) / determinant;
        EXPECT_TRUE(camera->ProjectFilmOffsetForObserver(.5, .5, dx, dy, .2f, .7f));
    }
}

TEST(CameraContinuousProjection, CropTranslationDoesNotRenormalizeOrMaskProjection) {
    CameraConfig c;
    c.width = 1280;
    c.height = 640;
    for (auto lens :
         {LensType::Pinhole, LensType::ThinLens, LensType::Fisheye, LensType::Equirectangular}) {
        const auto original = CreateCamera(lens, c);
        auto larger_config = c;
        larger_config.width = 1600;
        const auto larger = CreateCamera(lens, larger_config);
        for (const double x : {-16.0, .25, 1279.75, 1296.0}) {
            const auto a = original->ProjectFilmForObserver(x, 170.25, .2f, .7f);
            // A panorama always spans one turn. Changing its width resamples
            // longitude, whereas the other cameras expand the film crop.
            const double scale = lens == LensType::Equirectangular ? 1.25 : 1.;
            const auto b =
                larger->ProjectFilmForObserver(scale == 1 ? x + 160 : x * scale, 170.25, .2f, .7f);
            ASSERT_TRUE(a);
            ASSERT_TRUE(b);
            ASSERT_TRUE(a->differential);
            ASSERT_TRUE(b->differential);
            for (int i = 1; i < 4; ++i)
                EXPECT_NEAR(a->ray.direction(i), b->ray.direction(i), 5e-16);
            EXPECT_NEAR(a->differential->solid_angle_density,
                        scale * b->differential->solid_angle_density, 2e-20);
        }
    }
}

TEST(CameraContinuousProjection, OriginalPacketsKeepLegacyValuesWithExplicitSmoothRoundoff) {
    CameraConfig c;
    c.width = 1920;
    c.height = 1080;
    c.yaw = .17f;
    c.pitch = -.11f;
    c.roll = .07f;
    c.beta_x = .2;
    double maximum_difference = 0;
    for (auto lens :
         {LensType::Pinhole, LensType::ThinLens, LensType::Fisheye, LensType::Equirectangular}) {
        auto lens_config = c;
        if (lens == LensType::ThinLens) lens_config.focus_distance = 30;
        const auto camera = CreateCamera(lens, lens_config);
        ForEachCameraSample(4, [&](const CameraSample& sample) {
            for (const auto pixel : {std::array<int, 2>{0, 0}, {1919, 1079}, {713, 431}}) {
                const auto before =
                    camera->GenerateRayForObserver(pixel[0], pixel[1], sample.image_u,
                                                   sample.image_v, sample.pupil_u, sample.pupil_v);
                const auto smooth = camera->ProjectFilmForObserver(
                    pixel[0] + static_cast<double>(sample.image_u),
                    pixel[1] + static_cast<double>(sample.image_v), sample.pupil_u, sample.pupil_v);
                ASSERT_TRUE(smooth);
                ASSERT_TRUE(smooth->ray.active);
                const auto after =
                    camera->GenerateRayForObserver(pixel[0], pixel[1], sample.image_u,
                                                   sample.image_v, sample.pupil_u, sample.pupil_v);
                SameRay(before, after);
                for (int i = 1; i < 4; ++i)
                    maximum_difference =
                        std::max(maximum_difference,
                                 std::abs(before.direction(i) - smooth->ray.direction(i)));
                EXPECT_EQ(before.aperture_up, smooth->ray.aperture_up);
                EXPECT_EQ(before.aperture_right, smooth->ray.aperture_right);
            }
        });
    }
    // An explicit compatibility budget for legacy float projection arithmetic,
    // not a detector/transport accuracy allowance. No coordinate snapping.
    EXPECT_GT(maximum_difference, 1e-10);
    EXPECT_LT(maximum_difference, 1e-6);
    RecordProperty("maximum_legacy_smooth_direction_difference", maximum_difference);
}

TEST(CameraContinuousProjection, InvalidAndUnsupportedProjectionPublishesNoRay) {
    PinholeCamera camera;
    for (double bad :
         {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        const auto result = camera.ProjectFilmForObserver(bad, 0);
        ASSERT_FALSE(result);
        EXPECT_EQ(result.error(), CameraProjectionFailure::InvalidInput);
    }
    for (float bad : {-1.0f, 1.0f, std::numeric_limits<float>::quiet_NaN()}) {
        const auto result = camera.ProjectFilmForObserver(0, 0, bad, .5f);
        ASSERT_FALSE(result);
        EXPECT_EQ(result.error(), CameraProjectionFailure::InvalidInput);
    }
    const auto overflow = camera.ProjectFilmForObserver(std::numeric_limits<double>::max(), 0);
    ASSERT_FALSE(overflow);
    EXPECT_EQ(overflow.error(), CameraProjectionFailure::Arithmetic);
    class Custom final : public ICamera {
      public:
        CameraRay GenerateRay(int x, int y, float u, float v, float pu, float pv) const override {
            return delegate.GenerateRay(x, y, u, v, pu, pv);
        }
        LensType GetLensType() const override { return LensType::Pinhole; }
        const char* GetName() const override { return "custom"; }
        const CameraConfig& GetConfig() const override { return delegate.GetConfig(); }
        void SetConfig(const CameraConfig& c) override { delegate.SetConfig(c); }

      private:
        PinholeCamera delegate;
    } custom;
    const auto unsupported = custom.ProjectFilmForObserver(0, 0);
    ASSERT_FALSE(unsupported);
    EXPECT_EQ(unsupported.error(), CameraProjectionFailure::Unsupported);
}
}  // namespace sirius::core::test
