#pragma once

// Physical temperature scale and emergent spectrum of a thin black-hole disk.
//
//   Physical model  Page-Thorne flux with the accretion rate fixed by the
//                   Eddington ratio and the radiative efficiency at the spin.
//   Approximation   A colour-corrected (diluted) blackbody, and the linear fit
//                   to the grey electron-scattering atmosphere.
//
// The Eddington scale replaces the operator's temperature scale and nothing
// else: the tracer keeps its dimensionless profile, normalised at 1.5 r_in.
// The atmosphere is applied once, after every temperature perturbation, to
// linear-light thin-disk emission. It must not be combined with polarisation,
// which already carries the same angular intensity, or with the volume.

#include "sirius/core/constants.h"
#include "sirius/core/disk/novikov_thorne_disk.h"
#include "sirius/core/kerr_orbits.h"
#include "sirius/core/polarisation/stokes.h"
#include "sirius/core/spectral/blackbody_laws.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>

namespace sirius::core {

namespace disk_physics {

// CODATA 2018.
inline constexpr double kProtonMass = 1.67262192369e-27;          // [kg]
inline constexpr double kThomsonCrossSection = 6.6524587321e-29;  // [m^2]

// Spin limit of the live renderer; Thorne (1974) finds that photon capture
// stops thin-disk accretion near the same value.
inline constexpr double kMaximumSpin = 0.998;

}  // namespace disk_physics

// Rest-mass fraction radiated by a zero-torque disk that ends at the ISCO,
// 1 - E_isco, for signed spin a/M (negative: retrograde). The ISCO energy obeys
// E^2 = 1 - 2M/(3 r_isco) on both branches (Bardeen, Press & Teukolsky 1972).
// Photons recaptured by the hole are ignored.
[[nodiscard]] inline std::optional<double> KerrRadiativeEfficiency(double spin) {
    if (!(std::abs(spin) <= disk_physics::kMaximumSpin)) return std::nullopt;
    const auto isco = relativity::TryKerrIscoRadius(1.0, spin);
    if (!isco) return std::nullopt;
    const double deficit = 2.0 / (3.0 * *isco);
    return deficit / (1.0 + std::sqrt(1.0 - deficit));
}

// Eddington luminosity of ionised hydrogen, 4 pi G M m_p c / sigma_T [W].
[[nodiscard]] inline double EddingtonLuminosity(double mass_solar) {
    return 4.0 * std::numbers::pi * constants::physical::kGmSun * mass_solar *
           disk_physics::kProtonMass * constants::physical::kSpeedOfLight /
           disk_physics::kThomsonCrossSection;
}

struct EddingtonDisk {
    double mass_solar = 10.0;
    // Bolometric luminosity over the Eddington luminosity. The thin-disk
    // assumption weakens above about 0.3; values to one remain representable.
    double eddington_ratio = 0.1;
    double spin = 0.0;  // Signed a/M; negative is retrograde.

    [[nodiscard]] bool Valid() const {
        return mass_solar >= 1.0 && mass_solar <= 1.0e11 && eddington_ratio >= 1.0e-6 &&
               eddington_ratio <= 1.0 && std::abs(spin) <= disk_physics::kMaximumSpin;
    }

    // Page-Thorne disk in SI units, with Mdot = ratio L_Edd / (efficiency c^2).
    [[nodiscard]] std::optional<AccretionDiskD> Model(double outer_radius_m = 500.0) const {
        if (!Valid()) return std::nullopt;
        const auto efficiency = KerrRadiativeEfficiency(spin);
        if (!efficiency) return std::nullopt;
        constexpr double c = constants::physical::kSpeedOfLight;
        const double rate_kg_per_second =
            eddington_ratio * EddingtonLuminosity(mass_solar) / (*efficiency * c * c);
        AccretionDiskD::Config config;
        config.M = mass_solar;
        config.a_star = spin;
        config.Mdot = rate_kg_per_second * AccretionDiskD::kSecondsPerJulianYear /
                      constants::physical::kSolarMass;
        config.r_outer = outer_radius_m;
        if (!AccretionDiskD::IsRepresentedConfig(config)) return std::nullopt;
        return AccretionDiskD(config);
    }

    // Effective temperature [K] at 1.5 times the ISCO radius: exactly the
    // quantity that the renderer calls the disk temperature scale.
    [[nodiscard]] std::optional<double> ReferenceTemperature() const {
        const auto disk = Model();
        if (!disk) return std::nullopt;
        const double kelvin = disk->Temperature(constants::disk::kTemperatureReferenceRadiusRatio *
                                                disk->InnerRadius());
        if (!std::isfinite(kelvin) || !(kelvin > 0.0)) return std::nullopt;
        return kelvin;
    }
};

// Colour temperature over effective temperature. Electron scattering lets
// photons escape from hotter layers, so the spectrum is close to a blackbody at
// f T_eff diluted by f^-4, which leaves the total flux unchanged.
struct ColourCorrection {
    enum class Model {
        None,
        // One factor for the whole disk. The 1.7 default is the usual value for
        // stellar-mass holes (Shimura & Takahara 1995).
        Fixed,
        // Fit of Done et al. (2012, MNRAS 420, 1848), equations 1 and 2. They
        // use the disk's peak temperature; applying it to each annulus is an
        // approximation made here.
        Done2012,
    };
    Model model = Model::None;
    double fixed_factor = 1.7;

    [[nodiscard]] bool Valid() const {
        return (model == Model::None || model == Model::Fixed || model == Model::Done2012) &&
               fixed_factor >= 1.0 && fixed_factor <= 3.0;
    }

    [[nodiscard]] double Factor(double effective_kelvin) const {
        if (model == Model::None) return 1.0;
        if (model == Model::Fixed) return fixed_factor;
        constexpr double kOnsetKelvin = 3.0e4;
        if (!(effective_kelvin > kOnsetKelvin)) return 1.0;
        // The published branches differ by 2 per cent where they meet at 1e5 K.
        // Taking the smaller joins them without a step in brightness.
        const double kilo_electron_volts =
            spectral::ThermalEnergyKiloElectronVolts(effective_kelvin);
        return std::max(1.0, std::min(std::pow(effective_kelvin / kOnsetKelvin, 0.82),
                                      std::pow(72.0 / kilo_electron_volts, 1.0 / 9.0)));
    }
};

struct ThinDiskAtmosphere {
    ColourCorrection colour{};
    bool limb_darkening = false;

    // Multiply the emitted temperature by temperature_ratio before the colour
    // mode, form the bolometric intensity from that product, then multiply the
    // resulting linear RGB by radiance_scale.
    struct Emission {
        float temperature_ratio = 1.0f;
        float radiance_scale = 1.0f;
    };

    [[nodiscard]] bool Active() const {
        return limb_darkening || colour.model != ColourCorrection::Model::None;
    }

    // emission_cosine is measured from the disk normal in the gas frame. The
    // angular law averages to one over the emitted hemispheric flux.
    [[nodiscard]] std::optional<Emission> Evaluate(double effective_kelvin,
                                                   float emission_cosine) const {
        if (!Active()) return Emission{};
        if (!colour.Valid() || !std::isfinite(effective_kelvin) || effective_kelvin < 0.0) {
            return std::nullopt;
        }
        const double factor = colour.Factor(effective_kelvin);
        const double square = factor * factor;
        Emission emission{static_cast<float>(factor), static_cast<float>(1.0 / (square * square))};
        if (limb_darkening) {
            const auto angular =
                polarised_emission::ChandrasekharElectronScatteringAtmosphere(emission_cosine);
            if (!angular) return std::nullopt;
            emission.radiance_scale *= angular->intensity_scale;
        }
        return emission;
    }
};

}  // namespace sirius::core
