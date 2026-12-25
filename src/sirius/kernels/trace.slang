// Per-pixel geodesic tracer, the Vulkan render path. Each thread renders one
// pixel of a TILE: it builds the camera null ray, integrates it through the
// dispatched metric family in the Cartesian chart, and terminates on horizon
// capture or escape. Captured rays shade black (the shadow); escaping rays shade
// by their asymptotic direction against the starfield; an optional thin disk
// adds Novikov-Thorne blackbody emission with g^4 relativistic beaming where the
// geodesic crosses the equatorial plane. Volumetric mode instead integrates
// emission/absorption through every geodesic segment, with the same optional
// procedural density modulation represented by the CPU tracer.
// The kernel returns LINEAR radiance per pixel; tonemapping and grading are the
// host display pipeline's job.
//
// This is render orchestration, not a physics authority: the metric,
// Christoffel, integrator, blackbody, and disk-redshift routines it calls are
// the ported authorities in the gr_* modules. Termination radii and adaptive
// tolerances arrive through the host/session ABI or are explicit per-precision
// device policy pinned by the live kernel-parity probes.
//
// Metric dispatch (params[2]) matches the registry gpu_supported set the render
// session wires: Kerr-Schild family (Minkowski/Schwarzschild/Kerr), the
// Alcubierre warp family, and the zero-tidal Ellis wormhole through its exact
// isotropic Cartesian chart (gr_metrics GetMorrisThorneCartesian*, mirroring
// the CPU render authority; explicit dark one-sheet or traversing two-sheet
// topology).
//
// Buffer ABI (bound 0..6 in declaration order):
//   0 radiance   : RWStructuredBuffer<float>, tileWidth*tileHeight*4 (RGBA/px).
//   1 params     : StructuredBuffer<float>, layout documented below.
//   2 starfield  : StructuredBuffer<uint>, packed RGBA8 equirectangular texels
//                  (R | G<<8 | B<<16 | A<<24), size starfieldWidth*starfieldHeight;
//                  bound with a 1-texel dummy when starfieldEnabled is 0.
//   3 pointStars : StructuredBuffer<float>, eight floats per StarEntry.
//   4 pointOffsets/5 pointIndices: the exact latitude/longitude CSR index
//                  built by core::StarfieldSpatialIndex; dummy buffers when
//                  pointStarfieldEnabled is 0.
//   6 continuation: one TraceContinuation per active region-relative pixel.
// params[68]: 0 Init, 1 Advance (at most one attempt), 2 Finalize.
// params[69]: bit-preserving uint epoch, decoded with asuint. Original params
// 0..67 remain fixed throughout each sample; each replay starts with Init.
// 70: flags for film roll (1), near sky (2), opposite sky (4), bolometric
// disk look (8).
// 71..72: roll cosine and sine. 73..79 and 80..86: sky yaw, pitch, roll
// cosine/sine pairs and linear gain. These are constant throughout a sample.
import gr_types;
import gr_metrics;
import gr_integrator;
import gr_deviation;
import gr_camera;
import gr_disk;
import gr_trace_event;
import gr_ellis_topology;
import gr_point_star;
import gr_trace_continuation;

RWStructuredBuffer<float> radiance;  // binding 0
StructuredBuffer<float> params;      // binding 1
StructuredBuffer<uint> starfield;    // binding 2
StructuredBuffer<float> pointStars;  // binding 3
StructuredBuffer<uint> pointOffsets; // binding 4
StructuredBuffer<uint> pointIndices; // binding 5
RWStructuredBuffer<TraceContinuation> continuation; // binding 6

// Kernel-side metric dispatch ids (subset of gr_types kMetric*; the ids the
// render session emits). Kept local so this file reads without cross-reference.
static const uint kDispatchKerrSchild = 0;
static const uint kDispatchWarpDrive = 2;
static const uint kDispatchMorrisThorne = 3;

float3 P3(uint base) { return float3(params[base], params[base + 1], params[base + 2]); }

// Smooth escape-direction background: a bounded gradient so the escaped field is
// finite and non-constant across directions (the smoke gate, and the analytic
// background the CPU-vs-Vulkan parity gate compares against). Used when no
// starfield texture is uploaded (starfieldEnabled == 0).
float3 SampleBackgroundGradient(float3 dir) {
    return float3(0.5f, 0.5f, 0.5f) + 0.5f * dir;
}

// Unpack one packed-RGBA8 starfield texel to linear-ish [0,1] RGB, matching the
// CPU path's byte/255 read (RenderSession::SampleStarfield).
float3 StarfieldTexel(int x, int y, int width) {
    uint packed = starfield[y * width + x];
    float r = float(packed & 0xFFu) / 255.0f;
    float g = float((packed >> 8) & 0xFFu) / 255.0f;
    float b = float((packed >> 16) & 0xFFu) / 255.0f;
    return float3(r, g, b);
}

// As on the host, preserve signed zeros on an identity axis at the sky seam.
float2 RotatePair(float2 v, float c, float s) {
    if (c == 1.0f && s == 0.0f) return v;
    return float2(c * v.x - s * v.y, s * v.x + c * v.y);
}

// Equirectangular bilinear lookup as in RenderSession::SampleStarfield.
// Use both components for colatitude to retain precision near the poles
// and avoid low-accuracy device acos approximations on high resolution skies.
float3 SampleStarfield(float3 dir, int width, int height) {
    float len = length(dir);
    if (len < 1e-10f) {
        return float3(0.001f, 0.001f, 0.001f);
    }
    float3 d = dir / len;

    float transverse = length(d.xy);
    float theta = atan2(transverse, d.z);
    float phi = transverse > 0.0f ? atan2(d.y, d.x) : 0.0f;
    if (phi < 0.0f) phi += TWO_PI;

    float u = phi / TWO_PI;
    float v = theta / PI;

    float px = u * float(width - 1);
    float py = v * float(height - 1);

    int x0 = int(floor(px));
    int y0 = int(floor(py));
    int x1 = min(x0 + 1, width - 1);
    int y1 = min(y0 + 1, height - 1);

    float fx = px - float(x0);
    float fy = py - float(y0);

    float3 c00 = StarfieldTexel(x0, y0, width);
    float3 c10 = StarfieldTexel(x1, y0, width);
    float3 c01 = StarfieldTexel(x0, y1, width);
    float3 c11 = StarfieldTexel(x1, y1, width);

    float w00 = (1.0f - fx) * (1.0f - fy);
    float w10 = fx * (1.0f - fy);
    float w01 = (1.0f - fx) * fy;
    float w11 = fx * fy;

    return c00 * w00 + c10 * w10 + c01 * w01 + c11 * w11;
}

float3 SampleOrientedSky(float3 dir, int width, int height, bool opposite) {
    uint flags = uint(params[70]);
    if ((flags & (opposite ? 4u : 2u)) == 0u)
        return SampleStarfield(dir, width, height);

    // Pull back the mapped terminal direction in the same order as SkyOrientation.
    uint offset = opposite ? 80u : 73u;
    dir.xy = RotatePair(dir.xy, params[offset], -params[offset + 1]);
    dir.zx = RotatePair(dir.zx, params[offset + 2], -params[offset + 3]);
    dir.yz = RotatePair(dir.yz, params[offset + 4], -params[offset + 5]);
    return params[offset + 6] * SampleStarfield(dir, width, height);
}

// Shader counterpart of KerrSchildSkyAxes in core/observer_frame.h. The spatial
// metric is I + H l l^T with unit l, whose inverse square root supplies the
// fixed sky axes e_i = delta_i - (1 - 1/s) l_i l, s = sqrt(1 + H). Unlike the
// ordered camera seeds they rotate with every isometry of the metric.
void SetKerrSchildSkyAxes(Real metric[4][4], inout CameraObserverFrame frame) {
    const Real one = Real(1.0f);
    Real root = sqrt(metric[1][1] + metric[2][2] + metric[3][3] - Real(2.0f));
    Real scale = one / (root * (root + one));
    frame.forward = MakeVec4Cart(Real(0.0f), one - scale * (metric[1][1] - one),
                                 -scale * metric[1][2], -scale * metric[1][3]);
    frame.up = MakeVec4Cart(Real(0.0f), -scale * metric[2][1],
                            one - scale * (metric[2][2] - one), -scale * metric[2][3]);
    frame.right = MakeVec4Cart(Real(0.0f), -scale * metric[3][1], -scale * metric[3][2],
                               one - scale * (metric[3][3] - one));
}

float3 PointStarColor(uint starIndex) {
    uint base = starIndex * 8u;
    float temperature = pointStars[base + 6u];
    return BlackbodyColor(temperature);
}

void AccumulatePointStarCell(int thetaBin, int phiBin, float3 dir,
                             float3 tangentA, float3 tangentB, float cutoff,
                             float cosOrientation, float sinOrientation,
                             float invMajorSquared, float invMinorSquared,
                             float brightnessScale, inout float3 color) {
    static const int kPhiBins = 512;
    uint cell = uint(thetaBin * kPhiBins + phiBin);
    for (uint at = pointOffsets[cell]; at < pointOffsets[cell + 1u]; ++at) {
        uint starIndex = pointIndices[at];
        uint base = starIndex * 8u;
        float3 starDirection = float3(pointStars[base], pointStars[base + 1u],
                                     pointStars[base + 2u]);
        float weight = PointStarAngularWeight(
            dir, starDirection, tangentA, tangentB, cutoff, cosOrientation,
            sinOrientation, invMajorSquared, invMinorSquared);
        if (weight == 0.0f) continue;
        float intensity = pow(10.0f, -0.4f * pointStars[base + 4u]) *
                          weight * brightnessScale;
        color += PointStarColor(starIndex) * intensity;
    }
}

// Exact GPU counterpart of the elliptical
// StarfieldGenerator::AccumulateThroughBeam. The CSR cells use the major axis
// as a conservative circular candidate set; the tangent-plane anisotropic
// Gaussian is the represented star-field decision.
float3 SamplePointStarfield(float3 direction, float sigmaMajor, float sigmaMinor,
                            float orientation, float brightnessScale) {
    static const int kThetaBins = 256;
    static const int kPhiBins = 512;
    float lengthDirection = length(direction);
    if (lengthDirection < 1e-20f || sigmaMajor <= 0.0f || sigmaMinor <= 0.0f)
        return float3(0.0f);
    float3 dir = direction / lengthDirection;
    float3 tangentA;
    float3 tangentB;
    MakeCelestialTangentBasis(direction, tangentA, tangentB);
    float theta = atan2(length(dir.xy), dir.z);
    float phi = atan2(dir.y, dir.x);
    if (phi < 0.0f) phi += TWO_PI;
    float major = max(sigmaMajor, sigmaMinor);
    float minor = min(sigmaMajor, sigmaMinor);
    float cutoff = min(4.0f * major, PI);
    int firstTheta = clamp(int(floor(max(theta - cutoff, 0.0f) / PI * kThetaBins)) - 1,
                           0, kThetaBins - 1);
    int lastTheta = clamp(int(floor(min(theta + cutoff, PI) / PI * kThetaBins)) + 1,
                          0, kThetaBins - 1);

    float phiHalfWidth = PI;
    float sinTheta = sin(theta);
    if (theta > cutoff && PI - theta > cutoff && sinTheta > 1.0e-8f) {
        phiHalfWidth = asin(clamp(sin(cutoff) / sinTheta, 0.0f, 1.0f));
    }
    float phiBinWidth = TWO_PI / float(kPhiBins);
    int centrePhi = min(int(floor(phi / TWO_PI * kPhiBins)), kPhiBins - 1);
    int phiRadius = min(int(ceil(phiHalfWidth / phiBinWidth)) + 1, kPhiBins);
    bool allPhi = 2 * phiRadius + 1 >= kPhiBins;
    float invMajorSquared = 1.0f / (major * major);
    float invMinorSquared = 1.0f / (minor * minor);
    float cosOrientation = cos(orientation);
    float sinOrientation = sin(orientation);
    float3 color = float3(0.0f);

    for (int thetaBin = firstTheta; thetaBin <= lastTheta; ++thetaBin) {
        if (allPhi) {
            for (int phiBin = 0; phiBin < kPhiBins; ++phiBin) {
                AccumulatePointStarCell(
                    thetaBin, phiBin, direction, tangentA, tangentB, cutoff,
                    cosOrientation, sinOrientation, invMajorSquared,
                    invMinorSquared, brightnessScale, color);
            }
        } else {
            for (int delta = -phiRadius; delta <= phiRadius; ++delta) {
                int phiBin = (centrePhi + delta) % kPhiBins;
                if (phiBin < 0) phiBin += kPhiBins;
                AccumulatePointStarCell(
                    thetaBin, phiBin, direction, tangentA, tangentB, cutoff,
                    cosOrientation, sinOrientation, invMajorSquared,
                    invMinorSquared, brightnessScale, color);
            }
        }
    }
    return color;
}

// Deterministic procedural-noise authority mirrored from core/disk/turbulence.h. The
// config surface currently exposes the feature toggle only, so these are the
// exact shared defaults rather than a second operator-visible parameter set.
uint TurbulenceHash(uint x, uint y, uint z, uint seed) {
    uint h = seed;
    h ^= x * 374761393u;
    h ^= y * 668265263u;
    h ^= z * 1013904223u;
    h = ((h >> 16u) ^ h) * 2654435761u;
    h = ((h >> 16u) ^ h) * 2654435761u;
    return h;
}

float3 TurbulenceGradient(uint h) {
    static const float3 gradients[12] = {
        float3(1.0f, 1.0f, 0.0f), float3(-1.0f, 1.0f, 0.0f),
        float3(1.0f, -1.0f, 0.0f), float3(-1.0f, -1.0f, 0.0f),
        float3(1.0f, 0.0f, 1.0f), float3(-1.0f, 0.0f, 1.0f),
        float3(1.0f, 0.0f, -1.0f), float3(-1.0f, 0.0f, -1.0f),
        float3(0.0f, 1.0f, 1.0f), float3(0.0f, -1.0f, 1.0f),
        float3(0.0f, 1.0f, -1.0f), float3(0.0f, -1.0f, -1.0f)
    };
    return gradients[h % 12u];
}

float TurbulenceFade(float t) {
    return t * t * t * (t * (t * 6.0f - 15.0f) + 10.0f);
}

float TurbulencePerlin(float3 p, uint seed) {
    int3 cell = int3(floor(p));
    float3 f = p - float3(cell);
    float3 fade = float3(TurbulenceFade(f.x), TurbulenceFade(f.y), TurbulenceFade(f.z));
    float corner[8];
    for (int z = 0; z <= 1; ++z) {
        for (int y = 0; y <= 1; ++y) {
            for (int x = 0; x <= 1; ++x) {
                int slot = z * 4 + y * 2 + x;
                float3 delta = f - float3(float(x), float(y), float(z));
                corner[slot] = dot(
                    TurbulenceGradient(TurbulenceHash(uint(cell.x + x), uint(cell.y + y),
                                                      uint(cell.z + z), seed)),
                    delta);
            }
        }
    }
    float x00 = lerp(corner[0], corner[1], fade.x);
    float x10 = lerp(corner[2], corner[3], fade.x);
    float x01 = lerp(corner[4], corner[5], fade.x);
    float x11 = lerp(corner[6], corner[7], fade.x);
    return lerp(lerp(x00, x10, fade.y), lerp(x01, x11, fade.y), fade.z);
}

float TurbulenceDensityFactor(float3 p) {
    float value = 0.0f;
    float octaveAmplitude = 1.0f;
    float frequency = 0.2f;  // 1 / default outer_scale_M (5 M).
    float totalAmplitude = 0.0f;
    for (uint octave = 0u; octave < 6u; ++octave) {
        value += octaveAmplitude *
                 TurbulencePerlin(p * frequency, 12345u + octave);
        totalAmplitude += octaveAmplitude;
        octaveAmplitude *= 0.5f;
        frequency *= 2.0f;
    }
    return max(1.0f + 0.3f * value / totalAmplitude, 0.01f);
}

float VolumeScaleHeight(float r, float innerRadius, float hOverR, float hPower) {
    if (r <= 0.0f || innerRadius <= 0.0f) return 0.0f;
    float localHOverR = clamp(hOverR * pow(r / innerRadius, hPower), 0.01f, 0.5f);
    return localHOverR * r;
}

bool IsInsideVolumeDisk(float cylindricalR, float z, float innerRadius,
                        float outerRadius, float hOverR, float hPower) {
    if (cylindricalR < innerRadius || cylindricalR > outerRadius) return false;
    float H = VolumeScaleHeight(cylindricalR, innerRadius, hOverR, hPower);
    return abs(z) <= 3.0f * H;
}

float VolumeDiskTemperature(float cylindricalR, float z, float innerRadius,
                            float innerTemperature, int temperatureModel,
                            float M, float aStar, float hOverR, float hPower) {
    float midplane = temperatureModel == 1
        ? ShakuraSunyaevTemperature(innerTemperature, cylindricalR, innerRadius)
        : FullPageThorneTemperature(innerTemperature, cylindricalR, innerRadius, M, aStar);
    // Vertically isothermal closure. z, hOverR, and hPower define membership
    // and opacity only; no synthetic atmosphere-temperature law is implied.
    return max(midplane, 0.0f);
}

Real EvaluateCubic(Real coefficientA, Real coefficientB, Real coefficientC,
                   Real coefficientD, Real fraction) {
    return ((coefficientA * fraction + coefficientB) * fraction + coefficientC) *
               fraction +
           coefficientD;
}

// Integrate one geodesic segment using the same midpoint transfer recurrence as
// GeodesicTracer::AccumulateVolumetricEmission.
bool AccumulateVolumeSegment(Vec4Cart start, Vec4Cart finish,
                             Vec4Cart startVelocity, Vec4Cart finishVelocity,
                             Real affineLength, int sampleCount,
                             bool volumeEnabled, bool turbulenceEnabled,
                             bool dopplerBeaming, float innerRadius,
                             float outerRadius, float innerTemperature,
                             int temperatureModel, float M, float a,
                             float aStar, float hOverR, float hPower,
                             float tauMidplane, float observerFrequency, bool pastHorizonChart,
                             bool bolometric, inout float opticalDepth,
                             inout float3 emission) {
    if (affineLength <= 0.0f || opticalDepth >= 10.0f) return true;
    float referencePeak = 0.0f;
    float deltaLambda = float(affineLength) / float(sampleCount);
    for (int sample = 0; sample < sampleCount; ++sample) {
        Real fraction = Real((float(sample) + 0.5f) / float(sampleCount));
        Vec4Cart position = AcceptedSegmentPosition(
            start, startVelocity, finish, finishVelocity, affineLength, fraction);
        Vec4Cart photonVelocity = AcceptedSegmentTangent(
            start, startVelocity, finish, finishVelocity, affineLength, fraction);
        float3 point = float3(float(position.x), float(position.y), float(position.z));
        float diskR =
            float(ComputeKerrRadiusCart(point.x, point.y, point.z, Real(a)));

        float diskDeltaTau = 0.0f;
        float3 diskSource = float3(0.0f);

        if (volumeEnabled &&
            IsInsideVolumeDisk(diskR, point.z, innerRadius, outerRadius,
                               hOverR, hPower)) {
            // Matter and its azimuth-dependent turbulence are defined in the
            // public ingoing chart, at this same accepted midpoint.
            if (pastHorizonChart) {
                KerrPastHorizonMap map;
                if (!BuildKerrPastHorizonMap(position, Real(M), Real(a), map)) return false;
                photonVelocity = MapKerrPastHorizonVector(map, photonVelocity);
                position = map.position;
                point = float3(float(position.x), float(position.y), float(position.z));
            }
            float H = VolumeScaleHeight(diskR, innerRadius, hOverR, hPower);
            float diskOpacity = TruncatedGaussianOpacityDensity(
                tauMidplane, diskR, innerRadius, H, point.z);
            if (turbulenceEnabled) {
                // Match the CPU authority: its procedural field is defined in
                // (Kerr radial coordinate, azimuth, z), not the oblate
                // Kerr-Schild Cartesian transverse radius.
                float diskPhi = atan2(point.y, point.x);
                float3 turbulencePoint =
                    float3(diskR * cos(diskPhi), diskR * sin(diskPhi), point.z);
                diskOpacity *= TurbulenceDensityFactor(turbulencePoint);
            }
            float temperature =
                VolumeDiskTemperature(diskR, point.z, innerRadius,
                                      innerTemperature, temperatureModel, M,
                                      aStar, hOverR, hPower);
            if (isfinite(diskOpacity) && diskOpacity > 0.0f) {
                // Avoid a metric evaluation for empty samples. Every accepted
                // segment is still midpoint-sampled, matching the CPU path.
                Real localMetric[4][4];
                Real localInverse[4][4];
                GetKerrSchildFamilyMetric(
                    position, M, a, 0.0f, 0.0f, localMetric, localInverse);
                float energy;
                float angularMomentum;
                if (!KerrPhotonKillingQuantitiesCart(
                        position, photonVelocity, localMetric, energy, angularMomentum)) {
                    continue;
                }
                float sqrtM = sqrt(M);
                float omega = sqrtM / (pow(diskR, 1.5f) + a * sqrtM);
                float cosTheta = point.z / diskR;
                float4 emitterTransfer;
                float4 zamoTransfer;
                if (!TryKerrStationaryFrameFrequencyTransfer(
                        observerFrequency, energy, angularMomentum, M, a, diskR,
                        cosTheta, omega, emitterTransfer) ||
                    !KerrZamoFrequencyTransfer(
                        observerFrequency, energy, angularMomentum, M, a, diskR,
                        cosTheta, zamoTransfer)) {
                    continue;
                }
                Vec4Cart emitter = MakeVec4Cart(
                    Real(emitterTransfer.w),
                    Real(-emitterTransfer.w * omega * point.y),
                    Real(emitterTransfer.w * omega * point.x), Real(0.0f));
                float emittedFrequency = emitterTransfer.y;
                diskDeltaTau = diskOpacity * emittedFrequency * deltaLambda;
                // The zero-torque dark buffer retains matter and extinction;
                // only its emissivity is zero.
                if (isfinite(temperature) && temperature > 0.0f) {
                    float sourceFrequency = dopplerBeaming ? emittedFrequency : zamoTransfer.y;
                    float gFactor = observerFrequency / sourceFrequency;
                    if (!bolometric && referencePeak == 0.0f)
                        referencePeak = VisibleBandPeak(innerTemperature);
                    diskSource = ObservedDiskRadiance(temperature, gFactor, innerTemperature,
                                                      bolometric, referencePeak);
                }
            }
        }

        float uncappedDeltaTau = diskDeltaTau;
        if (uncappedDeltaTau <= 0.0f) continue;
        float deltaTau = min(uncappedDeltaTau, 10.0f - opticalDepth);
        float3 source = diskSource;
        float absorbedFraction = GreyLayerAbsorbedFraction(deltaTau);
        emission += exp(-opticalDepth) * source * absorbedFraction;
        opticalDepth += deltaTau;
        if (opticalDepth >= 10.0f) break;
    }
    return true;
}

[shader("compute")]
[numthreads(8, 8, 1)]
void ComputeMain(uint3 tid: SV_DispatchThreadID) {
    int imageWidth = int(params[0]);
    int imageHeight = int(params[1]);
    uint metricId = uint(params[2]);

    int tileOriginX = int(params[31]);
    int tileOriginY = int(params[32]);
    int tileWidth = int(params[33]);
    int tileHeight = int(params[34]);

    int tx = int(tid.x);
    int ty = int(tid.y);
    if (tx >= tileWidth || ty >= tileHeight) return;

    int ix = tileOriginX + tx;
    int iy = tileOriginY + ty;
    if (ix >= imageWidth || iy >= imageHeight) return;

    float M = params[3];
    float a = params[4];
    float Q = params[5];
    float Lambda = params[6];

    float3 camPos = P3(7);
    float3 camDir = P3(10);
    float3 camRight = P3(13);
    float3 camUp = P3(16);
    float fov = params[19];
    float aspect = params[20];

    int maxSteps = int(params[21]);
    float stepScale = params[22];
    float minStep = params[23];
    float maxStep = params[24];
    float escapeRadius = params[25];
    float captureFactor = params[26];

    bool diskEnabled = params[27] > 0.5f;
    float innerRadius = params[28];
    float outerRadius = params[29];
    float innerTemperature = params[30];

    bool starfieldEnabled = params[35] > 0.5f;
    int starfieldWidth = int(params[36]);
    int starfieldHeight = int(params[37]);

    float warpVs = params[38];
    float warpSigma = params[39];
    float warpR = params[40];

    // Morris-Thorne (dispatch id 3): throat radius and shape selector
    // (0 Ellis, 1 zero-tidal, 2 absurdly benign); Phi0 = 0 is the zero-tidal
    // subclass the CPU authority carries.
    float throatB0 = params[42];
    int wormShape = int(params[43]);
    float sampleU = params[44];
    float sampleV = params[45];
    float sampleIndex = params[46];
    float3 cameraBeta = P3(47);
    int temperatureModel = int(params[50]);  // 0 Page/Novikov-Thorne, 1 Shakura-Sunyaev.
    bool dopplerBeaming = params[51] > 0.5f;
    int lensModel = int(params[52]);  // 0 pinhole, 1 thin lens, 2 host-projected equidistant film.
    float focalLength = params[53];
    float aperture = params[54];
    float focusDistance = params[55];
    bool pointStarfieldEnabled = params[56] > 0.5f;
    float pixelAngularSize = params[57];
    float pointBrightnessScale = params[58];
    bool volumeEnabled = params[59] > 0.5f;
    float volumeHOverR = params[60];
    float volumeHPower = params[61];
    float volumeTauMidplane = params[62];
    int volumeSamples = int(params[63]);
    bool turbulenceEnabled = params[64] > 0.5f;
    bool twoSheetWormhole = params[65] > 0.5f;
    bool bolometricDisk = (uint(params[70]) & 8u) != 0u;

    // Ray bundles: retain four canonical transverse columns through the render
    // loop and report the beam's transverse ellipse. Default off (params[41]==0)
    // leaves the RGBA output untouched, so the parity and pinned renders do not
    // move. Uses gr_deviation's full-Riemann acceleration (DNGR eq A.19) in the
    // same Cartesian chart the integrator runs in.
    bool beamsEnabled = params[41] > 0.5f;

    uint slot = uint(ty * tileWidth + tx);
    uint action = uint(params[68]);
    uint4 identity = uint4(uint(ix), uint(iy), uint(sampleIndex), asuint(params[69]));
    TraceContinuation record;
    if (action == 0) record = (TraceContinuation)0;
    else record = continuation[slot];
    if (!(params[68] == 0.0f || params[68] == 1.0f || params[68] == 2.0f)) {
        record.control.x = kTraceTerminal;
        record.control.y = kTraceInvalidInput;
        continuation[slot] = record;
        return;
    }
    if (action != 0 && (any(record.identity != identity) ||
                        record.control.x < kTraceRunning ||
                        record.control.x > kTraceFinalized)) {
        record.control.x = kTraceTerminal;
        record.control.y = kTraceIdentityMismatch;
        continuation[slot] = record;
        return;
    }
    // An accepted terminal state never advances again. Finalize is idempotent,
    // so sample averaging cannot accidentally count a completed sample twice.
    if (action == 1 && record.control.x != kTraceRunning) return;
    if (action == 2 && record.control.x == kTraceFinalized) return;
    if (action == 2 && (record.control.x != kTraceTerminal ||
                        !TraceReasonFinalizable(record.control.y))) {
        if (record.control.x == kTraceRunning) {
            record.control.x = kTraceTerminal;
            record.control.y = kTraceIdentityMismatch;
            continuation[slot] = record;
        }
        return;
    }
    bool isWarp = (metricId == kDispatchWarpDrive);
    bool isWormhole = (metricId == kDispatchMorrisThorne);
    // Capture radius: the buffered Kerr-Schild outer horizon r_+ = M +
    // sqrt(M^2 - a^2 - Q^2) for the black-hole family. OneSheetCapture owns a
    // separate dark Ellis throat boundary. TwoSheet traverses that regular
    // sphere and terminates at the inversion-matched opposite infinity.
    bool pastHorizonChart = metricId == kDispatchKerrSchild &&
        M > 0.0f && abs(a) <= M && Q == 0.0f && Lambda == 0.0f;
    float disc = M * M - a * a - Q * Q;
    float legacyHorizonRadius = (disc > 0.0f) ? (M + sqrt(disc)) : M;
    if (isWormhole) legacyHorizonRadius = 0.5f * throatB0;
    Real horizonRadius = Real(legacyHorizonRadius * captureFactor);
    if (pastHorizonChart) {
        Real ratio = abs(Real(a) / Real(M));
        horizonRadius = Real(captureFactor) * Real(M) *
            (Real(1) + sqrt((Real(1) - ratio) * (Real(1) + ratio)));
    }

    GeodesicStateCart state;
    float observerFrequency = 1.0f;
    const float kBeamSeed = 1.0e-3f;
    bool pupilBundle = pointStarfieldEnabled;
    float3 color, volumeEmission;
    float transmittance, volumeOpticalDepth;
    bool escaped = false, captured = false, oppositeSheet = false;
    Real4 X[4], V[4];
    Vec4Cart compX = MakeVec4Cart(0.0f, 0.0f, 0.0f, 0.0f);
    Vec4Cart compU = MakeVec4Cart(0.0f, 0.0f, 0.0f, 0.0f);
    Real adaptiveStep, affineLength = Real(0), lastStep = Real(0);
    uint attempts = 0, accepted = 0, reason = 0;
    if (action == 0) {
        // Camera ray in world Cartesian. NDC follows the CPU pinhole camera geometry
        // (the renderer builds camDir/camRight/camUp so the two paths trace the same
        // scene): u spans [-aspect, aspect], v spans [-1, 1] top-to-bottom.
        float imageX = (2.0f * (float(ix) + sampleU) / float(imageWidth) - 1.0f) * aspect;
        float imageY = 1.0f - 2.0f * (float(iy) + sampleV) / float(imageHeight);
        float tanHalfFov = lensModel == 2 ? 0.0f : tan(fov * 0.5f);
        float3 screenDirection;
        float pupilRight = 0.0f;
        float pupilUp = 0.0f;
        if (lensModel == 2) {
            // The host projected this exact subpixel through the CPU camera.
            // The source slot is scratch only until initialization commits.
            float4 film = continuation[slot].source;
            if (film.w == 0.0f) {
                record.identity = identity;
                record.control = uint4(kTraceTerminal, kTraceFilmMask, 0, 0);
                continuation[slot] = record;
                return;
            }
            screenDirection = film.xyz;
        } else if (lensModel == 1) {
            float pupilSampleU = params[66];
            float pupilSampleV = params[67];
            ThinLensProjectionSample pupil = ProjectThinLensSample(
                imageX, imageY, tanHalfFov, focalLength, aperture,
                focusDistance, pupilSampleU, pupilSampleV);
            screenDirection = pupil.direction;
            pupilRight = pupil.pupilRight;
            pupilUp = pupil.pupilUp;
        } else {
            screenDirection = normalize(float3(1.0f, imageY * tanHalfFov,
                                                      imageX * tanHalfFov));
        }

        // Film roll rotates (right, up) on the instantaneous rest screen.
        // Leave the central observer axes and boost in their original basis.
        if ((uint(params[70]) & 1u) != 0u) {
            screenDirection.zy = RotatePair(screenDirection.zy, params[71], params[72]);
            float2 pupilOffset = RotatePair(float2(pupilRight, pupilUp), params[71], params[72]);
            pupilRight = pupilOffset.x;
            pupilUp = pupilOffset.y;
        }

        // Initial metric and camera frame at the central observer event.
        Real g[4][4];
        Real g_inv[4][4];
        Vec4Cart pos0 = MakeVec4Cart(0.0f, camPos.x, camPos.y, camPos.z);
        if (isWarp) {
            GetWarpDriveMetric(pos0, warpVs, warpSigma, warpR, 0.0f, 0.0f, 0.0f, g, g_inv);
        } else if (isWormhole) {
            GetMorrisThorneCartesianMetric(pos0, throatB0, 0.0f, wormShape, g, g_inv);
        } else {
            GetKerrSchildFamilyMetric(pos0, M, a, Q, Lambda, g, g_inv);
        }
        CameraObserverFrame cameraFrame =
            BuildCameraObserverFrame(g, g_inv, camDir, camUp, camRight, cameraBeta);
        if (lensModel == 1) {
            // Move each finite-aperture sample across the instantaneous rest pupil,
            // then rebuild the launch authority at that event. Direction-only
            // jitter would leave every sample at the pinhole origin.
            pos0 = AddVec4Cart(
                AddVec4Cart(pos0, ScaleVec4Cart(cameraFrame.up, Real(pupilUp))),
                ScaleVec4Cart(cameraFrame.right, Real(pupilRight)));
            if (isWarp) {
                GetWarpDriveMetric(pos0, warpVs, warpSigma, warpR, 0.0f, 0.0f, 0.0f, g, g_inv);
            } else if (isWormhole) {
                GetMorrisThorneCartesianMetric(pos0, throatB0, 0.0f, wormShape, g, g_inv);
            } else {
                GetKerrSchildFamilyMetric(pos0, M, a, Q, Lambda, g, g_inv);
            }
            cameraFrame =
                BuildCameraObserverFrame(g, g_inv, camDir, camUp, camRight, cameraBeta);
        }
        state.x = pos0;
        state.u = PastDirectedCameraRay(cameraFrame, screenDirection);

        color = float3(0.0f, 0.0f, 0.0f);
        transmittance = 1.0f;
        volumeOpticalDepth = 0.0f;
        volumeEmission = float3(0.0f);

        // Retain both independent canonical pairs. The current beam consumer
        // chooses direction columns for point sources and position columns for
        // parallel beams; changing that consumer never discards the other pair.
        Vec4Cart launchScreenA;
        Vec4Cart launchScreenB;
        SachsScreenBasis(cameraFrame, screenDirection, launchScreenA, launchScreenB);
        X[0] = Real4(Real(0)); X[1] = Real4(Real(0));
        X[2] = TracePack(launchScreenA) * Real(kBeamSeed);
        X[3] = TracePack(launchScreenB) * Real(kBeamSeed);
        V[0] = X[2]; V[1] = X[3];
        V[2] = Real4(Real(0)); V[3] = Real4(Real(0));

#ifdef SIRIUS_FP32_COMP
        // Compensated rung: running Kahan compensation for the state accumulation
        // across steps, recovering the low-order bits plain fp32 addition drops.
        // The RK4 increment itself is unchanged; only the commit differs.
        compX = MakeVec4Cart(0.0f, 0.0f, 0.0f, 0.0f);
        compU = MakeVec4Cart(0.0f, 0.0f, 0.0f, 0.0f);
#endif

        adaptiveStep = Real(maxStep);


        if (maxSteps <= 0) {
            reason = kTraceWorkLimit;
        } else if (pastHorizonChart) {
            KerrPastHorizonMap launchMap;
            if (BuildKerrPastHorizonMap(state.x, Real(M), Real(a), launchMap)) {
                state.x = launchMap.position;
                state.u = MapKerrPastHorizonVector(launchMap, state.u);
                [unroll] for (int column = 0; column < 4; ++column) {
                    X[column] = TracePack(MapKerrPastHorizonVector(launchMap, TraceUnpack(X[column])));
                    V[column] = TracePack(MapKerrPastHorizonVector(launchMap, TraceUnpack(V[column])));
                }
            } else {
                reason = kTraceInvalidInput;
            }
        }
        if (isWormhole && twoSheetWormhole) {
            EllisTopologyContinuation ellis = InitEllisTwoSheet(
                state, maxSteps, Real(stepScale), Real(minStep), Real(maxStep),
                Real(escapeRadius), Real(throatB0), wormShape);
            if (ellis.failure != kEllisContinuationNone) reason = kTraceInvalidInput;
        }
        if (sampleIndex < 0.5f) {
            radiance[slot * 4 + 0] = 0.0f; radiance[slot * 4 + 1] = 0.0f;
            radiance[slot * 4 + 2] = 0.0f; radiance[slot * 4 + 3] = 0.0f;
        }

        record.x = TracePack(state.x); record.u = TracePack(state.u);
        for (int column = 0; column < 4; ++column) {
            record.X[column] = X[column]; record.V[column] = V[column];
        }
        record.compX = TracePack(compX); record.compU = TracePack(compU);
        record.integration = Real4(adaptiveStep, affineLength, lastStep, Real(kBeamSeed));
        record.source = float4(color, transmittance);
        record.volume = float4(volumeEmission, volumeOpticalDepth);
        record.control = uint4(reason == 0 ? kTraceRunning : kTraceTerminal,
                               reason, attempts, accepted);
        record.identity = identity;
        if (!TraceStateFinite(record)) {
            record.control.x = kTraceTerminal;
            record.control.y = kTraceArithmetic;
        }
        continuation[slot] = record;
        return;
    }

    if (!TraceStateFinite(record)) {
        record.control.x = kTraceTerminal; record.control.y = kTraceArithmetic;
        continuation[slot] = record; return;
    }
    state.x = TraceUnpack(record.x); state.u = TraceUnpack(record.u);
    for (int column = 0; column < 4; ++column) {
        X[column] = record.X[column]; V[column] = record.V[column];
    }
    compX = TraceUnpack(record.compX); compU = TraceUnpack(record.compU);
    adaptiveStep = record.integration.x; affineLength = record.integration.y;
    lastStep = record.integration.z;
    color = record.source.xyz; transmittance = record.source.w;
    volumeEmission = record.volume.xyz; volumeOpticalDepth = record.volume.w;
    attempts = record.control.z; accepted = record.control.w;
    reason = record.control.y;

    if (action == 1) {
        if (maxSteps <= 0 || attempts >= uint(maxSteps)) {
            record.control.x = kTraceTerminal; record.control.y = kTraceWorkLimit;
            continuation[slot] = record; return;
        }

        if (isWormhole && twoSheetWormhole) {
            EllisTopologyContinuation ellis = (EllisTopologyContinuation)0;
            ellis.trace.state = state;
            ellis.trace.attempts = int(attempts);
            ellis.trace.affineLength = affineLength;
            ellis.adaptiveStep = adaptiveStep;
            ellis.compensationX = compX; ellis.compensationU = compU;
            ellis.accepted = accepted; ellis.lastStep = lastStep;
            AdvanceEllisTwoSheet(ellis, maxSteps, Real(stepScale), Real(minStep),
                Real(maxStep), Real(escapeRadius), Real(throatB0), wormShape);
            state = ellis.trace.state; attempts = uint(ellis.trace.attempts);
            affineLength = ellis.trace.affineLength; adaptiveStep = ellis.adaptiveStep;
            compX = ellis.compensationX; compU = ellis.compensationU;
            accepted = ellis.accepted; lastStep = ellis.lastStep;
            if (ellis.trace.termination == kEllisTraceObserverInfinity) reason = kTraceEscape;
            else if (ellis.trace.termination == kEllisTraceOppositeInfinity)
                reason = kTraceOppositeEscape;
            else if (ellis.failure == kEllisContinuationMinimumStep) reason = kTraceMinimumStep;
            else if (ellis.failure == kEllisContinuationWorkLimit) reason = kTraceWorkLimit;
            else if (ellis.failure != kEllisContinuationNone) reason = kTraceInvalidInput;
        } else {
            for (int step = 0; step < 1; step++) {
                Real px = state.x.x;
                Real py = state.x.y;
                Real pz = state.x.z;
                Real rBig = sqrt(px * px + py * py + pz * pz);

                if (isWormhole) {
                    if (rBig <= horizonRadius) {
                        captured = true; reason = kTraceCapture;
                        break;
                    }  // reached the throat: dark
                } else if (!isWarp) {
                    Real rKerr = ComputeKerrRadiusCart(px, py, pz, Real(a));
                    if (rKerr <= horizonRadius) {
                        captured = true; reason = kTraceCapture;
                        break;
                    }  // captured: shadow
                }

                // Preserve scale covariance for the exotic metrics. Alcubierre's sigma
                // is an inverse length, so a diffuse wall is governed by 1/sigma while
                // a compact wall is governed by R; the wormhole is governed by b0.
                Real exoticScale = isWarp
                    ? max(Real(warpR), Real(1.0f / warpSigma))
                    : Real(throatB0);
                Real rStep = (isWarp || isWormhole)
                    ? max(rBig, exoticScale)
                    : ComputeKerrRadiusCart(px, py, pz, Real(a));
                Real geometricStep = clamp(stepScale * rStep, Real(minStep), Real(maxStep));
                Real dt = min(geometricStep, adaptiveStep);

                ++attempts;
                AdaptiveGeodesicStep attempted = AttemptAdaptiveGeodesicStepAtFloor(
                    state, dt, Real(minStep), isWarp, isWormhole, M, a, Q, Lambda,
                    warpVs, warpSigma, warpR, throatB0, wormShape,
                    AdaptiveIntegrationTolerance(), AdaptiveNullTolerance(), pastHorizonChart);
                if (!attempted.accepted) {
                    if (AdaptiveAttemptAlreadyAtMinimumStep(dt, Real(minStep))) { reason = kTraceMinimumStep; break; }
                    adaptiveStep = max(Real(minStep), dt * attempted.stepFactor);
                    continue;
                }
                adaptiveStep = clamp(dt * attempted.stepFactor, Real(minStep), Real(maxStep));

                GeodesicStateCart next = attempted.candidate;
                bool terminalDiskHit = false;
                bool terminalCaptureSurface = false;
                bool terminalEscapeSurface = false;
#ifdef SIRIUS_FP32_COMP
                Vec4Cart acceptedDX = AddVec4Cart(next.x, ScaleVec4Cart(state.x, Real(-1.0f)));
                Vec4Cart acceptedDU = AddVec4Cart(next.u, ScaleVec4Cart(state.u, Real(-1.0f)));
                next.x = KahanAddVec4Cart(state.x, compX, acceptedDX);
                next.u = KahanAddVec4Cart(state.u, compU, acceptedDU);
#endif

                // The finite source sky belongs to the first outward sphere event,
                // not the adaptive endpoint beyond it. Clip the accepted interval
                // before volume, disk and Jacobi consumers so all see the same event.
                Real escapeFraction;
                Vec4Cart escapePosition;
                Vec4Cart escapeTangent;
                if (FindSphericalBoundaryEvent(
                        state.x, state.u, next.x, next.u, dt, Real(escapeRadius),
                        kSphericalBoundaryIncreasingRadius, escapeFraction,
                        escapePosition, escapeTangent)) {
                    next.x = escapePosition;
                    next.u = escapeTangent;
                    dt *= escapeFraction;
                    terminalEscapeSurface = true;
                } else {
                    Real nextRadiusSquared = next.x.x * next.x.x + next.x.y * next.x.y +
                                             next.x.z * next.x.z;
                    Real nextRadialNumerator = next.x.x * next.u.x + next.x.y * next.u.y +
                                              next.x.z * next.u.z;
                    // An exterior outward endpoint without a represented crossing
                    // cannot define this finite-boundary source map. Retain its
                    // explicit failure without publishing incomplete radiance.
                    if (nextRadiusSquared > Real(escapeRadius) * Real(escapeRadius) &&
                        nextRadialNumerator > Real(0.0f)) {
                        record.control.x = kTraceTerminal;
                        record.control.y = kTraceEventFailure;
                        record.control.z = attempts;
                        continuation[slot] = record;
                        return;
                    }
                }

                // The isotropic throat is a finite event of the accepted Hermite
                // segment.  A sextic root isolation catches both ordinary entries and
                // a narrow enter/exit or tangent contact whose endpoints are outside.
                // Clip before any segment consumer; wormhole disk and beam features
                // are already outside the represented capability boundary.
                if (isWormhole) {
                    Real captureFraction;
                    Vec4Cart capturePosition;
                    Vec4Cart captureTangent;
                    if (FindSphericalCaptureEvent(
                            state.x, state.u, next.x, next.u, dt, Real(horizonRadius),
                            captureFraction, capturePosition, captureTangent)) {
                        next.x = capturePosition;
                        next.u = captureTangent;
                        dt *= captureFraction;
                        terminalCaptureSurface = true;
                        terminalEscapeSurface = false;
                    }
                } else if (pastHorizonChart) {
                    Real captureFraction;
                    Vec4Cart capturePosition;
                    Vec4Cart captureTangent;
                    if (FindKerrCaptureEvent(state.x, state.u, next.x, next.u, dt,
                            horizonRadius, Real(a), captureFraction, capturePosition, captureTangent)) {
                        next.x = capturePosition;
                        next.u = captureTangent;
                        dt *= captureFraction;
                        terminalCaptureSurface = true;
                        terminalEscapeSurface = false;
                    } else if (ComputeKerrRadiusCart(next.x.x, next.x.y, next.x.z, Real(a)) <=
                               horizonRadius) {
                        record.control = uint4(kTraceTerminal, kTraceEventFailure, attempts, accepted);
                        continuation[slot] = record;
                        return;
                    }
                }

                // Optional volumetric disk (Kerr-Schild black holes only).
                if (volumeEnabled && !isWarp && !isWormhole) {
                    float aStar = (M > 1e-6f) ? (a / M) : a;
                    if (!AccumulateVolumeSegment(
                        state.x, next.x, state.u, next.u, dt, volumeSamples,
                        volumeEnabled, turbulenceEnabled, dopplerBeaming,
                        innerRadius, outerRadius, innerTemperature, temperatureModel,
                        M, a, aStar, volumeHOverR, volumeHPower,
                        volumeTauMidplane, observerFrequency, pastHorizonChart,
                        bolometricDisk, volumeOpticalDepth, volumeEmission)) {
                        record.control = uint4(kTraceTerminal, kTraceEventFailure, attempts, accepted);
                        continuation[slot] = record;
                        return;
                    }
                }

                // Optional thin disk (Kerr-Schild black holes only): emission when the
                // segment crosses the equatorial plane z=0 within [innerRadius,
                // outerRadius], with Novikov-Thorne temperature, blackbody colour, and
                // g^4 relativistic beaming (gr_disk authorities).
                if (diskEnabled && !volumeEnabled && !isWarp && !isWormhole &&
                    dt > Real(0.0f) && transmittance > 0.01f) {
                    Real dzStart = dt * state.u.z;
                    Real dzEnd = dt * next.u.z;
                    Real coefficientA = Real(2.0f) * state.x.z - Real(2.0f) * next.x.z +
                                        dzStart + dzEnd;
                    Real coefficientB = Real(-3.0f) * state.x.z + Real(3.0f) * next.x.z -
                                        Real(2.0f) * dzStart - dzEnd;
                    Real coefficientC = dzStart;
                    Real coefficientD = state.x.z;
                    Real coefficientScale = max(
                        Real(1.0f), max(max(abs(coefficientA), abs(coefficientB)),
                                        max(abs(coefficientC), abs(coefficientD))));
#ifdef SIRIUS_FP64
                    Real rootTolerance = Real(1.5e-14) * coefficientScale;
                    Real fractionTolerance = Real(2.0e-12);
#else
                    Real rootTolerance = Real(8.0e-6f) * coefficientScale;
                    Real fractionTolerance = Real(2.0e-5f);
#endif
                    Real rootFractions[4];
                    rootFractions[0] = Real(0.0f);
                    rootFractions[1] = Real(0.0f);
                    rootFractions[2] = Real(0.0f);
                    rootFractions[3] = Real(0.0f);
                    int rootCount = 0;
                    bool coplanar = abs(coefficientA) <= rootTolerance &&
                                    abs(coefficientB) <= rootTolerance &&
                                    abs(coefficientC) <= rootTolerance &&
                                    abs(coefficientD) <= rootTolerance;
                    if (coplanar) {
                        // The governed device step is at most 2 M, below the supported
                        // minimum supported annulus width. Bracket its first radial entry.
                        float startRadius = float(ComputeKerrRadiusCart(
                            state.x.x, state.x.y, Real(0.0f), Real(a)));
                        if (startRadius >= innerRadius && startRadius <= outerRadius) {
                            rootFractions[rootCount++] = Real(0.0f);
                        } else {
                            Real radialLower = Real(0.0f);
                            for (int radialInterval = 1; radialInterval <= 64 && rootCount == 0;
                                 ++radialInterval) {
                                Real radialUpper = Real(float(radialInterval) / 64.0f);
                                Vec4Cart upperPosition = AcceptedSegmentPosition(
                                    state.x, state.u, next.x, next.u, dt, radialUpper);
                                float upperRadius = float(ComputeKerrRadiusCart(
                                    upperPosition.x, upperPosition.y, Real(0.0f), Real(a)));
                                bool upperInside = upperRadius >= innerRadius && upperRadius <= outerRadius;
                                if (upperInside) {
                                    for (int radialIteration = 0; radialIteration < 40;
                                         ++radialIteration) {
                                        Real radialMidpoint =
                                            (radialLower + radialUpper) * Real(0.5f);
                                        Vec4Cart midpointPosition = AcceptedSegmentPosition(
                                            state.x, state.u, next.x, next.u, dt, radialMidpoint);
                                        float midpointRadius = float(ComputeKerrRadiusCart(
                                            midpointPosition.x, midpointPosition.y, Real(0.0f), Real(a)));
                                        bool midpointInside = midpointRadius >= innerRadius &&
                                                              midpointRadius <= outerRadius;
                                        if (midpointInside) {
                                            radialUpper = radialMidpoint;
                                        } else {
                                            radialLower = radialMidpoint;
                                        }
                                    }
                                    rootFractions[rootCount++] = radialUpper;
                                }
                                radialLower = radialUpper;
                            }
                        }
                    } else {
                        // The Hermite z(s) is cubic. Split it at the roots of z'(s),
                        // making every interval monotone, then retain all plane roots
                        // in observer-to-scene order. This includes tangent contacts
                        // and two crossings with equal-sign segment endpoints.
                        Real breakpoints[4];
                        breakpoints[0] = Real(0.0f);
                        breakpoints[1] = Real(1.0f);
                        int breakpointCount = 2;
                        Real derivativeDiscriminant =
                            coefficientB * coefficientB -
                            Real(3.0f) * coefficientA * coefficientC;
                        Real discriminantScale = max(
                            Real(1.0f), max(coefficientB * coefficientB,
                                            abs(Real(3.0f) * coefficientA * coefficientC)));
#ifdef SIRIUS_FP64
                        Real discriminantTolerance = Real(1.5e-14) * discriminantScale;
#else
                        Real discriminantTolerance = Real(8.0e-6f) * discriminantScale;
#endif
                        if (abs(coefficientA) > rootTolerance &&
                            derivativeDiscriminant >= -discriminantTolerance) {
                            Real derivativeRoot = sqrt(max(derivativeDiscriminant, Real(0.0f)));
                            Real firstCritical = (-coefficientB - derivativeRoot) /
                                                 (Real(3.0f) * coefficientA);
                            Real secondCritical = (-coefficientB + derivativeRoot) /
                                                  (Real(3.0f) * coefficientA);
                            if (firstCritical > Real(0.0f) && firstCritical < Real(1.0f))
                                breakpoints[breakpointCount++] = firstCritical;
                            if (secondCritical > Real(0.0f) && secondCritical < Real(1.0f))
                                breakpoints[breakpointCount++] = secondCritical;
                        } else if (abs(coefficientB) > rootTolerance) {
                            Real critical = -coefficientC / (Real(2.0f) * coefficientB);
                            if (critical > Real(0.0f) && critical < Real(1.0f))
                                breakpoints[breakpointCount++] = critical;
                        }
                        for (int left = 0; left < breakpointCount; ++left) {
                            for (int right = left + 1; right < breakpointCount; ++right) {
                                if (breakpoints[right] < breakpoints[left]) {
                                    Real swapValue = breakpoints[left];
                                    breakpoints[left] = breakpoints[right];
                                    breakpoints[right] = swapValue;
                                }
                            }
                        }
                        for (int rootInterval = 0; rootInterval + 1 < breakpointCount;
                             ++rootInterval) {
                            Real lower = breakpoints[rootInterval];
                            Real upper = breakpoints[rootInterval + 1];
                            Real lowerZ = EvaluateCubic(coefficientA, coefficientB, coefficientC,
                                                        coefficientD, lower);
                            Real upperZ = EvaluateCubic(coefficientA, coefficientB, coefficientC,
                                                        coefficientD, upper);
                            if (abs(lowerZ) <= rootTolerance && rootCount < 4 &&
                                (rootCount == 0 ||
                                 abs(lower - rootFractions[rootCount - 1]) >
                                     fractionTolerance)) {
                                rootFractions[rootCount++] = lower;
                            }
                            if ((lowerZ < Real(0.0f)) != (upperZ < Real(0.0f))) {
                                Real rootLower = lower;
                                Real rootUpper = upper;
                                Real rootLowerZ = lowerZ;
                                for (int rootIteration = 0; rootIteration < 40; ++rootIteration) {
                                    Real midpoint = (rootLower + rootUpper) * Real(0.5f);
                                    Real midpointZ = EvaluateCubic(
                                        coefficientA, coefficientB, coefficientC, coefficientD,
                                        midpoint);
                                    if ((rootLowerZ < Real(0.0f)) ==
                                        (midpointZ < Real(0.0f))) {
                                        rootLower = midpoint;
                                        rootLowerZ = midpointZ;
                                    } else {
                                        rootUpper = midpoint;
                                    }
                                }
                                Real rootFraction = (rootLower + rootUpper) * Real(0.5f);
                                if (rootCount < 4 &&
                                    (rootCount == 0 ||
                                     abs(rootFraction - rootFractions[rootCount - 1]) >
                                         fractionTolerance)) {
                                    rootFractions[rootCount++] = rootFraction;
                                }
                            }
                        }
                        Real finalZ = EvaluateCubic(coefficientA, coefficientB, coefficientC,
                                                    coefficientD, Real(1.0f));
                        if (abs(finalZ) <= rootTolerance && rootCount < 4 &&
                            (rootCount == 0 ||
                             abs(Real(1.0f) - rootFractions[rootCount - 1]) >
                                 fractionTolerance)) {
                            rootFractions[rootCount++] = Real(1.0f);
                        }
                    }

                    bool foundDiskCrossing = false;
                    Real frac = Real(0.0f);
                    Vec4Cart crossingPosition;
                    Vec4Cart photonVelocity;
                    float cr = 0.0f;
                    for (int rootIndex = 0; rootIndex < rootCount && !foundDiskCrossing;
                         ++rootIndex) {
                        Real candidateFraction = rootFractions[rootIndex];
                        Vec4Cart candidatePosition = AcceptedSegmentPosition(
                            state.x, state.u, next.x, next.u, dt, candidateFraction);
                        float candidateRadius = float(ComputeKerrRadiusCart(
                            candidatePosition.x, candidatePosition.y, Real(0.0f), Real(a)));
                        if (candidateRadius >= innerRadius && candidateRadius <= outerRadius) {
                            foundDiskCrossing = true;
                            frac = candidateFraction;
                            crossingPosition = candidatePosition;
                            photonVelocity = AcceptedSegmentTangent(
                                state.x, state.u, next.x, next.u, dt, candidateFraction);
                            cr = candidateRadius;
                        }
                    }
                    if (foundDiskCrossing) {
                            // Shading is float (gr_disk carries trig/pow, 32-bit-only in
                            // SPIR-V); the crossing point itself was found at Real.
                            Vec4Cart matterPosition = crossingPosition;
                            Vec4Cart matterVelocity = photonVelocity;
                            if (pastHorizonChart) {
                                KerrPastHorizonMap map;
                                if (!BuildKerrPastHorizonMap(matterPosition, Real(M), Real(a), map)) {
                                    record.control = uint4(kTraceTerminal, kTraceEventFailure, attempts, accepted);
                                    continuation[slot] = record;
                                    return;
                                }
                                matterPosition = map.position;
                                matterVelocity = MapKerrPastHorizonVector(map, matterVelocity);
                            }
                            float cx = float(matterPosition.x);
                            float cy = float(matterPosition.y);
                            float aStar = (M > 1e-6f) ? (a / M) : a;
                            float T;
                            if (temperatureModel == 1) {
                                T = ShakuraSunyaevTemperature(innerTemperature, cr, innerRadius);
                            } else {
                                T = FullPageThorneTemperature(
                                    innerTemperature, cr, innerRadius, M, aStar);
                            }
                            float cphi = atan2(cy, cx);
                            float2 transfer = ComputeKerrDiskTransferCart(
                                cr, cphi, matterVelocity, observerFrequency, M, a);
                            float gFactor = dopplerBeaming ? transfer.x : transfer.y;
                            float referencePeak =
                                bolometricDisk ? 1.0f : VisibleBandPeak(innerTemperature);
                            float3 emit = ObservedDiskRadiance(
                                T, gFactor, innerTemperature, bolometricDisk, referencePeak);
                            // Novikov-Thorne is optically thick: the first surface met
                            // along the past ray hides all farther crossings.
                            color = emit;
                            transmittance = 0.0f;
                            next.x = crossingPosition;
                            next.u = photonVelocity;
                            dt *= frac;
                            terminalDiskHit = true;
                    }
                }
                if (beamsEnabled && !isWarp && !isWormhole && dt > Real(0.0f)) {
                    [loop] for (int pair = 0; pair < 2; ++pair) {
                        const int firstColumn = 2 * pair;
                        AdvanceJacobiPairAcceptedSegment(
                            state.x, state.u, next.x, next.u, dt, M, a, Q, Lambda,
                            X[firstColumn], V[firstColumn],
                            X[firstColumn + 1], V[firstColumn + 1]);
                    }
                }

                affineLength += dt; lastStep = dt; ++accepted;
                state = next;
                if (terminalDiskHit) { reason = kTraceDisk; break; }
                if (terminalCaptureSurface) {
                    captured = true; reason = kTraceCapture;
                    break;
                }

                // Classify the accepted endpoint in this iteration. Delaying this until
                // the next loop made a final-attempt capture look like an ordinary
                // max-attempt endpoint and allowed terminal-frame construction inside
                // the capture surface. Segment disk events retain observer-first
                // precedence because they were processed above.
                Real nextRadius = sqrt(state.x.x * state.x.x + state.x.y * state.x.y +
                                       state.x.z * state.x.z);
                if (isWormhole) {
                    if (nextRadius <= horizonRadius) {
                        captured = true; reason = kTraceCapture;
                        break;
                    }
                } else if (!isWarp) {
                    Real nextKerrRadius =
                        ComputeKerrRadiusCart(state.x.x, state.x.y, state.x.z, Real(a));
                    if (nextKerrRadius <= horizonRadius) {
                        captured = true; reason = kTraceCapture;
                        break;
                    }
                }
                if (terminalEscapeSurface) {
                    escaped = true; reason = kTraceEscape;
                    break;
                }
            }
        }

        if (reason == 0 && attempts >= uint(maxSteps)) reason = kTraceWorkLimit;

        record.x = TracePack(state.x); record.u = TracePack(state.u);
        for (int column = 0; column < 4; ++column) {
            record.X[column] = X[column]; record.V[column] = V[column];
        }
        record.compX = TracePack(compX); record.compU = TracePack(compU);
        record.integration = Real4(adaptiveStep, affineLength, lastStep, Real(kBeamSeed));
        record.source = float4(color, transmittance);
        record.volume = float4(volumeEmission, volumeOpticalDepth);
        record.control = uint4(reason == 0 ? kTraceRunning : kTraceTerminal,
                               reason, attempts, accepted);
        record.identity = identity;
        if (!TraceStateFinite(record)) {
            record.control.x = kTraceTerminal;
            record.control.y = kTraceArithmetic;
        }
        continuation[slot] = record;
        return;
    }
    escaped = reason == kTraceEscape || reason == kTraceOppositeEscape;
    oppositeSheet = reason == kTraceOppositeEscape;
    captured = reason == kTraceCapture;
    bool masked = reason == kTraceFilmMask;

    float3 terminalDirection = float3(0.0f, 0.0f, 1.0f);
    float beamOrientation = 0.0f;
    float beamMajorExpansion = 1.0f;
    float beamMinorExpansion = 1.0f;
    float beamExpansion = 1.0f;
    // A captured endpoint has no physical stationary Eulerian observer frame.
    // Escaped rays require the sky direction; other non-captured endpoints need
    // terminal geometry only when beam diagnostics were requested.
    if (escaped || (beamsEnabled && !captured && !masked)) {
        if (pastHorizonChart) {
            KerrPastHorizonMap terminalMap;
            if (!BuildKerrPastHorizonMap(state.x, Real(M), Real(a), terminalMap)) {
                record.control.x = kTraceTerminal; record.control.y = kTraceEventFailure;
                continuation[slot] = record;
                return;
            }
            state.x = terminalMap.position;
            state.u = MapKerrPastHorizonVector(terminalMap, state.u);
            [unroll] for (int column = 0; column < 4; ++column) {
                X[column] = TracePack(MapKerrPastHorizonVector(terminalMap, TraceUnpack(X[column])));
            }
        }
        Real terminalMetric[4][4];
        Real terminalInverse[4][4];
        if (isWarp) {
            GetWarpDriveMetric(state.x, warpVs, warpSigma, warpR, 0.0f, 0.0f, 0.0f,
                               terminalMetric, terminalInverse);
        } else if (isWormhole) {
            GetMorrisThorneCartesianMetric(state.x, throatB0, 0.0f, wormShape,
                                           terminalMetric, terminalInverse);
        } else {
            GetKerrSchildFamilyMetric(state.x, M, a, Q, Lambda, terminalMetric, terminalInverse);
        }
        CameraObserverFrame terminalFrame = BuildCameraObserverFrame(
            terminalMetric, terminalInverse, float3(1.0f, 0.0f, 0.0f),
            float3(0.0f, -1.0f, 0.0f), float3(0.0f, 0.0f, 1.0f), float3(0.0f));
        if (!isWarp && !isWormhole) SetKerrSchildSkyAxes(terminalMetric, terminalFrame);
        Real terminalFrequency = MetricDotCart(terminalMetric, state.u, terminalFrame.time);
        if (!(isfinite(terminalFrequency) && terminalFrequency > Real(0.0f))) {
            record.control.x = kTraceTerminal; record.control.y = kTraceArithmetic;
            continuation[slot] = record; return;
        }
        terminalDirection = normalize(float3(
            float(MetricDotCart(terminalMetric, state.u, terminalFrame.forward) /
                  terminalFrequency),
            float(MetricDotCart(terminalMetric, state.u, terminalFrame.up) / terminalFrequency),
            float(MetricDotCart(terminalMetric, state.u, terminalFrame.right) /
                  terminalFrequency)));
        if (!all(isfinite(terminalDirection))) {
            record.control.x = kTraceTerminal; record.control.y = kTraceArithmetic;
            continuation[slot] = record; return;
        }
        if (oppositeSheet) {
            float3 mappedDirection;
            if (MapEllisSecondSheetSkyDirection(
                    state.x, terminalDirection, mappedDirection)) {
                terminalDirection = normalize(mappedDirection);
            } else {
                record.control.x = kTraceTerminal;
                record.control.y = kTraceEventFailure;
                continuation[slot] = record;
                return;
            }
        }
        Vec4Cart terminalScreenA;
        Vec4Cart terminalScreenB;
        SachsScreenBasis(terminalFrame, terminalDirection, terminalScreenA, terminalScreenB);
        int beamColumn = pupilBundle ? 0 : 2;
        Vec4Cart xiACart = TraceUnpack(X[beamColumn]);
        Vec4Cart xiBCart = TraceUnpack(X[beamColumn + 1]);
        float beamA = float(MetricDotCart(terminalMetric, xiACart, terminalScreenA));
        float beamB = float(MetricDotCart(terminalMetric, xiBCart, terminalScreenA));
        float beamC = float(MetricDotCart(terminalMetric, xiACart, terminalScreenB));
        float beamD = float(MetricDotCart(terminalMetric, xiBCart, terminalScreenB));
        float beamSemiMajor;
        float beamSemiMinor;
        float beamDeterminant;
        BeamEllipseFromTransverseMap(beamA, beamB, beamC, beamD,
                                     beamSemiMajor, beamSemiMinor, beamOrientation,
                                     beamDeterminant);
        float terminalRadius =
            length(float3(float(state.x.x), float(state.x.y), float(state.x.z)));
        float beamNormalization = pupilBundle
            ? max(terminalRadius * kBeamSeed, 1.0e-12f)
            : kBeamSeed;
        beamMajorExpansion = beamSemiMajor / beamNormalization;
        beamMinorExpansion = beamSemiMinor / beamNormalization;
        beamExpansion = sqrt(max(beamMajorExpansion * beamMinorExpansion, 0.0f));
    }

    // Captured (shadow) pixels keep only whatever disk emission accumulated
    // (black when none), exactly as the CPU horizon outcome does.
    float3 result = color;
    if (escaped) {
        float3 dir = terminalDirection;
        float sigmaMajor = beamsEnabled
            ? max(pixelAngularSize * beamMajorExpansion, pixelAngularSize)
            : 0.3f * pixelAngularSize;
        float sigmaMinor = beamsEnabled
            ? max(pixelAngularSize * beamMinorExpansion, pixelAngularSize)
            : 0.3f * pixelAngularSize;
        float3 bg = pointStarfieldEnabled
            ? SamplePointStarfield(dir, sigmaMajor, sigmaMinor, beamOrientation,
                                   pointBrightnessScale)
            : (starfieldEnabled
                ? SampleOrientedSky(dir, starfieldWidth, starfieldHeight, oppositeSheet)
                : SampleBackgroundGradient(dir));
        result += transmittance * bg;
    }
    if (volumeOpticalDepth > 0.0f) {
        result = result * exp(-volumeOpticalDepth) + volumeEmission;
    }

    // Beam expansion: the transverse deviation magnitude relative to its seed. The
    // alpha channel carries it when ray bundles are on (a parity handle against
    // the CPU bundle); otherwise alpha stays 1, so the default render is unchanged.
    float alpha = 1.0f;
    if (beamsEnabled && !captured && !masked) {
        alpha = beamExpansion;
    }

    int pixel = ty * tileWidth + tx;
    if (sampleIndex > 0.5f) {
        float previousWeight = sampleIndex;
        float inverseCount = 1.0f / (previousWeight + 1.0f);
        result = (float3(radiance[pixel * 4 + 0], radiance[pixel * 4 + 1],
                         radiance[pixel * 4 + 2])
                      * previousWeight
                  + result)
                 * inverseCount;
        alpha = (radiance[pixel * 4 + 3] * previousWeight + alpha) * inverseCount;
    }
    if (!all(isfinite(result)) || !isfinite(alpha)) {
        record.control.x = kTraceTerminal; record.control.y = kTraceArithmetic;
        continuation[slot] = record; return;
    }
    radiance[pixel * 4 + 0] = result.x;
    radiance[pixel * 4 + 1] = result.y;
    radiance[pixel * 4 + 2] = result.z;
    radiance[pixel * 4 + 3] = alpha;
    record.control.x = kTraceFinalized;
    continuation[slot] = record;
}
