// Parity probe: evaluates the ported device physics at host-supplied sample
// points and writes the results back for comparison against reference values
// computed from the legacy RDOP002A.cu functions (tests/backend/
// kernel_parity_test.cpp). One kernel, several opcodes, so the host drives
// every quantity through the same buffer ABI.
//
// Buffer ABI (storage buffers, bound 0..2 in declaration order):
//   0 samples : flat float array, sampleStride floats per sample.
//   1 results : flat float array, resultStride floats per sample.
//   2 params  : [0] opcode, [1] sampleCount, [2] sampleStride, [3] resultStride.
//
// Sample record (sampleStride = 16):
//   [0] metricId   [1..4] family params (Kerr-Schild M,a,Q,Lambda; Ellis m,n;
//                          warp vs,sigma,R)
//   [5..7] position coords (Cartesian x,y,z or spherical r,theta,phi)
//   [8..11] 4-velocity u (symplectic step)
//   [12] step h   [13] aux0   [14] aux1   [15] aux2
import gr_types;
import gr_metrics;
import gr_integrator;
import gr_camera;
import gr_disk;
import gr_deviation;
import gr_trace_event;
import gr_ellis_topology;
import gr_point_star;

StructuredBuffer<float> samples;     // binding 0
RWStructuredBuffer<float> results;   // binding 1
StructuredBuffer<float> params;      // binding 2

static const uint OP_METRIC = 0;
static const uint OP_CHRISTOFFEL = 1;
static const uint OP_DISK_TEMP = 2;
static const uint OP_BLACKBODY = 3;
static const uint OP_DEVIATION = 4;
static const uint OP_DISK_REDSHIFT = 5;
static const uint OP_LIVE_CART_CONSERVATION = 6;
static const uint OP_BEAM_ELLIPSE = 7;
static const uint OP_ADAPTIVE_EVENT_DOMAIN = 8;
static const uint OP_VOLUME_OPACITY = 9;
static const uint OP_NULL_PROJECTION = 10;
static const uint OP_CELESTIAL_TANGENT_BASIS = 11;
static const uint OP_JACOBI_RADIAL_CONGRUENCE = 12;
static const uint OP_XYZ_D65_TO_LINEAR_SRGB = 13;
static const uint OP_CIE_1931_TWO_DEGREE_FIT = 14;
static const uint OP_KERR_ZAMO_TRANSFER = 15;
static const uint OP_KERR_DISK_TRANSFER = 16;
static const uint OP_GREY_LAYER_ABSORPTION = 17;
static const uint OP_SPHERICAL_CAPTURE_EVENT = 18;
static const uint OP_ELLIS_TWO_SHEET_TRACE = 19;
static const uint OP_WARP_RK4_DECLINE = 20;
static const uint OP_THIN_LENS_PROJECTION = 21;
static const uint OP_POINT_STAR_ANGULAR_WEIGHT = 22;
static const uint OP_SPHERICAL_ESCAPE_EVENT = 23;
static const uint OP_AFFINE_CLOCK = 24;
static const uint OP_ADAPTIVE_MINIMUM_RETRY = 25;
static const uint OP_DISK_RADIANCE = 26;

// Future-directed null root used by the render kernel, repeated here only for
// the diagnostic launch boundary. The integration below calls the production
// Cartesian RK4 authority directly.
Real ProbeNullTimeComponent(Real g[4][4], Real ux, Real uy, Real uz) {
    Real A = g[0][0];
    Real B = 2.0f * (g[0][1] * ux + g[0][2] * uy + g[0][3] * uz);
    Real C = g[1][1] * ux * ux + g[2][2] * uy * uy + g[3][3] * uz * uz
           + 2.0f * (g[1][2] * ux * uy + g[1][3] * ux * uz + g[2][3] * uy * uz);
    Real discriminant = B * B - 4.0f * A * C;
    if (discriminant >= 0.0f && abs(A) > Real(1.0e-20f)) {
        Real sqrtD = sqrt(discriminant);
        Real root1 = (-B + sqrtD) / (2.0f * A);
        Real root2 = (-B - sqrtD) / (2.0f * A);
        return (root1 > 0.0f) ? root1 : ((root2 > 0.0f) ? root2 : Real(0.0f));
    }
    if (abs(B) > Real(1.0e-20f)) {
        Real linearRoot = -C / B;
        return linearRoot > Real(0.0f) ? linearRoot : Real(0.0f);
    }
    return Real(0.0f);
}

// Stationary-axisymmetric Kerr invariants for a Cartesian Kerr-Schild state.
// E and L_z are evaluated directly with the two Killing vectors. Carter Q
// requires p_theta, obtained from the exact inverse oblate spatial Jacobian;
// this is the Slang counterpart of coordinates::
// TransformVectorKerrSchildCartToBl used by the CPU live-path monitor.
void KerrCartConservedQuantities(GeodesicStateCart state, float M, float a,
                                 out Real energy, out Real angularMomentum,
                                 out Real carter, out Real nullResidual) {
    Real g[4][4];
    Real gInv[4][4];
    GetKerrSchildFamilyMetric(state.x, M, a, 0.0f, 0.0f, g, gInv);
    Real u[4] = { state.u.t, state.u.x, state.u.y, state.u.z };

    energy = 0.0f;
    [unroll] for (int nu = 0; nu < 4; nu++) energy -= g[0][nu] * u[nu];

    Real xi[4] = { 0.0f, -state.x.y, state.x.x, 0.0f };
    angularMomentum = 0.0f;
    nullResidual = 0.0f;
    [unroll] for (int mu = 0; mu < 4; mu++) {
        [unroll] for (int nu = 0; nu < 4; nu++) {
            angularMomentum += xi[mu] * g[mu][nu] * u[nu];
            nullResidual += g[mu][nu] * u[mu] * u[nu];
        }
    }

    Real x = state.x.x;
    Real y = state.x.y;
    Real z = state.x.z;
    Real spin = Real(a);
    Real a2 = spin * spin;
    Real radius2 = x * x + y * y + z * z;
    Real reducedRadius2 = radius2 - a2;
    Real r = ComputeKerrRadiusCart(x, y, z, spin);
    Real r2 = r * r;
    Real discriminantRoot = 2.0f * r2 - reducedRadius2;

    Real drDx = x * r / discriminantRoot;
    Real drDy = y * r / discriminantRoot;
    Real drDz = z * (r2 + a2) / (r * discriminantRoot);

    Real cosTheta = clamp(z / r, Real(-1.0f), Real(1.0f));
    Real sin2Theta = Real(1.0f) - cosTheta * cosTheta;
    Real sinTheta = sqrt(sin2Theta);
    Real dThetaDx = z * drDx / (r2 * sinTheta);
    Real dThetaDy = z * drDy / (r2 * sinTheta);
    Real dThetaDz = -(r - z * drDz) / (r2 * sinTheta);
    Real uTheta = dThetaDx * state.u.x + dThetaDy * state.u.y + dThetaDz * state.u.z;
    Real sigma = r2 + a2 * cosTheta * cosTheta;
    Real pTheta = sigma * uTheta;
    carter = pTheta * pTheta + cosTheta * cosTheta *
             (-a2 * energy * energy + angularMomentum * angularMomentum / sin2Theta);
}

void MetricById(uint metricId, float p1, float p2, float p3, float p4,
                float c0, float c1, float c2,
                out Real g[4][4], out Real g_inv[4][4]) {
    if (metricId == kMetricEllis) {
        float sphericalG[4][4];
        float sphericalInverse[4][4];
        GetEllisDrainholeMetric(MakeVec4(0.0f, c0, c1, c2), p1, p2,
                                sphericalG, sphericalInverse);
        [unroll] for (int m = 0; m < 4; ++m)
            [unroll] for (int n = 0; n < 4; ++n) {
                g[m][n] = Real(sphericalG[m][n]);
                g_inv[m][n] = Real(sphericalInverse[m][n]);
            }
    } else if (metricId == kMetricWarpDrive) {
        // family params: p1=vs, p2=sigma, p3=R; bubble at origin.
        GetWarpDriveMetric(MakeVec4Cart(0.0f, c0, c1, c2), p1, p2, p3, 0.0f, 0.0f, 0.0f, g, g_inv);
    } else if (metricId == kMetricMorrisThorne) {
        // Live isotropic Ellis chart: p1=b0, p2=Phi0, p3=shapeType.
        GetMorrisThorneCartesianMetric(MakeVec4Cart(0.0f, c0, c1, c2),
                                        p1, p2, int(p3), g, g_inv);
    } else {
        GetKerrSchildFamilyMetric(MakeVec4Cart(0.0f, c0, c1, c2), p1, p2, p3, p4, g, g_inv);
    }
}

void ChristoffelById(uint metricId, float p1, float p2, float p3, float p4,
                     float c0, float c1, float c2,
                     out Real Gamma[4][4][4]) {
    if (metricId == kMetricWarpDrive) {
        GetWarpDriveChristoffel(MakeVec4Cart(0.0f, c0, c1, c2), p1, p2, p3, 0.0f, 0.0f, 0.0f, Gamma);
    } else if (metricId == kMetricMorrisThorne) {
        GetMorrisThorneCartesianChristoffel(
            MakeVec4Cart(0.0f, c0, c1, c2), p1, p2, int(p3), Gamma);
    } else {
        GetKerrSchildFamilyChristoffel(MakeVec4Cart(0.0f, c0, c1, c2), p1, p2, p3, p4, Gamma);
    }
}

[shader("compute")]
[numthreads(64, 1, 1)]
void ComputeMain(uint3 tid: SV_DispatchThreadID) {
    uint opcode = uint(params[0]);
    uint count = uint(params[1]);
    uint sStride = uint(params[2]);
    uint rStride = uint(params[3]);
    uint i = tid.x;
    if (i >= count) return;

    uint sb = i * sStride;
    uint rb = i * rStride;

    uint metricId = uint(samples[sb + 0]);
    float p1 = samples[sb + 1];
    float p2 = samples[sb + 2];
    float p3 = samples[sb + 3];
    float p4 = samples[sb + 4];
    float c0 = samples[sb + 5];
    float c1 = samples[sb + 6];
    float c2 = samples[sb + 7];

    if (opcode == OP_METRIC) {
        Real g[4][4];
        Real g_inv[4][4];
        MetricById(metricId, p1, p2, p3, p4, c0, c1, c2, g, g_inv);
        [unroll] for (int m = 0; m < 4; m++)
            [unroll] for (int n = 0; n < 4; n++) {
                results[rb + uint(m * 4 + n)] = float(g[m][n]);
                results[rb + uint(16 + m * 4 + n)] = float(g_inv[m][n]);
            }
        // Inverse-metric identity error: max |g^{mk} g_{kn} - delta^m_n|.
        Real maxErr = Real(0.0f);
        for (int m = 0; m < 4; m++)
            for (int n = 0; n < 4; n++) {
                Real prod = Real(0.0f);
                for (int k = 0; k < 4; k++) prod += g[m][k] * g_inv[k][n];
                Real target = (m == n) ? Real(1.0f) : Real(0.0f);
                maxErr = max(maxErr, abs(prod - target));
            }
        results[rb + 32] = float(maxErr);
    } else if (opcode == OP_CHRISTOFFEL) {
        Real Gamma[4][4][4];
        ChristoffelById(metricId, p1, p2, p3, p4, c0, c1, c2, Gamma);
        [unroll] for (int m = 0; m < 4; m++)
            [unroll] for (int n = 0; n < 4; n++)
                [unroll] for (int k = 0; k < 4; k++)
                    results[rb + uint(m * 16 + n * 4 + k)] = float(Gamma[m][n][k]);
    } else if (opcode == OP_DISK_TEMP) {
        // p1=M, p2=a_star; c0=r; aux0=declared inner edge,
        // aux1=innerTemperature.
        float r = c0;
        float innerRadius = samples[sb + 13];
        float innerT = samples[sb + 14];
        float fluxShape = FullPageThorneFluxShape(r / p1, innerRadius / p1, p2);
        float T = FullPageThorneTemperature(innerT, r, innerRadius, p1, p2);
        results[rb + 0] = T;
        results[rb + 1] = fluxShape;
        results[rb + 2] = ComputeKerrISCO(p1, p2);
        results[rb + 3] = ShakuraSunyaevTemperature(innerT, r, innerRadius);
    } else if (opcode == OP_BLACKBODY) {
        // c0 = temperature (K).
        float3 rgb = BlackbodyColor(c0);
        results[rb + 0] = rgb.x;
        results[rb + 1] = rgb.y;
        results[rb + 2] = rgb.z;
    } else if (opcode == OP_XYZ_D65_TO_LINEAR_SRGB) {
        float3 rgb = XyzD65ToLinearSrgb(float3(c0, c1, c2));
        results[rb + 0] = rgb.x;
        results[rb + 1] = rgb.y;
        results[rb + 2] = rgb.z;
    } else if (opcode == OP_CIE_1931_TWO_DEGREE_FIT) {
        float3 xyz = Cie1931TwoDegreeFit(c0);
        results[rb + 0] = xyz.x;
        results[rb + 1] = xyz.y;
        results[rb + 2] = xyz.z;
    } else if (opcode == OP_KERR_ZAMO_TRANSFER) {
        // p1=M, p2=a; c0=r, c1=cos(theta), c2=observer frequency;
        // u0=E, u1=L_z. Exercise the production arbitrary-latitude authority
        // without tracing or producing an image.
        float4 transfer;
        bool represented = KerrZamoFrequencyTransfer(
            c2, samples[sb + 8], samples[sb + 9], p1, p2, c0, c1, transfer);
        results[rb + 0] = represented ? 1.0f : 0.0f;
        results[rb + 1] = transfer.x;
        results[rb + 2] = transfer.y;
        results[rb + 3] = transfer.z;
        results[rb + 4] = transfer.w;
    } else if (opcode == OP_KERR_DISK_TRANSFER) {
        // p1=M, p2=a; c0=r, c1=Kerr-Schild Cartesian azimuth,
        // c2=observer frequency; u0..u3=past-directed photon tangent.
        Vec4Cart photonVelocity = MakeVec4Cart(
            Real(samples[sb + 8]), Real(samples[sb + 9]),
            Real(samples[sb + 10]), Real(samples[sb + 11]));
        float2 transfer = ComputeKerrDiskTransferCart(
            c0, c1, photonVelocity, c2, p1, p2);
        results[rb + 0] = transfer.x;
        results[rb + 1] = transfer.y;
    } else if (opcode == OP_DISK_REDSHIFT) {
        // c0 = emitted bolometric source, c1 = redshift g.
        results[rb + 0] = ObservedDiskBolometricSource(c0, c1);
    } else if (opcode == OP_DISK_RADIANCE) {
        // c0 = emitted temperature (K), c1 = redshift g, c2 = disk scale (K).
        // Visible-band radiance, then the Bolometric look.
        float peak = VisibleBandPeak(c2);
        float3 visible = ObservedDiskRadiance(c0, c1, c2, false, peak);
        float3 bolometric = ObservedDiskRadiance(c0, c1, c2, true, peak);
        [unroll] for (int channel = 0; channel < 3; ++channel) {
            results[rb + uint(channel)] = visible[channel];
            results[rb + uint(3 + channel)] = bolometric[channel];
        }
    } else if (opcode == OP_VOLUME_OPACITY) {
        // p1=reference radius, p2=H, p3=tau_ref; c0=radius, c1=z.
        results[rb + 0] =
            TruncatedGaussianOpacityDensity(p3, c0, p1, p2, c1);
    } else if (opcode == OP_GREY_LAYER_ABSORPTION) {
        // c0=non-negative layer optical depth. This is a scalar compute probe;
        // it performs no ray dispatch and produces no image.
        results[rb + 0] = GreyLayerAbsorbedFraction(c0);
    } else if (opcode == OP_THIN_LENS_PROJECTION) {
        // Compute-only finite-pupil projection. p1=focal length, p2=aperture,
        // p3=focus distance; c0=image right, c1=image up, c2=tan(FOV/2);
        // u0=sample u, u1=sample v.
        ThinLensProjectionSample pupil = ProjectThinLensSample(
            c0, c1, c2, p1, p2, p3,
            samples[sb + 8], samples[sb + 9]);
        results[rb + 0] = pupil.pupilRight;
        results[rb + 1] = pupil.pupilUp;
        results[rb + 2] = pupil.direction.x;
        results[rb + 3] = pupil.direction.y;
        results[rb + 4] = pupil.direction.z;
        float affineToFocus = p3 / pupil.direction.x;
        results[rb + 5] = pupil.pupilUp + affineToFocus * pupil.direction.y;
        results[rb + 6] = pupil.pupilRight + affineToFocus * pupil.direction.z;
    } else if (opcode == OP_SPHERICAL_CAPTURE_EVENT ||
               opcode == OP_SPHERICAL_ESCAPE_EVENT) {
        // Compute-only witness for the exact accepted-segment event authority.
        // p1=surface radius; c=start xyz; u=start tangent txyz; h=affine
        // length; aux=end xyz; p2..p4=end tangent xyz.
        Vec4Cart start = MakeVec4Cart(Real(0.0f), Real(c0), Real(c1), Real(c2));
        Vec4Cart startTangent = MakeVec4Cart(
            Real(samples[sb + 8]), Real(samples[sb + 9]),
            Real(samples[sb + 10]), Real(samples[sb + 11]));
        Vec4Cart finish = MakeVec4Cart(
            Real(samples[sb + 12]), Real(samples[sb + 13]),
            Real(samples[sb + 14]), Real(samples[sb + 15]));
        Vec4Cart finishTangent = MakeVec4Cart(
            Real(samples[sb + 8]), Real(p2), Real(p3), Real(p4));
        Real fraction;
        Vec4Cart position;
        Vec4Cart tangent;
        bool represented;
        if (opcode == OP_SPHERICAL_ESCAPE_EVENT) {
            represented = FindSphericalBoundaryEvent(
                start, startTangent, finish, finishTangent,
                Real(samples[sb + 12]), Real(p1), kSphericalBoundaryIncreasingRadius,
                fraction, position, tangent);
        } else {
            represented = FindSphericalCaptureEvent(
                start, startTangent, finish, finishTangent,
                Real(samples[sb + 12]), Real(p1), fraction, position, tangent);
        }
        results[rb + 0] = represented ? 1.0f : 0.0f;
        results[rb + 1] = float(fraction);
        results[rb + 2] = float(position.x);
        results[rb + 3] = float(position.y);
        results[rb + 4] = float(position.z);
        results[rb + 5] = float(tangent.x);
        results[rb + 6] = float(tangent.y);
        results[rb + 7] = float(tangent.z);
        results[rb + 8] = float(sqrt(position.x * position.x +
                                     position.y * position.y +
                                     position.z * position.z));
        results[rb + 9] = float(fraction * Real(samples[sb + 12]));
        results[rb + 10] = float(position.t);
        // Restrict the same Hermite polynomial to the event interval. These
        // are the actual endpoint/tangent/dLambda inputs to segment consumers.
        if (represented && fraction > Real(0.0f)) {
            Vec4Cart clippedMidpoint = AcceptedSegmentPosition(
                start, startTangent, position, tangent,
                Real(samples[sb + 12]) * fraction, Real(0.5f));
            results[rb + 11] = float(clippedMidpoint.x);
        }
    } else if (opcode == OP_ELLIS_TWO_SHEET_TRACE) {
        // Compute-only execution of the exact production two-sheet trajectory.
        // p1=b0, p2=observer-side escape radius; c=launch xyz;
        // u1..u3=spatial null tangent; h=stepScale, aux0=max attempts,
        // aux1=min step, aux2=max step.
        GeodesicStateCart launch;
        launch.x = MakeVec4Cart(Real(0.0f), Real(c0), Real(c1), Real(c2));
        launch.u = MakeVec4Cart(Real(0.0f), Real(samples[sb + 9]),
                                Real(samples[sb + 10]), Real(samples[sb + 11]));
        Real launchMetric[4][4];
        Real launchInverse[4][4];
        GetMorrisThorneCartesianMetric(launch.x, p1, 0.0f, 0,
                                       launchMetric, launchInverse);
        launch.u.t = ProbeNullTimeComponent(
            launchMetric, launch.u.x, launch.u.y, launch.u.z);
        EllisTopologyTraceResult trace = TraceEllisTwoSheet(
            launch, int(samples[sb + 13]), Real(samples[sb + 12]),
            Real(samples[sb + 14]), Real(samples[sb + 15]), Real(p2), Real(p1), 0);
        Real terminalRadius = sqrt(trace.state.x.x * trace.state.x.x +
                                   trace.state.x.y * trace.state.x.y +
                                   trace.state.x.z * trace.state.x.z);
        float3 chartDirection = normalize(float3(
            float(trace.state.u.x), float(trace.state.u.y), float(trace.state.u.z)));
        float3 skyDirection = chartDirection;
        bool mapped = true;
        if (trace.termination == kEllisTraceOppositeInfinity) {
            mapped = MapEllisSecondSheetSkyDirection(
                trace.state.x, chartDirection, skyDirection);
        }
        results[rb + 0] = float(trace.termination);
        results[rb + 1] = float(terminalRadius);
        results[rb + 2] = float(trace.affineLength);
        results[rb + 3] = float(trace.attempts);
        results[rb + 4] = float(trace.state.x.x);
        results[rb + 5] = float(trace.state.x.y);
        results[rb + 6] = float(trace.state.x.z);
        results[rb + 7] = mapped ? skyDirection.x : 0.0f;
        results[rb + 8] = mapped ? skyDirection.y : 0.0f;
        results[rb + 9] = mapped ? skyDirection.z : 0.0f;
    } else if (opcode == OP_WARP_RK4_DECLINE) {
        // Compute-only execution of the production Alcubierre RK4 path.
        // p1=vs, p2=sigma, p3=R; c=launch xyz; u=launch tangent; h=step.
        // A declined stage must leave the returned state exactly at launch.
        GeodesicStateCart launch;
        launch.x = MakeVec4Cart(Real(0.0f), Real(c0), Real(c1), Real(c2));
        launch.u = MakeVec4Cart(
            Real(samples[sb + 8]), Real(samples[sb + 9]),
            Real(samples[sb + 10]), Real(samples[sb + 11]));
        GeodesicStateCart candidate;
        bool represented = IntegrateGeodesicRK4WarpCart(
            launch, Real(samples[sb + 12]), p1, p2, p3,
            0.0f, 0.0f, 0.0f, candidate);
        results[rb + 0] = represented ? 1.0f : 0.0f;
        results[rb + 1] = float(candidate.x.t);
        results[rb + 2] = float(candidate.x.x);
        results[rb + 3] = float(candidate.x.y);
        results[rb + 4] = float(candidate.x.z);
        results[rb + 5] = float(candidate.u.t);
        results[rb + 6] = float(candidate.u.x);
        results[rb + 7] = float(candidate.u.y);
        results[rb + 8] = float(candidate.u.z);
    } else if (opcode == OP_NULL_PROJECTION) {
        // Direct witness for the production accepted-state constraint method.
        // The sample supplies a metric family/event and u=(t,x,y,z).
        Real metric[4][4];
        Real metricInverse[4][4];
        MetricById(metricId, p1, p2, p3, p4, c0, c1, c2,
                   metric, metricInverse);
        Vec4Cart tangent = MakeVec4Cart(Real(samples[sb + 8]), Real(samples[sb + 9]),
                                        Real(samples[sb + 10]), Real(samples[sb + 11]));
        Vec4Cart projected;
        bool represented =
            ProjectNullTangentPreservingBranch(metric, tangent, projected);
        results[rb + 0] = represented ? 1.0f : 0.0f;
        results[rb + 1] = float(projected.t);
        results[rb + 2] = float(projected.x);
        results[rb + 3] = float(projected.y);
        results[rb + 4] = float(projected.z);
        results[rb + 5] = float(RelativeNullConstraint(metric, tangent));
        results[rb + 6] = represented
                              ? float(RelativeNullConstraint(metric, projected))
                              : 1.0e30f;
    } else if (opcode == OP_LIVE_CART_CONSERVATION) {
        // Actual Vulkan render integrator burn-in. p1=M, p2=a; c=(x,y,z);
        // u1..u3 are the spatial launch tangent; h=stepScale, aux0=maxSteps,
        // aux1=minStep, aux2=maxStep. Termination matches the production Kerr
        // trace (exact outer horizon and the governed 200M escape surface).
        GeodesicStateCart state;
        state.x = MakeVec4Cart(0.0f, c0, c1, c2);
        state.u = MakeVec4Cart(0.0f, samples[sb + 9], samples[sb + 10], samples[sb + 11]);
        Real launchMetric[4][4];
        Real launchMetricInv[4][4];
        GetKerrSchildFamilyMetric(state.x, p1, p2, 0.0f, 0.0f,
                                  launchMetric, launchMetricInv);
        state.u.t = ProbeNullTimeComponent(launchMetric, state.u.x, state.u.y, state.u.z);
        if (state.u.t <= Real(0.0f)) {
            [unroll] for (int component = 0; component < 9; ++component) {
                results[rb + uint(component)] = 0.0f;
            }
            results[rb + 9] = -1.0f;
            return;
        }

        Real energy0, angularMomentum0, carter0, null0;
        KerrCartConservedQuantities(state, p1, p2, energy0, angularMomentum0, carter0, null0);
        Real worstEnergy = 0.0f;
        Real worstAngularMomentum = 0.0f;
        Real worstCarter = 0.0f;
        Real worstNull = RelativeNullConstraint(launchMetric, state.u);
        int completedSteps = 0;
        int maxSteps = int(samples[sb + 13]);
        Real stepScale = Real(samples[sb + 12]);
        Real minStep = Real(samples[sb + 14]);
        Real maxStep = Real(samples[sb + 15]);
        Real adaptiveStep = maxStep;
        Real horizon = Real(p1 + sqrt(max(p1 * p1 - p2 * p2, 0.0f)));
        const Real escapeRadius = Real(200.0f);
        int termination = 0;
        Real lastRejectedError = Real(0.0f);
        Real lastRejectedNull = Real(0.0f);
#ifdef SIRIUS_FP32_COMP
        Vec4Cart compX = MakeVec4Cart(0.0f, 0.0f, 0.0f, 0.0f);
        Vec4Cart compU = MakeVec4Cart(0.0f, 0.0f, 0.0f, 0.0f);
#endif

        for (int step = 0; step < maxSteps; step++) {
            Real rKerr = ComputeKerrRadiusCart(state.x.x, state.x.y, state.x.z, Real(p2));
            Real rCartesian = sqrt(state.x.x * state.x.x + state.x.y * state.x.y +
                                   state.x.z * state.x.z);
            if (rKerr <= horizon) {
                termination = 1;
                break;
            }
            if (rCartesian >= escapeRadius) {
                termination = 2;
                break;
            }
            Real geometricStep = clamp(stepScale * rKerr, minStep, maxStep);
            Real dt = min(geometricStep, adaptiveStep);
            AdaptiveGeodesicStep attempted = AttemptAdaptiveGeodesicStepAtFloor(
                state, dt, minStep, false, false, p1, p2, 0.0f, 0.0f,
                0.0f, 0.0f, 0.0f, 0.0f, 0,
                AdaptiveIntegrationTolerance(), AdaptiveNullTolerance());
            if (!attempted.accepted) {
                lastRejectedError = attempted.errorRatio;
                lastRejectedNull = attempted.nullResidual;
                if (AdaptiveAttemptAlreadyAtMinimumStep(dt, minStep)) {
                    termination = 3;
                    break;
                }
                adaptiveStep = max(minStep, dt * attempted.stepFactor);
                continue;
            }
            adaptiveStep = clamp(dt * attempted.stepFactor, minStep, maxStep);
            GeodesicStateCart accepted = attempted.candidate;
#ifdef SIRIUS_FP32_COMP
            Vec4Cart acceptedDX = AddVec4Cart(
                accepted.x, ScaleVec4Cart(state.x, Real(-1.0f)));
            Vec4Cart acceptedDU = AddVec4Cart(
                accepted.u, ScaleVec4Cart(state.u, Real(-1.0f)));
            accepted.x = KahanAddVec4Cart(state.x, compX, acceptedDX);
            accepted.u = KahanAddVec4Cart(state.u, compU, acceptedDU);
#endif
            state = accepted;
            completedSteps++;

            Real energy, angularMomentum, carter, nullResidual;
            KerrCartConservedQuantities(state, p1, p2, energy, angularMomentum, carter, nullResidual);
            worstEnergy = max(worstEnergy,
                              abs(energy - energy0) / max(abs(energy0), Real(1.0e-12f)));
            worstAngularMomentum =
                max(worstAngularMomentum,
                    abs(angularMomentum - angularMomentum0) /
                    max(abs(angularMomentum0), Real(1.0e-12f)));
            worstCarter = max(worstCarter,
                              abs(carter - carter0) / max(abs(carter0), Real(1.0e-12f)));
            worstNull = max(worstNull, attempted.nullResidual);
        }

        results[rb + 0] = float(worstEnergy);
        results[rb + 1] = float(worstAngularMomentum);
        results[rb + 2] = float(worstCarter);
        results[rb + 3] = float(worstNull);
        results[rb + 4] = float(completedSteps);
        results[rb + 5] = float(sqrt(state.x.x * state.x.x + state.x.y * state.x.y +
                                     state.x.z * state.x.z));
        results[rb + 6] = float(energy0);
        results[rb + 7] = float(angularMomentum0);
        results[rb + 8] = float(carter0);
        results[rb + 9] = float(termination);
        results[rb + 10] = float(lastRejectedError);
        results[rb + 11] = float(lastRejectedNull);
    } else if (opcode == OP_ADAPTIVE_EVENT_DOMAIN) {
        // Opt-in captured-state floor witness. aux0=1, aux1=the original
        // floor and aux2=the original time coordinate; the legacy branch below
        // retains its original tolerances and one-full/two-half tableau.
        if (samples[sb + 13] == 1.0f) {
            Real step = Real(samples[sb + 12]);
            Real minimumStep = Real(samples[sb + 14]);
            if (minimumStep != Real(0.02f) || step != minimumStep) return;
            GeodesicStateCart initial;
            initial.x = MakeVec4Cart(Real(samples[sb + 15]), Real(c0), Real(c1), Real(c2));
            initial.u = MakeVec4Cart(Real(samples[sb + 8]), Real(samples[sb + 9]),
                                     Real(samples[sb + 10]), Real(samples[sb + 11]));
            int coarseSubsteps = AdaptiveCoarseSubstepsForAttempt(step, minimumStep);
            AdaptiveGeodesicStep trial = AttemptAdaptiveGeodesicStepAtFloor(
                initial, step, minimumStep, false, false, p1, p2, p3, p4,
                0.0f, 0.0f, 0.0f, 0.0f, 0,
                AdaptiveIntegrationTolerance(), AdaptiveNullTolerance());
            results[rb + 0] = 1.0f;
            results[rb + 1] = trial.accepted ? 1.0f : 0.0f;
            results[rb + 2] = float(trial.errorRatio);
            results[rb + 3] = float(trial.nullResidual);
            results[rb + 4] = float(trial.projectedNullResidual);
            results[rb + 5] = float(coarseSubsteps);
            results[rb + 6] = float(coarseSubsteps * 2);
            results[rb + 7] = float(trial.stepFactor);
            results[rb + 8] = float(trial.candidate.x.t);
            results[rb + 9] = float(trial.candidate.x.x);
            results[rb + 10] = float(trial.candidate.x.y);
            results[rb + 11] = float(trial.candidate.x.z);
            results[rb + 12] = float(trial.candidate.u.t);
            results[rb + 13] = float(trial.candidate.u.x);
            results[rb + 14] = float(trial.candidate.u.y);
            results[rb + 15] = float(trial.candidate.u.z);
            results[rb + 16] = float(AdaptiveIntegrationTolerance());
            results[rb + 17] = float(AdaptiveNullTolerance());
            results[rb + 18] = float(step);
            results[rb + 19] = float(minimumStep);
            results[rb + 20] = float(initial.x.t); results[rb + 21] = float(initial.x.x);
            results[rb + 22] = float(initial.x.y); results[rb + 23] = float(initial.x.z);
            results[rb + 24] = float(initial.u.t); results[rb + 25] = float(initial.u.x);
            results[rb + 26] = float(initial.u.y); results[rb + 27] = float(initial.u.z);
            return;
        }
        // Direct event-domain witness for the production adaptive RK4
        // authority. c=(x,y,z), u=(t,x,y,z), h=attempted step.
        GeodesicStateCart state;
        state.x = MakeVec4Cart(Real(0.0f), Real(c0), Real(c1), Real(c2));
        state.u = MakeVec4Cart(Real(samples[sb + 8]), Real(samples[sb + 9]),
                               Real(samples[sb + 10]), Real(samples[sb + 11]));
        Vec4Cart secondStage = AddVec4Cart(state.x, ScaleVec4Cart(state.u, Real(0.5f * samples[sb + 12])));
        AdaptiveGeodesicStep attempted = AttemptAdaptiveGeodesicStep(
            state, Real(samples[sb + 12]), false, false, p1, p2, p3, p4,
            0.0f, 0.0f, 0.0f, 0.0f, 0, Real(1.0f), Real(1.0f));
        results[rb + 0] = IsKerrSchildFamilyEventRepresented(state.x, p1, p2, p3, p4) ? 1.0f : 0.0f;
        results[rb + 1] = IsKerrSchildFamilyEventRepresented(secondStage, p1, p2, p3, p4) ? 1.0f : 0.0f;
        results[rb + 2] = attempted.accepted ? 1.0f : 0.0f;
        results[rb + 3] = float(attempted.candidate.x.x);
        results[rb + 4] = float(attempted.candidate.x.y);
        results[rb + 5] = float(attempted.candidate.x.z);
        results[rb + 6] = float(attempted.errorRatio);
        results[rb + 7] = float(attempted.stepFactor);
    } else if (opcode == OP_ADAPTIVE_MINIMUM_RETRY) {
        // Four finite flat-space controller controls: h is the original .02f
        // floor, aux0 chooses its represented neighbour, and aux1 is one ULP
        // supplied by host nextafter at this Real rung. No new buffer layout.
        Real minimumStep = Real(samples[sb + 12]);
        Real quantum = Real(samples[sb + 14]);
        float above = samples[sb + 13];
        if (metricId != kMetricKerrSchild || p1 != 0.0f || p2 != 0.0f ||
            p3 != 0.0f || p4 != 0.0f || minimumStep != Real(0.02f) ||
            !isfinite(quantum) || quantum <= Real(0.0f) ||
            !(above == 0.0f || above == 1.0f)) return;
        Real initialStep = minimumStep + (above == 1.0f ? quantum : Real(0.0f));
        Real adaptiveStep = initialStep;
        GeodesicStateCart initial;
        initial.x = MakeVec4Cart(Real(0.0f), Real(c0), Real(c1), Real(c2));
        initial.u = MakeVec4Cart(Real(samples[sb + 8]), Real(samples[sb + 9]),
                                 Real(samples[sb + 10]), Real(samples[sb + 11]));
        GeodesicStateCart state = initial;
        uint attempts = 0, accepted = 0;
        Real affine = Real(0.0f);
        bool floorTerminated = false, retrySelected = false, exactFloorRetry = false;
        bool firstAccepted = false, firstAtFloor = false, secondRejected = false;
        Real firstError = Real(0.0f), firstNull = Real(0.0f);
        Real firstProjectedNull = Real(0.0f), firstFactor = Real(0.0f), secondNull = Real(0.0f);
        int firstCoarseSubsteps = 0, secondCoarseSubsteps = 0;
        for (int attempt = 0; attempt < 2; ++attempt) {
            Real dt = adaptiveStep;
            if (attempt == 1) exactFloorRetry = dt == minimumStep;
            int coarseSubsteps = AdaptiveCoarseSubstepsForAttempt(dt, minimumStep);
            if (attempt == 0) firstCoarseSubsteps = coarseSubsteps;
            else secondCoarseSubsteps = coarseSubsteps;
            ++attempts;
            AdaptiveGeodesicStep trial = AttemptAdaptiveGeodesicStepAtFloor(
                state, dt, minimumStep, false, false, p1, p2, p3, p4,
                0.0f, 0.0f, 0.0f, 0.0f, 0,
                AdaptiveIntegrationTolerance(), AdaptiveNullTolerance());
            if (attempt == 0) {
                firstAccepted = trial.accepted;
                firstError = trial.errorRatio; firstNull = trial.nullResidual;
                firstProjectedNull = trial.projectedNullResidual; firstFactor = trial.stepFactor;
                firstAtFloor = AdaptiveAttemptAlreadyAtMinimumStep(dt, minimumStep);
            } else {
                secondRejected = !trial.accepted;
                secondNull = trial.nullResidual;
            }
            if (trial.accepted) {
                state = trial.candidate; affine += dt; ++accepted;
                break;
            }
            if (AdaptiveAttemptAlreadyAtMinimumStep(dt, minimumStep)) {
                floorTerminated = true;
                break;
            }
            adaptiveStep = max(minimumStep, dt * trial.stepFactor);
            if (attempt == 0) retrySelected = adaptiveStep == minimumStep;
        }
        bool unchanged = all(Real4(state.x.t, state.x.x, state.x.y, state.x.z) ==
                             Real4(initial.x.t, initial.x.x, initial.x.y, initial.x.z)) &&
                         all(Real4(state.u.t, state.u.x, state.u.y, state.u.z) ==
                             Real4(initial.u.t, initial.u.x, initial.u.y, initial.u.z));
        results[rb + 0] = 1.0f;
        results[rb + 1] = initialStep > minimumStep ? 1.0f : 0.0f;
        results[rb + 2] = float((initialStep - minimumStep) / quantum);
        results[rb + 3] = firstAccepted ? 1.0f : 0.0f;
        results[rb + 4] = float(firstError);
        results[rb + 5] = float(firstNull);
        results[rb + 6] = float(firstProjectedNull);
        results[rb + 7] = firstAtFloor ? 1.0f : 0.0f;
        results[rb + 8] = float(firstFactor);
        results[rb + 9] = retrySelected ? 1.0f : 0.0f;
        results[rb + 10] = float(attempts);
        results[rb + 11] = float(accepted);
        results[rb + 12] = floorTerminated ? 1.0f : 0.0f;
        results[rb + 13] = exactFloorRetry ? 1.0f : 0.0f;
        results[rb + 14] = secondRejected ? 1.0f : 0.0f;
        results[rb + 15] = float(secondNull);
        results[rb + 16] = unchanged ? 1.0f : 0.0f;
        results[rb + 17] = float(affine / minimumStep);
        results[rb + 18] = float(state.x.t); results[rb + 19] = float(state.x.x);
        results[rb + 20] = float(state.x.y); results[rb + 21] = float(state.x.z);
        results[rb + 22] = float(state.u.t); results[rb + 23] = float(state.u.x);
        results[rb + 24] = float(state.u.y); results[rb + 25] = float(state.u.z);
        results[rb + 26] = float(firstCoarseSubsteps);
        results[rb + 27] = float(firstCoarseSubsteps * 2);
        results[rb + 28] = float(secondCoarseSubsteps);
        results[rb + 29] = float(secondCoarseSubsteps * 2);
    } else if (opcode == OP_BEAM_ELLIPSE) {
        // c0,c1,c2,u0 are the row-major transverse Jacobi map.
        float semiMajor, semiMinor, orientation, determinant;
        BeamEllipseFromTransverseMap(c0, c1, c2, samples[sb + 8], semiMajor, semiMinor,
                                     orientation, determinant);
        results[rb + 0] = semiMajor;
        results[rb + 1] = semiMinor;
        results[rb + 2] = orientation;
        results[rb + 3] = determinant;
    } else if (opcode == OP_CELESTIAL_TANGENT_BASIS) {
        // c0,c1,c2 are a finite nonzero celestial direction. This is the same
        // helper called by the terminal Sachs screen and point-star filter.
        float3 first;
        float3 second;
        MakeCelestialTangentBasis(float3(c0, c1, c2), first, second);
        results[rb + 0] = first.x;
        results[rb + 1] = first.y;
        results[rb + 2] = first.z;
        results[rb + 3] = second.x;
        results[rb + 4] = second.y;
        results[rb + 5] = second.z;
    } else if (opcode == OP_POINT_STAR_ANGULAR_WEIGHT) {
        // p1,p2=major/minor angular widths, p3=orientation; c=direction,
        // u0..u2=star direction. Exercise the actual live filter authority.
        float3 direction = float3(c0, c1, c2);
        float3 star = float3(samples[sb + 8], samples[sb + 9], samples[sb + 10]);
        float3 first, second;
        MakeCelestialTangentBasis(direction, first, second);
        results[rb] = PointStarAngularWeight(
            direction, star, first, second, min(4.0f * p1, PI), cos(p3), sin(p3),
            1.0f / (p1 * p1), 1.0f / (p2 * p2));
    } else if (opcode == OP_AFFINE_CLOCK) {
        // Actual central RK4 clocks, not an independently supplied trajectory.
        // h=total affine length, aux0=1..4 equal intervals, aux1=point seed.
        // Kerr M=a=Q=Lambda=0 and warp vs=0 are flat. Supported Ellis is
        // ultrastatic: its temporal clock is exact despite spatial curvature.
        // Outputs 0..6: success/count/affine/t/x/u.t/u.x; 7..8: normalized
        // time/flat-space clock error; 9: Jacobi applicability; 10..13: actual
        // xiA.z/xiB.w/VA.z/VB.w; 14..19: normalized Jacobi/clock residuals.
        [unroll] for (uint slot = 0; slot < 20; ++slot) results[rb + slot] = 0.0f;
        Real total = Real(samples[sb + 12]);
        float countValue = samples[sb + 13];
        Real seed = Real(samples[sb + 14]);
        bool isFlatKerr = metricId == kMetricKerrSchild &&
            p1 == 0.0f && p2 == 0.0f && p3 == 0.0f && p4 == 0.0f;
        bool isFlatWarp = metricId == kMetricWarpDrive &&
            p1 == 0.0f && p2 == 1.0f && p3 == 1.0f;
        bool isEllis = metricId == kMetricMorrisThorne &&
            p1 == 2.0f && p2 == 0.0f && p3 == 0.0f;
        if (!(isFlatKerr || isFlatWarp || isEllis) || !isfinite(total) ||
            total <= Real(0.0) || !isfinite(seed) || seed <= Real(0.0) ||
            !isfinite(countValue) || countValue < 1.0f || countValue > 4.0f ||
            floor(countValue) != countValue || c0 != 8.0f) return;
        int intervalCount = int(countValue);
        Real h = total / Real(intervalCount);
        GeodesicStateCart state;
        state.x = MakeVec4Cart(Real(0.0), Real(c0), Real(0.0), Real(0.0));
        Real radialTangent = isEllis ? Real(1.0) /
            (Real(1.0) + Real(p1) * Real(p1) / (Real(4.0) * Real(c0) * Real(c0))) : Real(1.0);
        state.u = MakeVec4Cart(Real(-1.0), radialTangent, Real(0.0), Real(0.0));
        Real4 xiA = Real4(0.0f), xiB = Real4(0.0f);
        Real4 VA = Real4(Real(0.0), Real(0.0), seed, Real(0.0));
        Real4 VB = Real4(Real(0.0), Real(0.0), Real(0.0), seed);
        Real affine = Real(0.0);
        int completed = 0;
        for (int interval = 0; interval < intervalCount; ++interval) {
            GeodesicStateCart next;
            if (isEllis) {
                // Direct production RK4 isolates the ultrastatic coefficient
                // from adaptive temporal projection of spatial truncation.
                if (!IntegrateGeodesicRK4MorrisThorneCart(state, h, p1, p2, 0, next)) break;
            } else {
                AdaptiveGeodesicStep trial = AttemptAdaptiveGeodesicStep(
                    state, h, isFlatWarp, false, 0.0f, 0.0f, 0.0f, 0.0f,
                    0.0f, 1.0f, 1.0f, 0.0f, 0,
                    AdaptiveIntegrationTolerance(), AdaptiveNullTolerance());
                if (!trial.accepted) break;
                next = trial.candidate;
            }
            if (isFlatKerr) {
                AdvanceJacobiPairAcceptedSegment(state.x, state.u, next.x, next.u, h,
                    0.0f, 0.0f, 0.0f, 0.0f, xiA, VA, xiB, VB);
            }
            state = next;
            affine += h;
            completed += 1;
        }
        // Subtract and normalize in Real BEFORE the float ABI conversion:
        // float-rounded 1/6 widened to fp64 otherwise hides in raw readback.
        results[rb + 0] = completed == intervalCount ? 1.0f : 0.0f;
        results[rb + 1] = float(completed);
        results[rb + 2] = float(affine);
        results[rb + 3] = float(state.x.t);
        results[rb + 4] = float(state.x.x);
        results[rb + 5] = float(state.u.t);
        results[rb + 6] = float(state.u.x);
        results[rb + 7] = float((state.x.t + total) / total);
        if (!isEllis) results[rb + 8] = float((state.x.x - Real(c0) - total) / total);
        results[rb + 9] = isFlatKerr ? 1.0f : 0.0f;
        if (isFlatKerr) {
            Real expected = seed * total;
            results[rb + 10] = float(xiA.z);
            results[rb + 11] = float(xiB.w);
            results[rb + 12] = float(VA.z);
            results[rb + 13] = float(VB.w);
            results[rb + 14] = float((xiA.z - expected) / expected);
            results[rb + 15] = float((xiB.w - expected) / expected);
            results[rb + 16] = float((state.x.x - Real(c0) - xiA.z / seed) / total);
            results[rb + 17] = float((abs(xiA.x) + abs(xiA.y) + abs(xiA.w) +
                abs(xiB.x) + abs(xiB.y) + abs(xiB.z)) / expected +
                (abs(VA.x) + abs(VA.y) + abs(VA.w) + abs(VB.x) + abs(VB.y) + abs(VB.z)) / seed);
            results[rb + 18] = float((VA.z - seed) / seed);
            results[rb + 19] = float((VB.w - seed) / seed);
        }
    } else if (opcode == OP_JACOBI_RADIAL_CONGRUENCE) {
        // Integrate a two-axis point-source bundle along the exact affinely
        // parameterised ingoing Schwarzschild principal null ray
        // (T,x)=(lambda,r0-lambda), k=(1,-1,0,0). The analytic Sachs axes are
        // both seed*lambda. p1=M; c0=start radius, c1=end radius, c2=max step;
        // h=seed. This is scalar/tiny-compute evidence and creates no image.
        Real startRadius = Real(c0);
        Real endRadius = Real(c1);
        Real maxSegment = Real(c2);
        Real seed = Real(samples[sb + 12]);
        Real4 xiA = Real4(0.0f);
        Real4 xiB = Real4(0.0f);
        Real4 VA = Real4(Real(0.0), Real(0.0), seed, Real(0.0));
        Real4 VB = Real4(Real(0.0), Real(0.0), Real(0.0), seed);
        Real radius = startRadius;
        Real affine = Real(0.0);
        int steps = 0;
        if (p1 > 0.0f && endRadius > Real(2.0f * p1) &&
            startRadius > endRadius && maxSegment > Real(0.0)) {
            for (int segment = 0; segment < 128 && radius > endRadius; ++segment) {
                Real dLambda = min(maxSegment, radius - endRadius);
                Vec4Cart startPosition = MakeVec4Cart(affine, radius, Real(0.0), Real(0.0));
                Vec4Cart endPosition = MakeVec4Cart(
                    affine + dLambda, radius - dLambda, Real(0.0), Real(0.0));
                Vec4Cart tangent = MakeVec4Cart(Real(1.0), Real(-1.0), Real(0.0), Real(0.0));
                AdvanceJacobiPairAcceptedSegment(
                    startPosition, tangent, endPosition, tangent, dLambda,
                    p1, 0.0f, 0.0f, 0.0f, xiA, VA, xiB, VB);
                affine += dLambda;
                radius -= dLambda;
                steps += 1;
            }
        }
        results[rb + 0] = float(xiA.z);
        results[rb + 1] = float(xiB.w);
        results[rb + 2] = float(xiA.x);
        results[rb + 3] = float(xiA.y);
        results[rb + 4] = float(xiB.x);
        results[rb + 5] = float(xiB.y);
        results[rb + 6] = float(VA.z);
        results[rb + 7] = float(VB.w);
        results[rb + 8] = float(affine);
        results[rb + 9] = float(steps);
    } else if (opcode == OP_DEVIATION) {
        // Full-Riemann ray-bundle deviation at a Cartesian point.
        // p1=M, p2=a, p3=Q, p4=Lambda; c=(x,y,z);
        // u=(k^t,k^x,k^y,k^z); h,aux0..2=(xi^t,xi^x,xi^y,xi^z).
        Vec4Cart pos = MakeVec4Cart(0.0f, c0, c1, c2);
        Vec4Cart k = MakeVec4Cart(samples[sb + 8], samples[sb + 9], samples[sb + 10], samples[sb + 11]);
        Real4 xi = Real4(Real(samples[sb + 12]), Real(samples[sb + 13]),
                          Real(samples[sb + 14]), Real(samples[sb + 15]));
        Real4 full = GeodesicDeviationAccelFullRiemann(pos, k, xi, p1, p2, p3, p4);
        results[rb + 0] = float(full.x); results[rb + 1] = float(full.y);
        results[rb + 2] = float(full.z); results[rb + 3] = float(full.w);
        results[rb + 4] = 0.0f; results[rb + 5] = 0.0f;
        results[rb + 6] = 0.0f; results[rb + 7] = 0.0f;
        results[rb + 8] = length(float3(float(full.y), float(full.z), float(full.w)));
    }
}
