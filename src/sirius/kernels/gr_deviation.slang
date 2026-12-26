// Ray-bundle geodesic deviation (DNGR's distinguishing technique). The sole
// represented path contracts the full Riemann tensor:
//
//   R^mu_nu_rho_sigma is finite-differenced from the analytic
//      Christoffels, contracted D^2 xi^mu/dl^2 = -R^mu_nu_rho_sigma k^nu xi^rho
//      k^sigma (RDOP002A.cu getRiemannTensor + geodesicDeviationAccel,
//      DNGR eq A.18-A.19).
//
// Chart choice, deliberate and documented: the .cu evaluated the Riemann path
// through a spherical<->Cartesian Christoffel transform while the render
// integrated in one chart, mixing charts within a step. This port evaluates
// deviation in the same Kerr-Schild Cartesian chart the render integrator uses
// (gr_integrator IntegrateGeodesicRK4Cart), so k, xi, and R share one chart.
// The Riemann formula is retained, while its connection derivative uses a
// precision-matched central stencil pinned against an independent analytic
// Schwarzschild tensor and closed-form radial congruence by non-image Vulkan
// parity probes.
module gr_deviation;

import gr_types;
import gr_metrics;

// Riemann tensor from precision-matched central differences of the
// Kerr-Schild Christoffels.
// R[mu][nu][rho][sigma]. Time derivatives vanish (stationary spacetime),
// matching the .cu.
public void GetRiemannTensorCart(
    Vec4Cart x, float M, float a, float Q, float Lambda,
    out Real R[4][4][4][4])
{
    [unroll] for (int mu = 0; mu < 4; mu++)
        [unroll] for (int nu = 0; nu < 4; nu++)
            [unroll] for (int rho = 0; rho < 4; rho++)
                [unroll] for (int sig = 0; sig < 4; sig++)
                    R[mu][nu][rho][sig] = 0.0f;

    Real Gamma[4][4][4];
    GetKerrSchildFamilyChristoffel(x, M, a, Q, Lambda, Gamma);

    Real r = ComputeKerrRadiusCart(x.x, x.y, x.z, Real(a));
    // The fp64 rung uses a fourth-order five-point stencil. The fp32 rung uses
    // a sixth-order seven-point stencil and its roundoff-balanced step; the
    // former 0.1% two-point subtraction lost up to 1.4% of an analytic
    // Schwarzschild tidal contraction to cancellation.
#ifdef SIRIUS_FP64
    const Real eps = Real(0.001) * max(Real(1.0), r);
#else
    // The seventh-root balance between O(h^6) truncation and O(epsilon/h)
    // cancellation is about 0.1 in isolation. Use the more conservative 0.04
    // scale to retain margin for strong-field metric variation.
    const Real eps = Real(0.04) * max(Real(1.0), r);
#endif

    // dGamma[rho][mu][nu][sigma] = d_rho Gamma^mu_nu_sigma.
    Real dGamma[4][4][4][4];
    [unroll] for (int mu = 0; mu < 4; mu++)
        [unroll] for (int nu = 0; nu < 4; nu++)
            [unroll] for (int sig = 0; sig < 4; sig++)
                dGamma[0][mu][nu][sig] = 0.0f;

    for (int rho = 1; rho < 4; rho++) {
        // Reuse the original two work arrays at each stencil distance.
        Real Gamma_plus[4][4][4];
        Real Gamma_minus[4][4][4];
#ifdef SIRIUS_FP64
        [loop] for (int distance = 1; distance <= 2; ++distance) {
#else
        [loop] for (int distance = 1; distance <= 3; ++distance) {
#endif
            Vec4Cart xp = x;
            Vec4Cart xm = x;
            if (rho == 1) {
                if (distance == 1) {
                    xp.x += eps;
                    xm.x -= eps;
                } else if (distance == 2) {
                    xp.x += 2.0f * eps;
                    xm.x -= 2.0f * eps;
#ifndef SIRIUS_FP64
                } else {
                    xp.x += 3.0f * eps;
                    xm.x -= 3.0f * eps;
#endif
                }
            } else if (rho == 2) {
                if (distance == 1) {
                    xp.y += eps;
                    xm.y -= eps;
                } else if (distance == 2) {
                    xp.y += 2.0f * eps;
                    xm.y -= 2.0f * eps;
#ifndef SIRIUS_FP64
                } else {
                    xp.y += 3.0f * eps;
                    xm.y -= 3.0f * eps;
#endif
                }
            } else {
                if (distance == 1) {
                    xp.z += eps;
                    xm.z -= eps;
                } else if (distance == 2) {
                    xp.z += 2.0f * eps;
                    xm.z -= 2.0f * eps;
#ifndef SIRIUS_FP64
                } else {
                    xp.z += 3.0f * eps;
                    xm.z -= 3.0f * eps;
#endif
                }
            }

            GetKerrSchildFamilyChristoffel(xp, M, a, Q, Lambda, Gamma_plus);
            GetKerrSchildFamilyChristoffel(xm, M, a, Q, Lambda, Gamma_minus);

            if (distance == 1) {
                for (int mu = 0; mu < 4; mu++)
                    for (int nu = 0; nu < 4; nu++)
                        for (int sig = 0; sig < 4; sig++)
                            dGamma[rho][mu][nu][sig] =
#ifdef SIRIUS_FP64
                                8.0f * (Gamma_plus[mu][nu][sig] - Gamma_minus[mu][nu][sig]);
#else
                                45.0f * (Gamma_plus[mu][nu][sig] - Gamma_minus[mu][nu][sig]);
#endif
            } else if (distance == 2) {
                for (int mu = 0; mu < 4; mu++)
                    for (int nu = 0; nu < 4; nu++)
                        for (int sig = 0; sig < 4; sig++)
#ifdef SIRIUS_FP64
                            dGamma[rho][mu][nu][sig] =
                                (dGamma[rho][mu][nu][sig] -
                                 (Gamma_plus[mu][nu][sig] - Gamma_minus[mu][nu][sig])) /
                                (12.0f * eps);
#else
                            dGamma[rho][mu][nu][sig] -=
                                9.0f * (Gamma_plus[mu][nu][sig] - Gamma_minus[mu][nu][sig]);
#endif
#ifndef SIRIUS_FP64
            } else {
                for (int mu = 0; mu < 4; mu++)
                    for (int nu = 0; nu < 4; nu++)
                        for (int sig = 0; sig < 4; sig++)
                            dGamma[rho][mu][nu][sig] =
                                (dGamma[rho][mu][nu][sig] +
                                 (Gamma_plus[mu][nu][sig] - Gamma_minus[mu][nu][sig])) /
                                (60.0f * eps);
#endif
            }
        }
    }

    // R^mu_nu_rho_sigma = d_rho Gamma^mu_nu_sigma - d_sigma Gamma^mu_nu_rho
    //                   + Gamma^mu_lam_rho Gamma^lam_nu_sigma
    //                   - Gamma^mu_lam_sigma Gamma^lam_nu_rho.
    for (int mu = 0; mu < 4; mu++)
        for (int nu = 0; nu < 4; nu++)
            for (int rho = 0; rho < 4; rho++)
                for (int sig = 0; sig < 4; sig++) {
                    Real val = dGamma[rho][mu][nu][sig] - dGamma[sig][mu][nu][rho];
                    for (int lam = 0; lam < 4; lam++)
                        val += Gamma[mu][lam][rho] * Gamma[lam][nu][sig]
                             - Gamma[mu][lam][sig] * Gamma[lam][nu][rho];
                    R[mu][nu][rho][sig] = val;
                }
}

// Contract a precomputed Riemann tensor with one deviation vector. A beam has
// two vectors, so separating construction from contraction prevents computing
// the same 256-component tensor twice per geodesic step.
public Real4 GeodesicDeviationAccelFromRiemann(
    Real R[4][4][4][4], Vec4Cart k, Real4 xi) {
    Real k_arr[4] = { k.t, k.x, k.y, k.z };
    Real xi_arr[4] = { xi.x, xi.y, xi.z, xi.w };
    Real accel[4] = { 0.0f, 0.0f, 0.0f, 0.0f };

    for (int mu = 0; mu < 4; mu++)
        for (int nu = 0; nu < 4; nu++)
            for (int rho = 0; rho < 4; rho++)
                for (int sig = 0; sig < 4; sig++)
                    accel[mu] -= R[mu][nu][rho][sig] * k_arr[nu] * xi_arr[rho] * k_arr[sig];

    return Real4(accel[0], accel[1], accel[2], accel[3]);
}

// Coordinate form of the covariant Jacobi system. V = D xi/dlambda is a
// vector, so both xi and V carry connection terms in coordinate components.
// Advancing xi'' = -R(k,xi)k as an ordinary Cartesian second derivative drops
// these terms and is not equivalent outside an inertial chart.
public void GeodesicDeviationRhs(
    Real Gamma[4][4][4], Real R[4][4][4][4], Vec4Cart k, Real4 xi, Real4 V,
    out Real4 dXi, out Real4 dV) {
    Real k_arr[4] = { k.t, k.x, k.y, k.z };
    Real xi_arr[4] = { xi.x, xi.y, xi.z, xi.w };
    Real V_arr[4] = { V.x, V.y, V.z, V.w };
    Real d_xi[4] = { 0.0f, 0.0f, 0.0f, 0.0f };
    Real d_v[4] = { 0.0f, 0.0f, 0.0f, 0.0f };

    for (int mu = 0; mu < 4; ++mu) {
        d_xi[mu] = V_arr[mu];
        for (int alpha = 0; alpha < 4; ++alpha) {
            for (int beta = 0; beta < 4; ++beta) {
                d_xi[mu] -= Gamma[mu][alpha][beta] * k_arr[alpha] * xi_arr[beta];
                d_v[mu] -= Gamma[mu][alpha][beta] * k_arr[alpha] * V_arr[beta];
            }
        }
        for (int nu = 0; nu < 4; ++nu)
            for (int rho = 0; rho < 4; ++rho)
                for (int sigma = 0; sigma < 4; ++sigma)
                    d_v[mu] -= R[mu][nu][rho][sigma] * k_arr[nu] * xi_arr[rho] * k_arr[sigma];
    }
    dXi = Real4(d_xi[0], d_xi[1], d_xi[2], d_xi[3]);
    dV = Real4(d_v[0], d_v[1], d_v[2], d_v[3]);
}

// Advance both columns of a ray bundle across one accepted central-ray
// segment. Connection and curvature are evaluated at the start, cubic-Hermite
// midpoint, and end so this is the single device authority used by the trace
// kernel and the non-image analytic congruence probe.
public void AdvanceJacobiPairAcceptedSegment(
    Vec4Cart startPosition, Vec4Cart startTangent,
    Vec4Cart endPosition, Vec4Cart endTangent, Real dLambda,
    float M, float a, float Q, float Lambda,
    inout Real4 xiA, inout Real4 VA, inout Real4 xiB, inout Real4 VB) {
    // The step order writes every value before its first read. The compiler cannot
    // see that through the loop, so the zeros keep undefined values out of it.
    Real R[4][4][4][4] = {};
    Real Gamma[4][4][4] = {};
    const Real4 zero = Real4(Real(0.0));
    Real4 k1XiA = zero, k1VA = zero, k2XiA = zero, k2VA = zero;
    Real4 k3XiA = zero, k3VA = zero, k4XiA = zero, k4VA = zero;
    Real4 k1XiB = zero, k1VB = zero, k2XiB = zero, k2VB = zero;
    Real4 k3XiB = zero, k3VB = zero, k4XiB = zero, k4VB = zero;

    Vec4Cart phaseTangent = startTangent;
    [loop] for (int step = 0; step < 8; ++step) {
        if (step == 0 || step == 2 || step == 6) {
            Vec4Cart phasePosition;
            if (step == 0) {
                phasePosition = startPosition;
                phaseTangent = startTangent;
            } else if (step == 2) {
                Vec4Cart midpointPosition = AddVec4Cart(
                    ScaleVec4Cart(AddVec4Cart(startPosition, endPosition), Real(0.5)),
                    ScaleVec4Cart(
                        AddVec4Cart(startTangent, ScaleVec4Cart(endTangent, Real(-1.0))),
                        dLambda / Real(8.0)));
                Vec4Cart midpointTangent = AddVec4Cart(
                    ScaleVec4Cart(
                        AddVec4Cart(endPosition, ScaleVec4Cart(startPosition, Real(-1.0))),
                        Real(1.5) / dLambda),
                    ScaleVec4Cart(AddVec4Cart(startTangent, endTangent), Real(-0.25)));
                phasePosition = midpointPosition;
                phaseTangent = midpointTangent;
            } else {
                phasePosition = endPosition;
                phaseTangent = endTangent;
            }
            GetRiemannTensorCart(phasePosition, M, a, Q, Lambda, R);
            GetKerrSchildFamilyChristoffel(phasePosition, M, a, Q, Lambda, Gamma);
        }

        Real4 stepXi, stepV;
        if (step == 0) {
            stepXi = xiA;
            stepV = VA;
        } else if (step == 1) {
            stepXi = xiB;
            stepV = VB;
        } else if (step == 2) {
            stepXi = xiA + k1XiA * (Real(0.5) * dLambda);
            stepV = VA + k1VA * (Real(0.5) * dLambda);
        } else if (step == 3) {
            stepXi = xiA + k2XiA * (Real(0.5) * dLambda);
            stepV = VA + k2VA * (Real(0.5) * dLambda);
        } else if (step == 4) {
            stepXi = xiB + k1XiB * (Real(0.5) * dLambda);
            stepV = VB + k1VB * (Real(0.5) * dLambda);
        } else if (step == 5) {
            stepXi = xiB + k2XiB * (Real(0.5) * dLambda);
            stepV = VB + k2VB * (Real(0.5) * dLambda);
        } else if (step == 6) {
            stepXi = xiA + k3XiA * dLambda;
            stepV = VA + k3VA * dLambda;
        } else {
            stepXi = xiB + k3XiB * dLambda;
            stepV = VB + k3VB * dLambda;
        }

        Real4 stepDXi, stepDV;
        GeodesicDeviationRhs(Gamma, R, phaseTangent, stepXi, stepV, stepDXi, stepDV);
        if (step == 0) {
            k1XiA = stepDXi;
            k1VA = stepDV;
        } else if (step == 1) {
            k1XiB = stepDXi;
            k1VB = stepDV;
        } else if (step == 2) {
            k2XiA = stepDXi;
            k2VA = stepDV;
        } else if (step == 3) {
            k3XiA = stepDXi;
            k3VA = stepDV;
        } else if (step == 4) {
            k2XiB = stepDXi;
            k2VB = stepDV;
        } else if (step == 5) {
            k3XiB = stepDXi;
            k3VB = stepDV;
        } else if (step == 6) {
            k4XiA = stepDXi;
            k4VA = stepDV;
        } else {
            k4XiB = stepDXi;
            k4VB = stepDV;
        }
    }

    const Real sixthStep = dLambda / Real(6.0);
    xiA += (k1XiA + k2XiA * Real(2.0) + k3XiA * Real(2.0) + k4XiA) * sixthStep;
    VA += (k1VA + k2VA * Real(2.0) + k3VA * Real(2.0) + k4VA) * sixthStep;
    xiB += (k1XiB + k2XiB * Real(2.0) + k3XiB * Real(2.0) + k4XiB) * sixthStep;
    VB += (k1VB + k2VB * Real(2.0) + k3VB * Real(2.0) + k4VB) * sixthStep;
}

// Full-Riemann deviation acceleration D^2 xi^mu/dl^2 (DNGR eq A.19).
public Real4 GeodesicDeviationAccelFullRiemann(
    Vec4Cart x, Vec4Cart k, Real4 xi, float M, float a, float Q, float Lambda)
{
    Real R[4][4][4][4];
    GetRiemannTensorCart(x, M, a, Q, Lambda, R);
    return GeodesicDeviationAccelFromRiemann(R, k, xi);
}

// Deterministic tangent basis on the unit celestial sphere. The beam ellipse
// angle is measured in this basis and point-catalogue filtering consumes that
// same angle, so the least-aligned reference-axis decision must have one device
// authority. This mirrors core/celestial_tangent_basis.h.
public void MakeCelestialTangentBasis<T:__BuiltinFloatingPointType>(vector<T,3> inputDirection,
                                      out vector<T,3> first, out vector<T,3> second) {
    vector<T,3> direction = normalize(inputDirection);
    // Positive normalization preserves ordering; rounded normalization can
    // invent a tie and rotate wide screens relative to the float catalogue.
    vector<T,3> reference;
    if (abs(inputDirection.x) <= abs(inputDirection.y) && abs(inputDirection.x) <= abs(inputDirection.z)) {
        reference = vector<T,3>(T(1), T(0), T(0));
    } else if (abs(inputDirection.y) <= abs(inputDirection.z)) {
        reference = vector<T,3>(T(0), T(1), T(0));
    } else {
        reference = vector<T,3>(T(0), T(0), T(1));
    }
    vector<T,3> projected = reference - dot(reference, direction) * direction;
    T inverseNorm = T(1) / sqrt(dot(projected, projected));
    first = projected * inverseNorm;
    // Remove the identically zero longitudinal cross product before rounding.
    second = cross(direction, reference) * inverseNorm;
}

// Singular-value geometry of the propagated transverse 2x2 Jacobi map. The
// semi-axes are its singular values and the orientation is the major
// eigenvector of J J^T, so a rotation of the input basis cannot rotate the
// rendered output ellipse. Shared by trace.slang and the parity probe to keep
// this final P2 projection a single device authority.
// Each nonzero frexp fraction is a signed 24-bit integer times 2^-24.
// Compute the 48-bit product in base 2^24 with 12-bit partial factors.
// Shifting by at most two bits aligns near-cancelling products exactly.
uint2 BeamProductDigits(float a, float b, uint shift) {
    uint ma = (asuint(a) & 0x007fffffu) | 0x00800000u;
    uint mb = (asuint(b) & 0x007fffffu) | 0x00800000u;
    uint ah = ma >> 12u, al = ma & 4095u;
    uint bh = mb >> 12u, bl = mb & 4095u;
    uint crossTerm = ah * bl + al * bh;
    uint low = (al * bl + ((crossTerm & 4095u) << 12u)) << shift;
    uint high = ((ah * bh + (crossTerm >> 12u)) << shift) + (low >> 24u);
    return uint2(high, low & 0x00ffffffu);
}

// GLSL Ldexp permits flushing below exponent -126 and has an undefined result
// above 128, even when the final value is finite. Bound every intrinsic call;
// monotone scaling keeps intermediate values representable whenever the final
// result is normal. A zero product needs no exponent alignment.
float BeamScaleExponent(float value, int exponent) {
    if (value == 0.0f) return value;
    while (exponent > 120) {
        value = ldexp(value, 120.0f);
        exponent -= 120;
    }
    while (exponent < -120) {
        value = ldexp(value, -120.0f);
        exponent += 120;
    }
    return ldexp(value, float(exponent));
}

public void BeamEllipseFromTransverseMap(float beamA, float beamB, float beamC, float beamD,
                                         out float semiMajor, out float semiMinor,
                                         out float orientation, out float determinant) {
    float scale = max(max(abs(beamA), abs(beamB)), max(abs(beamC), abs(beamD)));
    if (scale == 0.0f) {
        semiMajor = semiMinor = orientation = determinant = 0.0f;
        return;
    }
    int exponent;
    frexp(scale, exponent);
    float a = BeamScaleExponent(beamA, -exponent), b = BeamScaleExponent(beamB, -exponent);
    float c = BeamScaleExponent(beamC, -exponent), d = BeamScaleExponent(beamD, -exponent);
    // Separately scaled products retain representable determinants/minor axes
    // even when the common-normalized smallest coefficient underflows.
    int ae, be, ce, de;
    float af = frexp(beamA, ae), bf = frexp(beamB, be);
    float cf = frexp(beamC, ce), df = frexp(beamD, de);
    bool hasAD = beamA != 0.0f && beamD != 0.0f;
    bool hasBC = beamB != 0.0f && beamC != 0.0f;
    int determinantExponent = hasAD && hasBC ? max(ae + de, be + ce)
                            : hasAD ? ae + de : hasBC ? be + ce : 0;
    float normalizedDeterminant;
    if (hasAD && hasBC && abs((ae + de) - (be + ce)) <= 2 &&
        ((af < 0.0f) != (df < 0.0f)) == ((bf < 0.0f) != (cf < 0.0f))) {
        // Subtract in integer space before converting either product to
        // binary32. Reassociation of floating residuals can lose a full ulp.
        determinantExponent = min(ae + de, be + ce);
        uint2 ad = BeamProductDigits(af, df, uint(ae + de - determinantExponent));
        uint2 bc = BeamProductDigits(bf, cf, uint(be + ce - determinantExponent));
        int2 difference = int2(ad) - int2(bc);
        float magnitude = float(difference.x) * 16777216.0f + float(difference.y);
        normalizedDeterminant = ((af < 0.0f) != (df < 0.0f) ? -magnitude : magnitude)
                              * 3.552713678800500929355621337890625e-15f;
    } else {
        normalizedDeterminant = BeamScaleExponent(af * df, ae + de - determinantExponent) -
                                BeamScaleExponent(bf * cf, be + ce - determinantExponent);
    }
    float normalizedMajor = 0.5f * (length(float2(a + d, b - c)) +
                                     length(float2(a - d, b + c)));
    semiMajor = BeamScaleExponent(normalizedMajor, exponent);
    // The difference of the squared singular values loses small finite axes
    // already at float condition numbers around 1e4. Use their product instead.
    semiMinor = BeamScaleExponent(abs(normalizedDeterminant) / normalizedMajor,
                                 determinantExponent - exponent);
    orientation = 0.5f * atan2(2.0f * (a * c + b * d), a * a + b * b - c * c - d * d);
    determinant = BeamScaleExponent(normalizedDeterminant, determinantExponent);
}
