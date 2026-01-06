#include "crank-nicolson.h"

using GP::dt;
using namespace Space;
using Trap::V1;
using Trap::V2;

namespace CrankNicolson {
#if NO_OF_COMPONENT == 1
Array<3, double> Vcn1;
#if ROTATING_BEC
CNCoefficientRotating<GP_double_t> coFirstComp;
#else
CNCoefficient<GP_double_t> coFirstComp;
#endif
#elif NO_OF_COMPONENT == 2
Array<3, double> Vcn1, Vcn2;
#if ROTATING_BEC == 1
CNCoefficientRotating<GP_double_t> coFirstComp;
CNCoefficient<GP_double_t> coSecComp;
#elif ROTATING_BEC == 2
CNCoefficient<GP_double_t> coFirstComp;
CNCoefficientRotating<GP_double_t> coSecComp;
#elif ROTATING_BEC == 3
CNCoefficientRotating<GP_double_t> coFirstComp, coSecComp;
#else
CNCoefficient<GP_double_t> coFirstComp, coSecComp;
#endif
#endif

#if DISSIPATIVE_SYSTEM
dComplex iFact;
#else
#if REAL_TIME_PROPAGATION
constexpr dComplex iFact = Complex::ci;
#elif IMAGINARY_TIME_PROPAGATION
constexpr double iFact = 1;
#endif
#endif
}  // namespace CrankNicolson

/* *************************************************************************************************
 *                                     FUNCTION::GENCOEFFICIENT
 *****************************************************************************************************/

void CrankNicolson::genCoefficient(Condensate &BEC, CNCoefficient<GP_double_t> &coef) {
    double m     = BEC.atom.mass;
    double mass0 = Trap::mass0;

    double dtdx2 = 0.5 * dt / (dx * dx) * (mass0 / m), dtdy2 = 0.5 * dt / (dy * dy) * (mass0 / m),
           dtdz2 = 0.5 * dt / (dz * dz) * (mass0 / m);

#if DISSIPATIVE_SYSTEM
#if REAL_TIME_PROPAGATION
    iFact = (Complex::ci + GP::Damping::gamma);
#endif
#if IMAGINARY_TIME_PROPAGATION
    iFact = (1.0 - Complex::ci * GP::Damping::gamma);
#endif
#endif

    coef.A.x = -0.5 * iFact * dtdx2;
    coef.B.x = 1.0 + iFact * dtdx2;
    coef.C.x = 1.0 - iFact * dtdx2;

    coef.A.y = -0.5 * iFact * dtdy2;
    coef.B.y = 1.0 + iFact * dtdy2;
    coef.C.y = 1.0 - iFact * dtdy2;

    coef.A.z = -0.5 * iFact * dtdz2;
    coef.B.z = 1.0 + iFact * dtdz2;
    coef.C.z = 1.0 - iFact * dtdz2;

    const GP_double_t A0x = coef.B.x, Ax = coef.A.x;
    const GP_double_t A0y = coef.B.y, Ay = coef.A.y;
    const GP_double_t A0z = coef.B.z, Az = coef.A.z;

    coef.Gamma.x.resize(NX - 1);
    coef.Alpha.x.resize(NX - 1);

    coef.Gamma.y.resize(NY - 1);
    coef.Alpha.y.resize(NY - 1);

    coef.Gamma.z.resize(NZ - 1);
    coef.Alpha.z.resize(NZ - 1);

    coef.Alpha.x(NX - 2) = 0.0;
    coef.Gamma.x(NX - 2) = -1.0 / A0x;

    coef.Alpha.y(NY - 2) = 0.0;
    coef.Gamma.y(NY - 2) = -1.0 / A0y;

    coef.Alpha.z(NZ - 2) = 0.0;
    coef.Gamma.z(NZ - 2) = -1.0 / A0z;

    for (size_t i = NX - 2; i >= 1; i--) {
        coef.Alpha.x(i - 1) = coef.Gamma.x(i) * Ax;
        coef.Gamma.x(i - 1) = -1.0 / (A0x + Ax * coef.Alpha.x(i - 1));
    }

    for (size_t j = NY - 2; j >= 1; j--) {
        coef.Alpha.y(j - 1) = coef.Gamma.y(j) * Ay;
        coef.Gamma.y(j - 1) = -1.0 / (A0y + Ay * coef.Alpha.y(j - 1));
    }

    for (size_t k = NZ - 2; k >= 1; k--) {
        coef.Alpha.z(k - 1) = coef.Gamma.z(k) * Az;
        coef.Gamma.z(k - 1) = -1.0 / (A0z + Az * coef.Alpha.z(k - 1));
    }
}

/*************************************************************************************************
 *                                  Function:: nonDerivative
 *************************************************************************************************/
void CrankNicolson::nonDerivative() {
    using namespace Component;
    using namespace ScatteringLength;

#if REAL_TIME_PROPAGATION
#if DISSIPATIVE_SYSTEM
    static const dComplex iFact = (Complex::ci + GP::Damping::gamma);
#else
    static const dComplex iFact = Complex::ci;
#endif
#endif

#if LHY_CORRECTION_NON_DIPOLAR
    static const double fact =
        (32 / (3 * sqrt(M_PI))) * (4 * M_PI * GlobalConst::BohrRad / Trap::lengthScale);
#if NO_OF_COMPONENT == 1
    static const double lhyFactOuter1 =
        ScatteringLength::a11 * fact * Trap::mass0 / Component::BEC1.atom.mass;
    static const double lhyFact1 = Component::BEC1.atom.number * ScatteringLength::a11 *
                                   GlobalConst::BohrRad / Trap::lengthScale;
#elif NO_OF_COMPONENT == 2;
    static const double lhyFactOuter1 =
        ScatteringLength::a11 * fact * Trap::mass0 / Component::BEC1.atom.mass;
    static const double lhyFactOuter2 =
        ScatteringLength::a22 * fact * Trap::mass0 / Component::BEC2.atom.mass;
    static const double lhyFact1 = Component::BEC1.atom.number * ScatteringLength::a11 *
                                   GlobalConst::BohrRad / Trap::lengthScale;
    static const double lhyFact2 = Component::BEC2.atom.number * ScatteringLength::a22 *
                                   GlobalConst::BohrRad / Trap::lengthScale;
#endif
#endif

#if DIPOLAR_BEC == 3
    double gDD11 = Dipolar::gDD11, gDD12 = Dipolar::gDD12, gDD21 = Dipolar::gDD21,
           gDD22 = Dipolar::gDD22;
    static Array<3, double> DipPsiA2, DipPsiB2;
    Dipolar::calcFFTwaveFunction(BEC1.Wavefunction, DipPsiA2);
    Dipolar::calcFFTwaveFunction(BEC2.Wavefunction, DipPsiB2);
#elif DIPOLAR_BEC == 1
    double gDD11 = Dipolar::gDD11;
    static Array<3, double> DipPsiA2;
    Dipolar::calcFFTwaveFunction(BEC1.Wavefunction, DipPsiA2);
#elif DIPOLAR_BEC == 2
    double gDD22 = Dipolar::gDD22;
    static Array<3, double> DipPsiB2;
    Dipolar::calcFFTwaveFunction(BEC2.Wavefunction, DipPsiB2);
#endif

#if defined(_OPENMP)
#pragma omp parallel for num_threads(NUMBER_OF_THREADS)
#endif
    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
#if NO_OF_COMPONENT == 1
                WF_double_t wf1 = BEC1.Wavefunction(i, j, k);
                double wf1P2    = std::norm(wf1);
                double tempA0   = (Vcn1(i, j, k) + g11 * wf1P2);
#elif NO_OF_COMPONENT == 2
                WF_double_t wf1 = BEC1.Wavefunction(i, j, k), wf2 = BEC2.Wavefunction(i, j, k);
                double wf1P2 = std::norm(wf1), wf2P2 = std::norm(wf2);
                double tempA0 = (Vcn1(i, j, k) + g11 * wf1P2 + g12 * wf2P2);
                double tempB0 = (Vcn2(i, j, k) + g21 * wf1P2 + g22 * wf2P2);
#endif

#if DIPOLAR_BEC == 3
                double dwf1p2 = DipPsiA2(i, j, k), dwf2p2 = DipPsiB2(i, j, k);
                tempA0 += (gDD11 * dwf1p2 + gDD12 * dwf2p2);
                tempB0 += (gDD21 * dwf1p2 + gDD22 * dwf2p2);
#elif DIPOLAR_BEC == 1
                double dwf1p2 = DipPsiA2(i, j, k);
                tempA0 += (gDD11 * dwf1p2);
#elif DIPOLAR_BEC == 2
                double dwf2p2 = DipPsiB2(i, j, k);
                tempB0 += (gDD22 * dwf2p2);
#endif

#if LHY_CORRECTION_DIPOLAR
#if DIPOLAR_BEC == 1
                tempA0 += Dipolar::LHY::gamma11 * pow(wf1P2, 1.5);
#elif DIPOLAR_BEC == 2
                tempB0 += Dipolar::LHY::gamma22 * pow(wf2P2, 1.5);
#endif
#endif

#if LHY_CORRECTION_NON_DIPOLAR
/***************************************************************************************************
This portions calculates byond mean-field terms based on LHY correction of binary
Bose-Bose mixture. Both species can have either same or different mass and arbitrary particle number
****************************************************************************************************/
#if NO_OF_COMPONENT == 1
                tempA0 += lhyFactOuter1 * pow(lhyFact1 * wf1P2, 1.5)
#elif NO_OF_COMPONENT == 2
                double tempFact = pow(lhyFact1 * wf1P2 + lhyFact2 * wf2P2, 1.5);
                tempA0 += lhyFactOuter1 * tempFact;
                tempB0 += lhyFactOuter2 * tempFact;
#endif
#endif

#if NO_OF_COMPONENT == 1
                                              BEC1.Wavefunction(i, j, k) =
                              wf1 * exp(-iFact * dt * tempA0);
#elif NO_OF_COMPONENT == 2
                BEC1.Wavefunction(i, j, k) = wf1 * exp(-iFact * dt * tempA0);
                BEC2.Wavefunction(i, j, k) = wf2 * exp(-iFact * dt * tempB0);
#endif
            }
        }
    }
}

/*************************************************************************************************
 *                                  Function:: spatialDerivative
 *************************************************************************************************/

void CrankNicolson::spatialDerivative(Condensate &BEC, CNCoefficient<GP_double_t> &coef) {
    const GP_double_t Ax = coef.A.x, A0xc = coef.C.x;
    const GP_double_t Ay = coef.A.y, A0yc = coef.C.y;
    const GP_double_t Az = coef.A.z, A0zc = coef.C.z;

    static WF_Array1D_t BetaX(NX - 1);
#if defined(_OPENMP)
#pragma omp parallel for num_threads(NUMBER_OF_THREADS) firstprivate(BetaX)
#endif
    for (size_t j = 0; j < NY; j++) {
        for (size_t k = 0; k < NZ; k++) {
            BetaX(NX - 2) = BEC.Wavefunction(NX - 2, j, k);

            for (size_t i = NX - 2; i >= 1; i--) {
                WF_double_t b =
                    A0xc * BEC.Wavefunction(i, j, k) -
                    Ax * (BEC.Wavefunction(i - 1, j, k) + BEC.Wavefunction(i + 1, j, k));
                BetaX(i - 1) = coef.Gamma.x(i) * (Ax * BetaX(i) - b);
            }

            BEC.Wavefunction(0, j, k) = 0.0;
            for (size_t i = 0; i < NX - 2; i++) {
                BEC.Wavefunction(i + 1, j, k) =
                    coef.Alpha.x(i) * BEC.Wavefunction(i, j, k) + BetaX(i);
            }

            BEC.Wavefunction(NX - 1, j, k) = 0.0;
        }
    }

    static WF_Array1D_t BetaY(NY - 1), BetaZ(NZ - 1);
#if defined(_OPENMP)
#pragma omp parallel for num_threads(NUMBER_OF_THREADS) firstprivate(BetaY, BetaZ)
#endif

    for (size_t i = 0; i < NX; i++) {
        for (size_t k = 0; k < NZ; k++) {
            BetaY(NY - 2) = BEC.Wavefunction(i, NY - 2, k);

            for (size_t j = NY - 2; j >= 1; j--) {
                WF_double_t b =
                    A0yc * BEC.Wavefunction(i, j, k) -
                    Ay * (BEC.Wavefunction(i, j - 1, k) + BEC.Wavefunction(i, j + 1, k));
                BetaY(j - 1) = coef.Gamma.y(j) * (Ay * BetaY(j) - b);
            }

            BEC.Wavefunction(i, 0, k) = 0.0;
            for (size_t j = 0; j < NY - 2; j++) {
                BEC.Wavefunction(i, j + 1, k) =
                    coef.Alpha.y(j) * BEC.Wavefunction(i, j, k) + BetaY(j);
            }
            BEC.Wavefunction(i, NY - 1, k) = 0.0;
        }
        //     }

        // #if defined(_OPENMP)
        // #pragma omp parallel for num_threads(NUMBER_OF_THREADS)  // collapse(2)
        // #endif
        //     for (size_t i = 0; i < NX; i++) {

        for (size_t j = 0; j < NY; j++) {
            BetaZ(NZ - 2) = BEC.Wavefunction(i, j, NZ - 2);

            for (size_t k = NZ - 2; k >= 1; k--) {
                WF_double_t b =
                    A0zc * BEC.Wavefunction(i, j, k) -
                    Az * (BEC.Wavefunction(i, j, k - 1) + BEC.Wavefunction(i, j, k + 1));
                BetaZ(k - 1) = coef.Gamma.z(k) * (Az * BetaZ(k) - b);
            }

            BEC.Wavefunction(i, j, 0) = 0.0;
            for (size_t k = 0; k < NZ - 2; k++) {
                BEC.Wavefunction(i, j, k + 1) =
                    coef.Alpha.z(k) * BEC.Wavefunction(i, j, k) + BetaZ(k);
            }
            BEC.Wavefunction(i, j, NZ - 1) = 0.0;
        }
    }
}

#if ROTATING_BEC
/* *************************************************************************************************
 *                                     FUNCTION::GENCOEFFICIENT
 *                                          for rotating BEC (about z-axis)
 *****************************************************************************************************/
void CrankNicolson::genCoefficient(Condensate &BEC, CNCoefficientRotating<GP_double_t> &coef, double control_par) {
    double m     = BEC.atom.mass;
    double mass0 = Trap::mass0;

    double dtdx2 = 0.5 * dt / (dx * dx) * (mass0 / m), dtdy2 = 0.5 * dt / (dy * dy) * (mass0 / m),
           dtdz2 = 0.5 * dt / (dz * dz) * (mass0 / m);

#if DISSIPATIVE_SYSTEM
#if REAL_TIME_PROPAGATION
    iFact = (Complex::ci + GP::Damping::gamma);
#elif IMAGINARY_TIME_PROPAGATION
    iFact = (1.0 - Complex::ci * GP::Damping::gamma);
#endif
#endif

    coef.A.x = -0.5 * iFact * dtdx2;
    coef.B.x = 1.0 + iFact * dtdx2;
    coef.C.x = 1.0 - iFact * dtdx2;

    coef.Ap.x.resize(NY);
    coef.Am.x.resize(NY);

    for (size_t j = 0; j < NY; j++) {
        coef.Am.x(j) = coef.A.x - Complex::ci * control_par * Rotating_BEC::Omega * Y(j) * (coef.A.x * dx);
        coef.Ap.x(j) = coef.A.x + Complex::ci * control_par * Rotating_BEC::Omega * Y(j) * (coef.A.x * dx);
    }

    coef.A.y = -0.5 * iFact * dtdy2;
    coef.B.y = 1.0 + iFact * dtdy2;
    coef.C.y = 1.0 - iFact * dtdy2;

    coef.Ap.y.resize(NX);
    coef.Am.y.resize(NX);

    for (size_t i = 0; i < NX; i++) {
        coef.Am.y(i) = coef.A.y + Complex::ci * control_par * Rotating_BEC::Omega * X(i) * (coef.A.y * dy);
        coef.Ap.y(i) = coef.A.y - Complex::ci * control_par * Rotating_BEC::Omega * X(i) * (coef.A.y * dy);
    }

    coef.A.z = -0.5 * iFact * dtdz2;
    coef.B.z = 1.0 + iFact * dtdz2;
    coef.C.z = 1.0 - iFact * dtdz2;

    const GP_double_t A0x = coef.B.x;
    const GP_double_t A0y = coef.B.y;
    const GP_double_t A0z = coef.B.z, Az = coef.A.z;

    coef.Gamma.x.resize(NX - 1, NY);
    coef.Alpha.x.resize(NX - 1, NY);

    coef.Gamma.y.resize(NX, NY - 1);
    coef.Alpha.y.resize(NX, NY - 1);

    coef.Gamma.z.resize(NZ - 1, 1);
    coef.Alpha.z.resize(NZ - 1, 1);

    for (size_t j = 0; j < NY; j++) {
        coef.Alpha.x(NX - 2, j) = 0.0;
        coef.Gamma.x(NX - 2, j) = -1.0 / A0x;
    }

    for (size_t i = 0; i < NX; i++) {
        coef.Alpha.y(i, NY - 2) = 0.0;
        coef.Gamma.y(i, NY - 2) = -1.0 / A0y;
    }

    coef.Alpha.z(NZ - 2, 0) = 0.0;
    coef.Gamma.z(NZ - 2, 0) = -1.0 / A0z;

    for (size_t i = NX - 2; i >= 1; i--) {
        for (size_t j = 0; j < NY; j++) {
            coef.Alpha.x(i - 1, j) = coef.Gamma.x(i, j) * coef.Am.x(j);
            coef.Gamma.x(i - 1, j) = -1.0 / (A0x + coef.Ap.x(j) * coef.Alpha.x(i - 1, j));
        }
    }

    for (size_t j = NY - 2; j >= 1; j--) {
        for (size_t i = 0; i < NX; i++) {
            coef.Alpha.y(i, j - 1) = coef.Gamma.y(i, j) * coef.Am.y(i);
            coef.Gamma.y(i, j - 1) = -1.0 / (A0y + coef.Ap.y(i) * coef.Alpha.y(i, j - 1));
        }
    }

    for (size_t k = NZ - 2; k >= 1; k--) {
        coef.Alpha.z(k - 1, 0) = coef.Gamma.z(k, 0) * Az;
        coef.Gamma.z(k - 1, 0) = -1.0 / (A0z + Az * coef.Alpha.z(k - 1, 0));
    }
}

/*************************************************************************************************
 *                                  Function:: spatialDerivative
 *                                      for rotating BEC
 *************************************************************************************************/

void CrankNicolson::spatialDerivative(Condensate &BEC, CNCoefficientRotating<GP_double_t> &coef) {
    const GP_double_t A0xc = coef.C.x;
    const GP_double_t A0yc = coef.C.y;
    const GP_double_t Az = coef.A.z, A0zc = coef.C.z;

    static WF_Array1D_t BetaX(NX - 1);
#if defined(_OPENMP)
#pragma omp parallel for num_threads(NUMBER_OF_THREADS) firstprivate(BetaX)
#endif
    for (size_t j = 0; j < NY; j++) {
        GP_double_t Amx = coef.Am.x(j);
        GP_double_t Apx = coef.Ap.x(j);
        for (size_t k = 0; k < NZ; k++) {
            BetaX(NX - 2) = BEC.Wavefunction(NX - 2, j, k);

            for (size_t i = NX - 2; i >= 1; i--) {
                WF_double_t b =
                    A0xc * BEC.Wavefunction(i, j, k) -
                    (Amx * BEC.Wavefunction(i - 1, j, k) + Apx * BEC.Wavefunction(i + 1, j, k));
                BetaX(i - 1) = coef.Gamma.x(i, j) * (Apx * BetaX(i) - b);
            }

            BEC.Wavefunction(0, j, k) = 0.0;
            for (size_t i = 0; i < NX - 2; i++) {
                BEC.Wavefunction(i + 1, j, k) =
                    coef.Alpha.x(i, j) * BEC.Wavefunction(i, j, k) + BetaX(i);
            }

            BEC.Wavefunction(NX - 1, j, k) = 0.0;
        }
    }

    static WF_Array1D_t BetaY(NY - 1), BetaZ(NZ - 1);
#if defined(_OPENMP)
#pragma omp parallel for num_threads(NUMBER_OF_THREADS) firstprivate(BetaY, BetaZ)
#endif

    for (size_t i = 0; i < NX; i++) {
        GP_double_t Amy = coef.Am.y(i);
        GP_double_t Apy = coef.Ap.y(i);
        for (size_t k = 0; k < NZ; k++) {
            BetaY(NY - 2) = BEC.Wavefunction(i, NY - 2, k);

            for (size_t j = NY - 2; j >= 1; j--) {
                WF_double_t b =
                    A0yc * BEC.Wavefunction(i, j, k) -
                    (Amy * BEC.Wavefunction(i, j - 1, k) + Apy * BEC.Wavefunction(i, j + 1, k));
                BetaY(j - 1) = coef.Gamma.y(i, j) * (Apy * BetaY(j) - b);
            }

            BEC.Wavefunction(i, 0, k) = 0.0;
            for (size_t j = 0; j < NY - 2; j++) {
                BEC.Wavefunction(i, j + 1, k) =
                    coef.Alpha.y(i, j) * BEC.Wavefunction(i, j, k) + BetaY(j);
            }
            BEC.Wavefunction(i, NY - 1, k) = 0.0;
        }
        //     }

        // #if defined(_OPENMP)
        // #pragma omp parallel for num_threads(NUMBER_OF_THREADS)  // collapse(2)
        // #endif
        //     for (size_t i = 0; i < NX; i++) {

        for (size_t j = 0; j < NY; j++) {
            BetaZ(NZ - 2) = BEC.Wavefunction(i, j, NZ - 2);

            for (size_t k = NZ - 2; k >= 1; k--) {
                WF_double_t b =
                    A0zc * BEC.Wavefunction(i, j, k) -
                    Az * (BEC.Wavefunction(i, j, k - 1) + BEC.Wavefunction(i, j, k + 1));
                BetaZ(k - 1) = coef.Gamma.z(k, 0) * (Az * BetaZ(k) - b);
            }

            BEC.Wavefunction(i, j, 0) = 0.0;
            for (size_t k = 0; k < NZ - 2; k++) {
                BEC.Wavefunction(i, j, k + 1) =
                    coef.Alpha.z(k, 0) * BEC.Wavefunction(i, j, k) + BetaZ(k);
            }
            BEC.Wavefunction(i, j, NZ - 1) = 0.0;
        }
    }
}
#endif
