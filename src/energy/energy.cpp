#include "energy.h"
using Complex::ci;
using GlobalConst::PI;
using namespace Space;
using Trap::V1;
using Trap::V2;

#define square(a) ((a) * (a))

#if NO_OF_COMPONENT == 1
void calcMuEnergy(Condensate &BEC1, double &mu1, double &en, double &enk, double &env, double &enc, double &end, double &enlhy) {
    double g11 = ScatteringLength::g11;
    size_t NX = Space::NX, NY = Space::NY;

#if DIPOLAR_BEC == 1
    double gDD11 = Dipolar::gDD11;
    Array<3, double> DipPsiA2;
    Dipolar::calcFFTwaveFunction(BEC1.Wavefunction, DipPsiA2);
#endif

    Array<3, double> absPsiA;
    BEC1.Wavefunction.abs(absPsiA);

    Array<3, double> TempK(NX, NY, NZ);
    Array<3, double> TempV(NX, NY, NZ);
    Array<3, double> TempC(NX, NY, NZ);
    Array<3, double> TempD(NX, NY, NZ);
    Array<3, double> TempLHY(NX, NY, NZ);


    Array<3, double> dPsiX, dPsiY, dPsiZ, dPsiA2;

    derivativeFirstX(absPsiA, X, Y, Z, dPsiX);
    derivativeFirstY(absPsiA, X, Y, Z, dPsiY);
    derivativeFirstZ(absPsiA, X, Y, Z, dPsiZ);
    dPsiX ^= 2;
    dPsiY ^= 2;
    dPsiZ ^= 2;
    addition(dPsiX, dPsiY, dPsiA2);
    dPsiA2 += dPsiZ;

    size_t lx = NX - 1, ly = NY - 1, lz = NZ - 1;
    Array<3, double> tempMu1(NX, NY, NZ), tempEn(NX, NY, NZ);
    for (size_t i = 0; i < NX; i++) {
        dPsiA2(i, 0, 0) = 0.0, dPsiA2(i, ly, lz) = 0.0;  // boundary condition
        for (size_t j = 0; j < NY; j++) {
            dPsiA2(0, j, 0) = 0.0, dPsiA2(lx, j, lz) = 0.0;  // boundary condition
            for (size_t k = 0; k < NZ; k++) {
                dPsiA2(0, 0, k) = 0.0, dPsiA2(lx, ly, k) = 0.0;  // boundary condition

                double wf1p2 = std::norm(BEC1.Wavefunction(i, j, k));

                double poten1 = V1(i, j, k);

                tempMu1(i, j, k) = 0.5 * dPsiA2(i, j, k) + (poten1 + g11 * wf1p2) * wf1p2;

                TempK(i,j,k) = 0.5 * dPsiA2(i,j,k);
                TempV(i,j,k) = poten1 * wf1p2;
                TempC(i,j,k) = 0.5 * g11 * wf1p2 * wf1p2;
    


                double tempE1 = 0.5 * dPsiA2(i, j, k) + (poten1 + 0.5 * g11 * wf1p2) * wf1p2;

#if DIPOLAR_BEC == 1
                double dwf1p2 = DipPsiA2(i, j, k);
                tempMu1(i, j, k) += (gDD11 * dwf1p2) * wf1p2;
                tempE1 += 0.5 * (gDD11 * dwf1p2) * wf1p2;
                TempD(i, j, k) = 0.5 * (gDD11 * dwf1p2) * wf1p2;
#if LHY_CORRECTION_DIPOLAR
                tempMu1(i, j, k) += (2.0 / 5) * Dipolar::LHY::gamma11 * wf1p2 * wf1p2 * sqrt(wf1p2);
                tempE1 += (2.0 / 5) * Dipolar::LHY::gamma11 * wf1p2 * wf1p2 * sqrt(wf1p2);
                TempLHY(i, j, k) = (2.0 / 5) * Dipolar::LHY::gamma11 * wf1p2 * wf1p2 * sqrt(wf1p2);
#endif
#endif
                tempEn(i, j, k) = tempE1;
            }
        }
    }

    en  = integrationSimp(tempEn, X, Y, Z);
    mu1 = integrationSimp(tempMu1, X, Y, Z);
    enk = integrationSimp(TempK, X, Y, Z);
    env = integrationSimp(TempV, X, Y, Z);
    enc = integrationSimp(TempC, X, Y, Z);
    end = integrationSimp(TempD, X, Y, Z);
    enlhy = integrationSimp(TempLHY, X, Y, Z);
}
#endif

#if NO_OF_COMPONENT == 2
void calcMuEnergy(Condensate &BEC1, Condensate &BEC2, double &mu1, double &mu2, double &en) {
    using namespace ScatteringLength;
    const double mass0 = Trap::mass0;
    size_t NX = Space::NX, NY = Space::NY;
    double m1 = BEC1.atom.mass, m2 = BEC2.atom.mass;

#if DIPOLAR_BEC == 3
    double gDD11 = Dipolar::gDD11, gDD12 = Dipolar::gDD12, gDD21 = Dipolar::gDD21,
           gDD22 = Dipolar::gDD22;
    Array<3, double> DipPsiA2, DipPsiB2;
    Dipolar::calcFFTwaveFunction(BEC1.Wavefunction, DipPsiA2);
    Dipolar::calcFFTwaveFunction(BEC2.Wavefunction, DipPsiB2);
#elif DIPOLAR_BEC == 1
    double gDD11 = Dipolar::gDD11;
    Array<3, double> DipPsiA2;
    Dipolar::calcFFTwaveFunction(BEC1.Wavefunction, DipPsiA2);
#elif DIPOLAR_BEC == 2
    double gDD22 = Dipolar::gDD22;
    Array<3, double> DipPsiB2;
    Dipolar::calcFFTwaveFunction(BEC2.Wavefunction, DipPsiB2);
#endif

    Array<3, double> absPsiA, absPsiB;
    BEC1.Wavefunction.abs(absPsiA);
    BEC2.Wavefunction.abs(absPsiB);

    Array<3, double> dPsiX, dPsiY, dPsiZ, dPsiA2, dPsiB2;

    derivativeFirstX(absPsiA, X, Y, Z, dPsiX);
    derivativeFirstY(absPsiA, X, Y, Z, dPsiY);
    derivativeFirstZ(absPsiA, X, Y, Z, dPsiZ);
    dPsiX ^= 2;
    dPsiY ^= 2;
    dPsiZ ^= 2;
    addition(dPsiX, dPsiY, dPsiA2);
    dPsiA2 += dPsiZ;

    derivativeFirstX(absPsiB, X, Y, Z, dPsiX);
    derivativeFirstY(absPsiB, X, Y, Z, dPsiY);
    derivativeFirstZ(absPsiB, X, Y, Z, dPsiZ);
    dPsiX ^= 2;
    dPsiY ^= 2;
    dPsiZ ^= 2;
    addition(dPsiX, dPsiY, dPsiB2);
    dPsiB2 += dPsiZ;

    size_t lx = NX - 1, ly = NY - 1, lz = NZ - 1;
    Array<3, double> tempMu1(NX, NY, NZ), tempMu2(NX, NY, NZ), tempEn(NX, NY, NZ);
    for (size_t i = 0; i < NX; i++) {
        dPsiA2(i, 0, 0) = 0.0, dPsiA2(i, ly, lz) = 0.0;  // boundary condition
        dPsiB2(i, 0, 0) = 0.0, dPsiB2(i, ly, lz) = 0.0;  // boundary condition
        for (size_t j = 0; j < NY; j++) {
            dPsiA2(0, j, 0) = 0.0, dPsiA2(lx, j, lz) = 0.0;  // boundary condition
            dPsiB2(0, j, 0) = 0.0, dPsiB2(lx, j, lz) = 0.0;  // boundary condition
            for (size_t k = 0; k < NZ; k++) {
                dPsiA2(0, 0, k) = 0.0, dPsiA2(lx, ly, k) = 0.0;  // boundary condition
                dPsiB2(0, 0, k) = 0.0, dPsiB2(lx, ly, k) = 0.0;  // boundary condition

                double wf1p2 = std::norm(BEC1.Wavefunction(i, j, k)),
                       wf2p2 = std::norm(BEC2.Wavefunction(i, j, k));

                double poten1 = V1(i, j, k), poten2 = V2(i, j, k);

                tempMu1(i, j, k) = 0.5 * (mass0 / m1) * dPsiA2(i, j, k) +
                                   (poten1 + g11 * wf1p2 + g12 * wf2p2) * wf1p2;
                tempMu2(i, j, k) = 0.5 * (mass0 / m2) * dPsiB2(i, j, k) +
                                   (poten2 + g22 * wf2p2 + g21 * wf1p2) * wf2p2;

                double tempE1 = 0.5 * (mass0 / m1) * dPsiA2(i, j, k) +
                                (poten1 + 0.5 * (g11 * wf1p2 + g12 * wf2p2)) * wf1p2;
                double tempE2 = 0.5 * (mass0 / m2) * dPsiB2(i, j, k) +
                                (poten2 + 0.5 * (g22 * wf2p2 + g21 * wf1p2)) * wf2p2;

#if DIPOLAR_BEC == 3
                double dwf1p2 = DipPsiA2(i, j, k), dwf2p2 = DipPsiB2(i, j, k);
                tempMu1(i, j, k) += (gDD11 * dwf1p2 + gDD12 * dwf2p2) * wf1p2;
                tempMu2(i, j, k) += (gDD21 * dwf1p2 + gDD22 * dwf2p2) * wf2p2;

                tempE1 += 0.5 * (gDD11 * dwf1p2 + gDD12 * dwf2p2) * wf1p2;
                tempE2 += 0.5 * (gDD21 * dwf1p2 + gDD22 * dwf2p2) * wf2p2;

#elif DIPOLAR_BEC == 1
                double dwf1p2 = DipPsiA2(i, j, k);
                tempMu1(i, j, k) += (gDD11 * dwf1p2) * wf1p2;
                tempE1 += 0.5 * (gDD11 * dwf1p2) * wf1p2;
#if LHY_CORRECTION_DIPOLAR
                tempMu1(i, j, k) += (2.0 / 5) * Dipolar::LHY::gamma11 * wf1p2 * wf1p2;
                tempE1 += (2.0 / 5) * Dipolar::LHY::gamma11 * wf1p2 * wf1p2;
#endif
#elif DIPOLAR_BEC == 2
                double dwf2p2 = DipPsiB2(i, j, k);
                tempMu2(i, j, k) += (gDD22 * dwf2p2) * wf2p2;
                tempE2 += 0.5 * (gDD22 * dwf2p2) * wf2p2;
#if LHY_CORRECTION_DIPOLAR
                tempMu2(i, j, k) += (2.0 / 5) * Dipolar::LHY::gamma22 * wf2p2 * wf2p2;
                tempE2 += (2.0 / 5) * Dipolar::LHY::gamma22 * wf2p2 * wf2p2;
#endif
#endif
                tempEn(i, j, k) = tempE1 + tempE2;
            }
        }
    }

    en  = integrationSimp(tempEn, X, Y, Z);
    mu1 = integrationSimp(tempMu1, X, Y, Z);
    mu2 = integrationSimp(tempMu2, X, Y, Z);
}
#endif
// #if !GENERATE_GROUND_STATE
// #include "fft.h"

// // void calcComInComEnergy(Condensate &BEC, Array<2, double> &comEneSpec,
// //                         Array<2, double> &inComEneSpec, double &comEne, double &inComEne,
// //                         double &sfEne, double &inComDiv, double &comCurl)
// void calcFluidEnergy(Condensate &BEC, double &comEne, double &inComEne, double &sfEne) {
//     Array<2, double> comEneSpec(NX, NY);
//     Array<2, double> inComEneSpec(NX, NY);

//     WF_Array2D_t psi = BEC.Wavefunction;
//     WF_Array2D_t conPsi = psi.conjugate();

//     WF_Array2D_t dPsiX, dPsiY, dConPsiX, dConPsiY;
//     derivativeFirstX(psi, X, Y, dPsiX);
//     derivativeFirstY(psi, X, Y, dPsiY);
//     derivativeFirstX(conPsi, X, Y, dConPsiX);
//     derivativeFirstY(conPsi, X, Y, dConPsiY);

//     Array<2, double> absPsi;
//     psi.abs(absPsi);

//     Array<2, double> eneSpecX(NX, NY), eneSpecY(NX, NY);

//     for (size_t i = 0; i < NX; i++) {
//         for (size_t j = 0; j < NY; j++) {
//             double temp0 = absPsi(i, j);
//             dComplex temp1 = (psi(i, j) * dConPsiX(i, j) - conPsi(i, j) * dPsiX(i, j));
//             eneSpecX(i, j) = (temp0 != 0) ? real(0.5 * ci * temp1) / temp0 : 0.0;
//             // eneSpecX(i,j) = real(0.5 * ci * temp1);
//             dComplex temp2 = (psi(i, j) * dConPsiY(i, j) - conPsi(i, j) * dPsiY(i, j));
//             eneSpecY(i, j) = (temp0 != 0) ? real(0.5 * ci * temp2) / temp0 : 0.0;
//             // eneSpecY(i,j) = real(0.5 * ci * temp2);
//         }
//     }

//     Array<2, double> divEenSpecX, divEenSpecY, divEenSpec;
//     derivativeFirstX(eneSpecX, X, Y, divEenSpecX);
//     derivativeFirstY(eneSpecY, X, Y, divEenSpecY);

//     addition(divEenSpecX, divEenSpecY, divEenSpec);

//     Array<2, double> PHI;
//     divEenSpec *= (-1.0);
//     solvePoisson(PHI, divEenSpec, dx, dy, Periodic);

//     Array<2, double> comEneSpecX(NX, NY), comEneSpecY(NX, NY);
//     derivativeFirstX(PHI, X, Y, comEneSpecX);
//     derivativeFirstY(PHI, X, Y, comEneSpecY);

//     Array<2, double> inComEneSpecX(NX, NY), inComEneSpecY(NX, NY), absEneSpec(NX, NY);

//     for (size_t i = 0; i < NX; i++) {
//         for (size_t j = 0; j < NY; j++) {
//             inComEneSpecX(i, j) = eneSpecX(i, j) - comEneSpecX(i, j);
//             inComEneSpecY(i, j) = eneSpecY(i, j) - comEneSpecY(i, j);
//             absEneSpec(i, j) = square(eneSpecX(i, j)) + square(eneSpecY(i, j));
//             comEneSpec(i, j) = square(comEneSpecX(i, j)) + square(comEneSpecY(i, j));
//             inComEneSpec(i, j) = square(inComEneSpecX(i, j)) + square(inComEneSpecY(i, j));
//         }
//     }

//     comEne = 0.5 * integrationSimp(comEneSpec, X, Y);
//     inComEne = 0.5 * integrationSimp(inComEneSpec, X, Y);
//     sfEne = 0.5 * integrationSimp(absEneSpec, X, Y);

//     // Array<2, double> dComESxy, dComESyx;
//     // derivativeFirstY(comEneSpecX, X, Y, dComESxy);
//     // derivativeFirstX(comEneSpecY, X, Y, dComESyx);

//     // comCurl = 0;
//     // for (size_t i = 0; i < NX; i++) {
//     //     for (size_t j = 0; j < NY; j++) {
//     //         comCurl += (dComESxy(i, j) - dComESyx(i, j));
//     //     }
//     // }

//     // Array<2, double> dInComESxx, dInComESyy;
//     // derivativeFirstX(inComEneSpecX, X, Y, dInComESxx);
//     // derivativeFirstY(inComEneSpecY, X, Y, dInComESyy);

//     // inComDiv = 0;
//     // for (size_t i = 0; i < NX; i++) {
//     //     for (size_t j = 0; j < NY; j++) {
//     //         inComDiv += (dInComESxx(i, j) + dInComESyy(i, j));
//     //     }
//     // }
// }

// #endif
