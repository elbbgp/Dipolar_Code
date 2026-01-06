#include <fstream>
#include <iomanip>

#include "main.h"

using namespace GlobalConst;
using namespace Space;

/*************************************************************************************************
 *                                Function:: generateGroundState
 *************************************************************************************************/
#if GENERATE_GROUND_STATE
using std::abs;
using std::arg;
using std::left;
using std::setw;

void generateGroundState() {
    ExecutionTime<> T1("Ground state");
    using namespace Component;
    using namespace CrankNicolson;

/***************************************************************************************************
                                             For One component
****************************************************************************************************/
#if NO_OF_COMPONENT == 1
    double normConst1;

#if CONVERGENCE_CONDITION
    std::string text1;
    std::ofstream dataCon("convergence.dat");
    WF_Array3D_t prevWF1 = BEC1.Wavefunction;
#endif

 for (size_t i = 0; i < NX; i++) {
      for (size_t j =0; j < NY; j++) {
         for (size_t k=0; k < NZ; k++) {
          BEC1.Wavefunction(i, j, k) = 0.1* BEC1.Wavefunction(i, j, k);
         }
     }
  }


    for (size_t iter = 0; iter < GP::nGround; iter++) {
         double c_par = 1.0; //iter/ GP::nGround;
        nonDerivative();

// Added by Koushik Mukherjee for the angular momentum conservation
   //  Array<3, double> angDen(NX,NY,NZ);

   //  for (size_t k = 0; k < NZ; k++) {
   //   Array<2, dComplex> WF(NX, NY), WFdX(NX, NY), WFdY(NX, NY);
     
   //     for (size_t i = 0; i < NX; i++) {
   //         for (size_t j = 0; j < NY; j++) {
   //             WF(i, j) = BEC1.Wavefunction(i, j, k);
   //         }
   //      }
   //
   //     derivativeFirstX(WF, X, Y, WFdX);
   //     derivativeFirstY(WF, X, Y, WFdY);
   //
   //     for (size_t i = 0; i < NX; i++) {
   //         for (size_t j = 0; j < NY; j++) {
   //             dComplex wf = WF(i,j);
   //             dComplex temp =
   //                 dComplex(0, -1) * (conj(wf) * (X(i) * WFdY(i, j) - Y(j) * WFdX(i, j)));
   //             angDen(i, j, k) = temp.real();
   //         }
   //     }
   // }

  // double  lz = integrationSimp(angDen, X, Y, Z);
  // double c_par = 1.0/(lz  + 1.0e-10);
/// ***************************************************

        genCoefficient(BEC1, coFirstComp, c_par);
        spatialDerivative(BEC1, coFirstComp);
// This part is for Vortex
// for (size_t k = 0; k < NZ; k++) {
//        for (size_t j = 0; j < NY; j++) {
 //           for (size_t i = 0; i < NX; i++) {
                //for (size_t k = 0; k < NZ; k++) {
//                   if ( i < NX/2 ) {
                     // dComplex phase  = dComplex(0.0, 0.0);
//                     BEC1.Wavefunction(i, j, k) = abs(BEC1.Wavefunction(i, j, k)) * exp( dComplex(0, 1) * M_PI);
//                    }
//                   else 
//                    {
//                     BEC1.Wavefunction(i, j, k) = abs(BEC1.Wavefunction(i, j, k)) * exp(0.0);
//                    }
//                    //BEC1.Wavefunction(i, j, k) = abs(BEC1.Wavefunction(i, j, k)) * exp( dComplex(0, 1) * M_PI);
//                }
//           }
//        }



        normalize(BEC1, normConst1);

#if CONVERGENCE_CONDITION
        double maxDeltaWF1 = 0;
        for (size_t i = 0; i < NX; i++) {
            for (size_t j = 0; j < NY; j++) {
                for (size_t k = 0; k < NZ; k++) {
                    double temp1 = abs(BEC1.Wavefunction(i, j, k) - prevWF1(i, j, k));
                    if (temp1 > maxDeltaWF1) maxDeltaWF1 = temp1;
                }
            }
        }

     
      if ((maxDeltaWF1 / GP::dt) <= 1e-4) {
            text1 = "Ground state wavefunction converges after iteration " + std::to_string(iter) +
                    "\n";
            break;
        } else {
            prevWF1 = BEC1.Wavefunction;
            dataCon << iter << "\t" << (maxDeltaWF1 / GP::dt) << "\t" << "\n";
        }
#endif






#if MULTIPLE_VORTEX

#if VORTEX_IN_BEC1
        imprintVortex(BEC1, Vortices::vortexList_A);
#endif

#else

#if VORTEX_IN_BEC1
        imprintVortex(BEC1, Vortices::vortex_A);
#endif

#endif
    }

#if CONVERGENCE_CONDITION
    dataCon.close();
#endif

    normalize(BEC1, normConst1);

    double rmsRadA;
    double mu1, energy;

    rmsValue(BEC1.Wavefunction, R2, rmsRadA);

    calcMuEnergy(BEC1, mu1, energy);

    double psiA0Sq = std::norm(BEC1.Wavefunction(NX / 2, NY / 2, NZ / 2));

    std::ofstream dataFile0("info_Ground.dat");
    writeInitial(dataFile0);
    writeInfo(dataFile0, "A", "Ground state", normConst1, mu1, energy, psiA0Sq, rmsRadA, true);

    std::ofstream dataFile("groundState.data");

    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                dataFile << left << setw(16) << X(i) << setw(16) << Y(j) << setw(16) << Z(k)
                         << setw(16) << abs(BEC1.Wavefunction(i, j, k)) << setw(16)
                         << arg(BEC1.Wavefunction(i, j, k)) << "\n";
            }
            dataFile << "\n";
        }
        dataFile << "\n";
    }
    dataFile << "\n";

    dataFile.close();

    dataFile0 << "\n\nTime taken :: " << T1.duration() << "\n";
    dataFile0 << T1.timeAndDate() << "\n";
    dataFile0.close();

/***************************************************************************************************
                                             For two component
****************************************************************************************************/
#elif NO_OF_COMPONENT == 2

    double normConst1, normConst2;

#if CONVERGENCE_CONDITION
    std::string text1;
    std::ofstream dataCon("convergence.dat");
    WF_Array3D_t prevWF1 = BEC1.Wavefunction;
    WF_Array3D_t prevWF2 = BEC2.Wavefunction;
#endif

    for (size_t iter = 0; iter < GP::nGround; iter++) {
        nonDerivative();

        spatialDerivative(BEC1, coFirstComp);
        spatialDerivative(BEC2, coSecComp);

        normalize(BEC1, normConst1);
        normalize(BEC2, normConst2);

#if CONVERGENCE_CONDITION
        double maxDeltaWF1 = 0, maxDeltaWF2 = 0;

        for (size_t i = 0; i < NX; i++) {
            for (size_t j = 0; j < NY; j++) {
                for (size_t k = 0; k < NZ; k++) {
                    double temp1 = abs(BEC1.Wavefunction(i, j, k) - prevWF1(i, j, k));
                    double temp2 = abs(BEC2.Wavefunction(i, j, k) - prevWF2(i, j, k));
                    if (temp1 > maxDeltaWF1) maxDeltaWF1 = temp1;
                    if (temp2 > maxDeltaWF2) maxDeltaWF2 = temp2;
                }
            }
        }

        if ((maxDeltaWF1 / GP::dt) <= 1e-8 && (maxDeltaWF2 / GP::dt) <= 1e-8) {
            text1 = "Ground state wavefunction converges after iteration " + std::to_string(iter) +
                    "\n";
            break;
        } else {
            prevWF1 = BEC1.Wavefunction;
            prevWF2 = BEC2.Wavefunction;
            dataCon << iter << "\t" << (maxDeltaWF1 / GP::dt) << "\t" << (maxDeltaWF2 / GP::dt)
                    << "\n";
        }
#endif

#if MULTIPLE_VORTEX

#if VORTEX_IN_BEC1
        imprintVortex(BEC1, Vortices::vortexList_A);
#endif
#if VORTEX_IN_BEC2
        imprintVortex(BEC2, Vortices::vortexList_B);
#endif

#else

#if VORTEX_IN_BEC1
        imprintVortex(BEC1, Vortices::vortex_A);
#endif
#if VORTEX_IN_BEC1
        imprintVortex(BEC2, Vortices::vortex_B);
#endif

#endif
    }

#if CONVERGENCE_CONDITION
    dataCon.close();
#endif

    normalize(BEC1, normConst1);
    normalize(BEC2, normConst2);

    double rmsRadA, rmsRadB;
    double mu1, mu2, energy;

    rmsValue(BEC1.Wavefunction, R2, rmsRadA);
    rmsValue(BEC2.Wavefunction, R2, rmsRadB);

    calcMuEnergy(BEC1, BEC2, mu1, mu2, energy);

    double psiA0Sq = std::norm(BEC1.Wavefunction(NX / 2, NY / 2, NZ / 2)),
           psiB0Sq = std::norm(BEC2.Wavefunction(NX / 2, NY / 2, NZ / 2));

    std::ofstream dataFile0("info_Ground.dat");
    writeInitial(dataFile0);

    writeInfo(dataFile0, "A", "Ground state", normConst1, mu1, energy, psiA0Sq, rmsRadA, true);
    writeInfo(dataFile0, "B", " ", normConst2, mu2, energy, psiB0Sq, rmsRadB, false);

    std::ofstream dataFile("groundState.data");

    for (size_t i = 0; i < NX; i++) {
        for (size_t j = 0; j < NY; j++) {
            for (size_t k = 0; k < NZ; k++) {
                dataFile << left << setw(16) << X(i) << setw(16) << Y(j) << setw(16) << Z(k)
                         << setw(16) << abs(BEC1.Wavefunction(i, j, k)) << setw(16)
                         << arg(BEC1.Wavefunction(i, j, k)) << setw(16)  //
                         << abs(BEC2.Wavefunction(i, j, k)) << setw(16)
                         << arg(BEC2.Wavefunction(i, j, k)) << "\n";
            }
            dataFile << "\n";
        }
        dataFile << "\n";
    }
    dataFile << "\n";

    dataFile.close();

    dataFile0 << "\n\nTime taken :: " << T1.duration() << "\n";
    dataFile0 << T1.timeAndDate() << "\n";
    dataFile0.close();
#endif
}

#endif
