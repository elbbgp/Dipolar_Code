#include "main.h"
#include <random>
#include <cmath>
#include <fstream>
#include <iomanip>

/*************************************************************************************************
 *                                     include the namespace
 *************************************************************************************************/
using namespace std;
//
using namespace Space;
using namespace Trap;
using namespace GP;
using namespace GlobalConst;
using namespace CrankNicolson;
//

/*************************************************************************************************
 *                                         Main function
 *************************************************************************************************/
// main function for two-component
int main() {
    ExecutionTime<> T1("Main");
    using namespace Component;
    ::initialize();
    ofstream dataFile1("info.data", ios::out);
    writeInitial(dataFile1);

#if GENERATE_GROUND_STATE
    generateGroundState();
#endif

#if NO_OF_COMPONENT == 1
    double rmsRadA;
    rmsValue(BEC1.Wavefunction, R2, rmsRadA);
    double normConst1;
    normalize(BEC1, normConst1);
    double mu1, energy, enk, env, enc, end, enlhy;
    double lf, rf;
    //calcMuEnergy(BEC1, mu1, energy);
    double psiA0Sq = norm(BEC1.Wavefunction(NX / 2, NY / 2, NZ / 2));

    writeInfo(dataFile1, "A", "Initial", normConst1, mu1, energy, psiA0Sq, rmsRadA, true);
    //
#elif NO_OF_COMPONENT == 2
    double rmsRadA, rmsRadB;
    rmsValue(BEC1.Wavefunction, R2, rmsRadA);
    rmsValue(BEC2.Wavefunction, R2, rmsRadB);

#if JOSEPHSON_JUNCTION
    double normConst;
    normalize(BEC1, BEC2, normConst);
#else
    double normConst1, normConst2;
    normalize(BEC1, normConst1);
    normalize(BEC2, normConst2);
#endif

    double mu1, mu2, energy;
    calcMuEnergy(BEC1, BEC2, mu1, mu2, energy);
    double psiA0Sq    = norm(BEC1.Wavefunction(NX / 2, NY / 2, NZ / 2));
    double psiB0Sq    = norm(BEC2.Wavefunction(NX / 2, NY / 2, NZ / 2));

#if JOSEPHSON_JUNCTION
    double normConst1 = normConst, normConst2 = normConst;
#endif
    writeInfo(dataFile1, "A", "Initial", normConst1, mu1, energy, psiA0Sq, rmsRadA, true);
    writeInfo(dataFile1, "B", " ", normConst2, mu2, energy, psiB0Sq, rmsRadB, false);
#endif

#if STUDY_BEC_DYNAMICS

   

//    std::random_device rd;
//    std::mt19937 mt(rd());
//    std::uniform_real_distribution<double> random_phase(0, 1); 

//    for (size_t i = 0; i < NX; i++) {
//          for (size_t j = 0; j < NY; j++) {
//                for (size_t k = 0; k < NZ; k++) {
//            
//                   BEC1.Wavefunction(i, j, k) = BEC1.Wavefunction(i,j,k)*(1.0 + 0.001 * random_phase(rd)); 
//               }
//           }
//        }



    int sysCommand = system("mkdir -p data");
    if (sysCommand == -1) {
        print("Faild to create directory");
    }


    ofstream fileen("./data/energyVariation.dat");
    ofstream fileTime("./data/timeVariation.dat");
    ofstream fileTime2D("./data/timeVariation2D.dat");
    ofstream fileTime3D("./data/timeVariation3D.dat");

    double timeNow              = timeInitial;
    const size_t maxTimeStep    = int((timeFinal - timeInitial) / dt);
    const size_t fileSavingStep1D = ceil(fileSavingTimeGap * maxTimeStep / (100));
    size_t fileCounter1D          = fileSavingStep1D;
    const size_t fileSavingStep = ceil(fileSavingTimeGap * maxTimeStep / (10));
    size_t fileCounter          = fileSavingStep;
    const size_t fileSavingStep3D = ceil(fileSavingTimeGap * maxTimeStep / (2));
    size_t fileCounter3D          = fileSavingStep3D;
  //  double vr_x, vr_y, vr_z;
    double rms_x, rms_y, rms_z, rms2_x, rms2_y, rms2_z;
   // double sca_temp=ScatteringLength::a11;
    //Array<3, double> V_temp = Potential::harmonic::V;
  //  double sca_final=ScatteringLength::af;  // ratio of the amplitude scattering length with respect to the background scattering length
    double jx, jy, jz;

    for (size_t cT = 0; cT <= maxTimeStep; cT++) {
        timeNow = timeInitial + cT * dt;
        //V.resize(NX, NY, NZ);
       //	V_temp.resize(NX, NY, NZ);
       // 	for (size_t i=0; i < NX; i++ ) {
       //	     for (size_t j = 0; j < NY; j++) {
      //		     for (size_t k = 0; k < NZ; k++) {
       //			     Potential::harmonic::V(i,j,k) = V_temp(i,j,k)+10.0*cos(1.5 * sqrt(X(i)*X(i) + Y(j)*Y(j)  ) / 0.2153  ) * sin(2.0*M_PI*Trap::mod_freq * timeNow*1e-03*timeTrapFrame);
      //		 }
     //	     }
     //	}
      //Potential::harmonic::T_Potential(timeNow*1e-03*timeTrapFrame);   //  calculate the time-dependent potential
      //  ScatteringLength::a11=sca_temp+(sca_final-sca_temp)*pow(sin(2.0*M_PI*Trap::mod_freq*timeNow*1e-03*timeTrapFrame),2);
      //  ScatteringLength::initialize();
        double get_time = timeNow*timeTrapFrame*1e-03;
	Potential::harmonic::calcPotential(get_time);	
        Trap::V1 = Potential::harmonic::V;
        CrankNicolson::Vcn1 = Trap::V1;  
        nonDerivative();
#if NO_OF_COMPONENT == 1
        spatialDerivative(BEC1, coFirstComp);
//        normalize(BEC1, normConst1);
#elif NO_OF_COMPONENT == 2
        spatialDerivative(BEC1, coFirstComp);
        spatialDerivative(BEC2, coSecComp);
#if JOSEPHSON_JUNCTION
        Josephson::josephsonCoupling(BEC1, BEC2, timeNow);
        normalize(BEC1, BEC2, normConst);
#else
        normalize(BEC1, normConst1);
        normalize(BEC2, normConst2);
#endif

#endif
// Routine to save 1D density files
#if NO_OF_COMPONENT == 1
if (fileCounter1D == fileSavingStep1D || (cT == maxTimeStep)) {
            static size_t fileIndex1D = getIndex1D;
            ofstream file1D("./data/dyna1D_" + to_string(fileIndex1D) + ".dat");
             Array<2, double> temp2D(NY, NZ);
         for (size_t i=0; i < NX; i++ ) {
            for (size_t j = 0; j < NY; j++) {
                for (size_t k = 0; k < NZ; k++) {
                      temp2D(j, k) = norm(BEC1.Wavefunction(i, j, k));
                               }
                          }
                      double vl1 = integrationSimp(temp2D, Y, Z);
                      file1D << setw(16) << X(i) << setw(16) << sqrt(vl1) << setw(16) << arg(BEC1.Wavefunction(i, NY/2, NZ/2)) << "\n";
                 }
                  
            file1D.close();

  
           calcMuEnergy(BEC1, mu1, energy, enk, env, enc, end, enlhy);
           PopImb(BEC1.Wavefunction, lf, rf);
           Current(BEC1.Wavefunction, jx, jy, jz);
           rmsX(BEC1.Wavefunction, rms_x);
           rmsY(BEC1.Wavefunction, rms_y);
           rmsZ(BEC1.Wavefunction, rms_z);
           rms2X(BEC1.Wavefunction, rms2_x);
           rms2Y(BEC1.Wavefunction, rms2_y);
           rms2Z(BEC1.Wavefunction, rms2_z);

        fileTime << left << setw(10) << fileIndex1D << setw(10) << cT << setw(16) << timeNow
           << setw(16) << timeNow * timeTrapFrame << setw(16) << rms_x << setw(16) << rms_y << setw(16) << rms_z <<  setw(16) << rms2_x << setw(16) << rms2_y << setw(16) << rms2_z << setw(16) << lf << setw(16) << ScatteringLength::a11 << setw(16) << endl;
    
        fileen << left << setw(10) << fileIndex1D << setw(10) << cT << setw(16) << timeNow * timeTrapFrame << setw(16) << energy << setw(16) << enk << setw(16) << env << setw(16) << enc << setw(16) << end << setw(16) << enlhy << setw(16) << jx << setw(16) << jy << setw(16) << jz << endl;

            fileCounter1D = 0;
            fileIndex1D++;
      
 }

#endif


// Routine to Save the 2D data files

        if (fileCounter == fileSavingStep || (cT == maxTimeStep)) {
            static size_t fileIndex = getIndex2D;
            ofstream file00("./data/dyna_" + to_string(fileIndex) + ".dat");
             Array<1, double> temp1(NZ);
         for (size_t j=0; j < NY; j++ ) {
            for (size_t i = 0; i < NX; i++) {
                for (size_t k = 0; k < NZ; k++) { 
                                   
#if NO_OF_COMPONENT == 1
                        //WF_double_t wf1 = BEC1.Wavefunction(i, j, k);
                        temp1(k) = norm(BEC1.Wavefunction(i, j, k));
                        //file00 << left << setw(16) << x << setw(16) << y << setw(16) << z
                        //       << setw(16) << norm(wf1) << setw(16) << arg(wf1) << "\n";
#elif NO_OF_COMPONENT == 2
                        WF_double_t wf1 = BEC1.Wavefunction(i, j, k),
                                    wf2 = BEC2.Wavefunction(i, j, k);
                        file00 << left << setw(16) << x << setw(16) << y << setw(16) << z
                               << setw(16)                                       //
                               << norm(wf1) << setw(16) << arg(wf1) << setw(16)  //
                               << norm(wf2) << setw(16) << arg(wf2) << "\n";
#endif
                    }
                        double vl1 = integrationSimp(temp1, Z);
                        file00 << setw(16) << X(i) << setw(16) << Y(j) << setw(16) << sqrt(vl1) << setw(16) << arg(BEC1.Wavefunction(i, j, NZ/2)) << "\n";
                }
                file00 << "\n";
            }

            file00.close();
  
           //rmsX(BEC1.Wavefunction, rms_x);
           //rmsY(BEC1.Wavefunction, rms_y);
           //rmsZ(BEC1.Wavefunction, rms_z);


         //   IntVorticity(BEC1.Wavefunction, vr_x, vr_y, vr_z);

           fileTime2D << left << setw(10) << fileIndex << setw(10) << cT << setw(16) << timeNow
                   << setw(16) << timeNow * timeTrapFrame << setw(16) << ScatteringLength::a11  <<  endl;

            fileCounter = 0;
            fileIndex++;
        } // 2D File saving ends here

// Here is the routine to Save the 3D density files  

        if (fileCounter3D == fileSavingStep3D || (cT == maxTimeStep)) {
            static size_t fileIndex3D = getIndex3D;
            ofstream file11("./data/dyna3D_" + to_string(fileIndex3D) + ".dat");

            for (size_t i = 0; i < NX; i++) {
                for (size_t j = 0; j < NY; j++) {
                    for (size_t k = 0; k < NZ; k++) {
                        double x = X(i), y = Y(j), z = Z(k);
#if NO_OF_COMPONENT == 1
                        WF_double_t wf1 = BEC1.Wavefunction(i, j, k);
                        file11 << left << setw(16) << x << setw(16) << y << setw(16) << z
                               << setw(16) << abs(wf1) << setw(16) << arg(wf1) << "\n";
#elif NO_OF_COMPONENT == 2
                        WF_double_t wf1 = BEC1.Wavefunction(i, j, k),
                                    wf2 = BEC2.Wavefunction(i, j, k);
                        file00 << left << setw(16) << x << setw(16) << y << setw(16) << z
                               << setw(16)                                       //
                               << norm(wf1) << setw(16) << arg(wf1) << setw(16)  //
                               << norm(wf2) << setw(16) << arg(wf2) << "\n";
#endif
                    }
                    file11 << "\n";
                }
                file11 << "\n";
            }

            file11.close();
          

            fileTime3D << left << setw(10) << fileIndex3D << setw(10) << cT << setw(16) << timeNow
                     << setw(16) << timeNow * timeTrapFrame << setw(16) << ScatteringLength::a11 << endl;

            fileCounter3D = 0;
            fileIndex3D++;
        }


//
       
        fileCounter1D++;
        fileCounter++;
        fileCounter3D++;
    }

    fileTime.close();
    fileTime3D.close();
#endif

    dataFile1 << "\n\nTime taken :: " << T1.duration() << endl;
    dataFile1 << T1.timeAndDate() << endl;
    dataFile1.close();

    return (EXIT_SUCCESS);
}

/*************************************************************************************************
 *                                          End of file
 *************************************************************************************************/
