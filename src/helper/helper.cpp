#include "helper.h"

#include "fft.h"
using namespace Space;

using std::conj;

void normalize(Condensate& BEC1, double& normConst) {
    Array<3, double> A;
    BEC1.Wavefunction.absSquare(A);
    normConst = sqrt(integrationSimp(A, X, Y, Z));
#if CHECK_IS_NORM_NON_ZERO
    if (normConst != 0) {
        BEC1.Wavefunction *= (1 / normConst);
    } else {
#if EXIT_ON_ZERO_NORM_CONSTANT
        RUNTIME::LOG_FILE.out << "Error:: normalize :: Normalization constant is zero.\n";
        exit(EXIT_FAILURE);
#endif
    }

#else
    BEC1.Wavefunction *= (1 / normConst);
#endif
}

void normalize(Condensate& BEC1, Condensate& BEC2, double& normConst) {
    Array<3, double> A, B;
    BEC1.Wavefunction.absSquare(A);
    BEC2.Wavefunction.absSquare(B);
    normConst = sqrt(integrationSimp(A, X, Y, Z) + integrationSimp(B, X, Y, Z));
#if CHECK_IS_NORM_NON_ZERO
    if (normConst != 0) {
        BEC1.Wavefunction *= (1 / normConst);
        BEC2.Wavefunction *= (1 / normConst);
    } else {
#if EXIT_ON_ZERO_NORM_CONSTANT
        RUNTIME::LOG_FILE.out << "Error:: normalize :: Normalization constant is zero.\n";
        exit(EXIT_FAILURE);
#endif
    }

#else
    BEC1.Wavefunction *= (1 / normConst);
    BEC2.Wavefunction *= (1 / normConst);
#endif
}

void number(Condensate& BEC1, Condensate& BEC2) {
    Array<3, double> B;
    BEC1.Wavefunction.absSquare(B);
    size_t totalNumer = BEC1.atom.number + BEC2.atom.number;
    BEC1.atom.number  = round(integrationSimp(B, X, Y, Z) * totalNumer);
    BEC2.atom.number  = totalNumer - BEC1.atom.number;
}

void rmsValue(const WF_Array3D_t& Psi, const Array<3, double>& R, double& rmsRad) {
    Array<3, double> B;
    Psi.absSquare(B);
    B *= R;
    rmsRad = sqrt(integrationSimp(B, X, Y, Z));
}

void rmsX(const WF_Array3D_t& Psi, double& rms_x) {
    Array<3, double> B;
    Psi.absSquare(B);
    Array<1, double> tempY(Space::NY);
    for (size_t j = 0; j < Space::NY; j++) {
        Array<1, double> tempZ(Space::NZ);
        for (size_t k = 0; k < Space::NZ; k++) {
            Array<1, double> tempX(Space::NX);
            for (size_t i = 0; i < Space::NX; i++) {
                tempX(i) = B(i, j, k) * X(i);
            }
            tempZ(k) = integrationSimp(tempX, X);
        }
        tempY(j) = integrationSimp(tempZ, Z);
    }
    rms_x = integrationSimp(tempY, Y);
}

void rms2X(const WF_Array3D_t& Psi, double& rms2_x) {
    Array<3, double> B;
    Psi.absSquare(B);
    Array<1, double> tempY(Space::NY);
    for (size_t j = 0; j < Space::NY; j++) {
        Array<1, double> tempZ(Space::NZ);
        for (size_t k = 0; k < Space::NZ; k++) {
            Array<1, double> tempX(Space::NX);
            for (size_t i = 0; i < Space::NX; i++) {
                tempX(i) = B(i, j, k) * X2(i);
            }
            tempZ(k) = integrationSimp(tempX, X);
        }
        tempY(j) = integrationSimp(tempZ, Z);
    }
    rms2_x = integrationSimp(tempY, Y);
}



void rmsY(const WF_Array3D_t& Psi, double& rms_y) {
    Array<3, double> B;
    Psi.absSquare(B);
    Array<1, double> tempX(Space::NX);
    for (size_t i = 0; i < Space::NX; i++) {
        Array<1, double> tempZ(Space::NZ);
        for (size_t k = 0; k < Space::NZ; k++) {
            Array<1, double> tempY(Space::NY);
            for (size_t j = 0; j < Space::NY; j++) {
                tempY(j) = B(i, j, k) * Y(j);
            }
            tempZ(k) = integrationSimp(tempY, Y);
        }
        tempX(i) = integrationSimp(tempZ, Z);
    }
    rms_y = integrationSimp(tempX, X);
}


void rms2Y(const WF_Array3D_t& Psi, double& rms2_y) {
    Array<3, double> B;
    Psi.absSquare(B);
    Array<1, double> tempX(Space::NX);
    for (size_t i = 0; i < Space::NX; i++) {
        Array<1, double> tempZ(Space::NZ);
        for (size_t k = 0; k < Space::NZ; k++) {
            Array<1, double> tempY(Space::NY);
            for (size_t j = 0; j < Space::NY; j++) {
                tempY(j) = B(i, j, k) * Y2(j);
            }
            tempZ(k) = integrationSimp(tempY, Y);
        }
        tempX(i) = integrationSimp(tempZ, Z);
    }
    rms2_y = integrationSimp(tempX, X);
}

void rmsZ(const WF_Array3D_t& Psi, double& rms_z) {
    Array<3, double> B;
    Psi.absSquare(B);
    Array<1, double> tempX(Space::NX);
    for (size_t i = 0; i < Space::NX; i++) {
        Array<1, double> tempY(Space::NY);
        for (size_t j = 0; j < Space::NY; j++) {
            Array<1, double> tempZ(Space::NZ);
            for (size_t k = 0; k < Space::NZ; k++) {
                tempZ(k) = B(i, j, k) * Z(k);
            }
            tempY(j) = integrationSimp(tempZ, Z);
        }
        tempX(i) = integrationSimp(tempY, Y);
    }
    rms_z = integrationSimp(tempX, X);
}

void rms2Z(const WF_Array3D_t& Psi, double& rms2_z) {
    Array<3, double> B;
    Psi.absSquare(B);
    Array<1, double> tempX(Space::NX);
    for (size_t i = 0; i < Space::NX; i++) {
        Array<1, double> tempY(Space::NY);
        for (size_t j = 0; j < Space::NY; j++) {
            Array<1, double> tempZ(Space::NZ);
            for (size_t k = 0; k < Space::NZ; k++) {
                tempZ(k) = B(i, j, k) * Z2(k);
            }
            tempY(j) = integrationSimp(tempZ, Z);
        }
        tempX(i) = integrationSimp(tempY, Y);
    }
    rms2_z = integrationSimp(tempX, X);
}

void PopImb(const WF_Array3D_t& Psi, double& lf, double& rf) {

      Array<3, dComplex> Tempx_lf(Space::NX/2, Space::NY, Space::NZ);
      Array<3, dComplex> Tempx_rf(Space::NX/2, Space::NY, Space::NX);

      Array<1, double> X_lf(Space::NX/2);
      Array<1, double> X_rf(Space::NX/2);

      for (size_t i = 0; i < Space::NX/2; i++){
       X_lf(i) = X(i);
      }

      for (size_t i = 0; i < Space::NX/2; i++ ) {
       X_rf(i) = X(Space::NX/2 + i);
      }
      
      for (size_t i = 0; i < Space::NX/2; i++){
          for (size_t j = 0; j < Space::NY; j++){
              for (size_t k = 0; k < Space::NZ; k++) {

                    Tempx_lf(i, j, k) = Psi(i, j, k);
                    Tempx_rf(i, j, k) = Psi(Space::NX/2 + i, j, k);        
     
                 }         
           }
      }

      Array<3, double> B1;
      Array<3, double> B2;

      Tempx_lf.absSquare(B1);
      Tempx_rf.absSquare(B2);

      lf = integrationSimp(B1, X_lf, Y, Z);
      rf = integrationSimp(B2, X_rf, Y, Z);
 
}

void IntVorticity(const WF_Array3D_t& Psi, double& vr_x, double& vr_y, double& vr_z){

      Array<3, double> curr_x(Space::NX, Space::NY, Space::NZ), VorX(Space::NX, Space::NY, Space::NZ);
      Array<3, double> curr_y(Space::NX, Space::NY, Space::NZ), VorY(Space::NX, Space::NY, Space::NZ);
      Array<3, double> curr_z(Space::NX, Space::NY, Space::NZ), VorZ(Space::NX, Space::NY, Space::NZ);
      Array<3, double> VorX2, VorY2, VorZ2;

    Array<3, double> del_x_Vy(Space::NX, Space::NY, Space::NZ), del_x_Vz(Space::NX, Space::NY, Space::NZ);
    Array<3, double> del_y_Vx(Space::NX, Space::NY, Space::NZ), del_y_Vz(Space::NX, Space::NY, Space::NZ);
    Array<3, double> del_z_Vx(Space::NX, Space::NY, Space::NZ), del_z_Vy(Space::NX, Space::NY, Space::NZ);

 


      Array<3, dComplex> WFdX(Space::NX, Space::NY, Space::NZ), WFdY(Space::NX, Space::NY, Space::NZ), WFdZ(Space::NX, Space::NY, Space::NZ);
      derivativeFirstX(Psi, X, Y, Z, WFdX);
      derivativeFirstY(Psi, X, Y, Z, WFdY);
      derivativeFirstZ(Psi, X, Y, Z, WFdZ);


   for (size_t k = 0; k < Space::NZ; k++) {
        for (size_t i = 0; i < Space::NX; i++) {
            for (size_t j = 0; j < Space::NY; j++) {

                    dComplex temp_x = conj(Psi(i,j,k))*WFdX(i,j,k);
                    dComplex temp_y = conj(Psi(i,j,k))*WFdY(i,j,k);
                    dComplex temp_z = conj(Psi(i,j,k))*WFdZ(i,j,k);


                curr_x(i, j, k) = temp_x.imag();
                curr_y(i, j, k) = temp_y.imag();
                curr_z(i, j, k) = temp_z.imag();

            }
        }
    }


    derivativeFirstX(curr_y, X, Y, Z, del_x_Vy);
    derivativeFirstX(curr_z, X, Y, Z, del_x_Vz);
    derivativeFirstY(curr_x, X, Y, Z, del_y_Vx);
    derivativeFirstY(curr_z, X, Y, Z, del_y_Vz);
    derivativeFirstZ(curr_x, X, Y, Z, del_z_Vx);
    derivativeFirstZ(curr_y, X, Y, Z, del_z_Vy);

      for (size_t i = 0; i < Space::NX; i++) {
        for (size_t j = 0; j < Space::NY; j++) {
            for (size_t k = 0; k < Space::NZ; k++) {
                VorX(i, j, k) = (del_y_Vz(i, j, k) - del_z_Vy(i, j, k));
                VorY(i, j, k) = (del_z_Vx(i, j, k) - del_x_Vz(i, j, k));
                VorZ(i, j, k) = (del_x_Vy(i, j, k) - del_y_Vx(i, j, k));
            }
        }
    }   


   VorX.absSquare(VorX2);
   VorY.absSquare(VorY2);
   VorZ.absSquare(VorZ2);

   vr_x = integrationSimp(VorX2, X, Y, Z);
   vr_y = integrationSimp(VorY2, X, Y, Z);
   vr_z = integrationSimp(VorZ2, X, Y, Z);


}

void Current(const WF_Array3D_t& Psi, double& jx, double& jy, double& jz){

      Array<3, double> curr_x(Space::NX, Space::NY, Space::NZ);
      Array<3, double> curr_y(Space::NX, Space::NY, Space::NZ);
      Array<3, double> curr_z(Space::NX, Space::NY, Space::NZ);

      Array<3, dComplex> WFdX(Space::NX, Space::NY, Space::NZ), WFdY(Space::NX, Space::NY, Space::NZ), WFdZ(Space::NX, Space::NY, Space::NZ);
      derivativeFirstX(Psi, X, Y, Z, WFdX);
      derivativeFirstY(Psi, X, Y, Z, WFdY);
      derivativeFirstZ(Psi, X, Y, Z, WFdZ);

   for (size_t k = 0; k < Space::NZ; k++) {
        for (size_t i = 0; i < Space::NX; i++) {
            for (size_t j = 0; j < Space::NY; j++) {

                    dComplex temp_x = conj(Psi(i,j,k))*WFdX(i,j,k);
                    dComplex temp_y = conj(Psi(i,j,k))*WFdY(i,j,k);
                    dComplex temp_z = conj(Psi(i,j,k))*WFdZ(i,j,k);


                curr_x(i, j, k) = temp_x.imag();
                curr_y(i, j, k) = temp_y.imag();
                curr_z(i, j, k) = temp_z.imag();

            }
        }
    }

   jx = integrationSimp(curr_x, X, Y, Z);
   jy = integrationSimp(curr_y, X, Y, Z);
   jz = integrationSimp(curr_z, X, Y, Z);

}



#if KSPACE
namespace Kspace {
Array<1, double> KX, KY, KZ;
double dKx = 2 * M_PI / (dx * (NX));
double dKy = 2 * M_PI / (dy * (NY));
double dKz = 2 * M_PI / (dz * (NZ));
}  // namespace Kspace

using namespace Kspace;
void Kspace::calcMomentumSpace() {
    int NX = Space::NX;
    int NY = Space::NY;
    int NZ = Space::NZ;

    KX.resize(NX);
    KY.resize(NY);
    KZ.resize(NZ);

    for (int i = 0; i < NX; i++) {
        KX(i) = (2 * i < NX) ? (i * dKx) : (dKx * (i - NX));
    }

    for (int j = 0; j < NY; j++) {
        KY(j) = (2 * j < NY) ? (j * dKy) : (dKy * (j - NY));
    }

    for (int k = 0; k < NZ; k++) {
        KZ(k) = (2 * k < NZ) ? (k * dKz) : (dKz * (k - NZ));
    }

    // for (int i = 0; i < NX / 2; i++) {
    //     KX(i) = i * dKx;
    //     KX(i + NX / 2) = (i - NX / 2) * dKx;
    // }
    // for (int j = 0; j < NY / 2; j++) {
    //     KY(j) = j * dKy;
    //     KY(j + NY / 2) = (j - NY / 2) * dKy;
    // }
    // for (int k = 0; k < NZ / 2; k++) {
    //     KZ(k) = k * dKz;
    //     KZ(k + NZ / 2) = (k - NZ / 2) * dKz;
    // }
}

#endif
