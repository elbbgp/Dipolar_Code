#pragma once
#include "basic.h"
#include "condensate.h"

void normalize(Condensate &BEC1, double &normConst);
void normalize(Condensate &BEC1, Condensate &BEC2, double &normConst);
void number(Condensate &BEC1, Condensate &BEC2);

void rmsValue(const WF_Array3D_t &Psi, const Array<3, double> &R, double &rmsRad);
void rmsX(const WF_Array3D_t &Psi, double &rms_x);
void rmsY(const WF_Array3D_t &Psi, double &rms_y);
void rmsZ(const WF_Array3D_t &Psi, double &rms_z);
void rms2X(const WF_Array3D_t& Psi, double& rms2_x);
void rms2Y(const WF_Array3D_t& Psi, double& rms2_y);
void rms2Z(const WF_Array3D_t& Psi, double& rms2_z);

void IntVorticity(const WF_Array3D_t& Psi, double& vr_x, double& vr_y, double& vr_z);
void PopImb(const WF_Array3D_t& Psi, double& lf, double& rf);
void Current(const WF_Array3D_t& Psi, double& jx, double& jy, double& jz);

#if KSPACE
namespace Kspace {
extern Array<1, double> KX, KY, KZ;
extern double dKx, dKy, dKz;
void calcMomentumSpace();
}  // namespace Kspace

#endif
