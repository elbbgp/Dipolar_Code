#pragma once
#include "crank-nicolson.h"
#include "dipolar.h"
#include "energy.h"
#include "helper.h"

/*************************************************************************************************
 *                                     Functions declaration
 *************************************************************************************************/
void writeInitial(std::ofstream &fOut);
void writeInfo(std::ofstream &fOut, std::string iden, std::string state, double &nc, double &mu,
               double &en, double &psi0, double &rmsR, bool title = false);
