#pragma once

#include <iostream>
#include <string>

#include "type.h"
class Atom {
   public:
    double mass;
    size_t number;
    std::string name;
};

class Condensate {
   public:
    Atom atom;
    WF_Array3D_t Wavefunction;
};