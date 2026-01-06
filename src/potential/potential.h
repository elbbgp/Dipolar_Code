/***************************************************************************************************

                                        File: potential.cpp
                           Details: Contains different type of potential.

                                        Author: Subrata Das

1. harmonic potential
                                V(x,y,z)=0.5*(x^2 + kappa^2 * y^2 + lambda^2 * z^2)

2. symmetric double_well potential is formed with the following expression,
            V(x,y,z)    = 0.5*V0*((x+a)^2 + kappa^2 * y^2 + lambda^2 * z^2) ,     x <= 1/a,
                        = 0.5*V0*(b*(1-x*x) + kappa^2 * y^2 + lambda^2 * z^2),     |x| < 1/a
                        = 0.5*V0*((x-a)^2 + kappa^2 * y^2 + lambda^2 * z^2),       x >= 1/a
                with b=(a^4 +1 -2a^2)/(a^2-1)
    Here each well is symmetric.
Ref.
[1] A. Bhowmik, S. K. Haldar, and O. E. Alon, Impact of the Transverse Direction on the Many-Body
Tunneling Dynamics in a Two-Dimensional Bosonic Josephson Junction, Sci Rep-Uk 10, 21476 (2020).
(a, b is generalized by Subrata Das)

3. Optical lattice potential
                        V(x,y,z)=V0*( cos(pi*x/a)^2 + cos(pi*y/a)^2 + cos(pi*z/a)^2)

****************************************************************************************************/

#include "basic.h"
#include "reader.h"
namespace Potential {
namespace harmonic {
extern Array<3, double> V;
extern double lambda_x, lambda_y, lambda_z;  // omega_x/omega0, omega_y/omega0, omega_z/omega0
extern double x0, y0, z0;
void calcPotential( double put_time);
}  // namespace harmonic

#if DOUBLE_WELL_POTENTIAL
namespace doubleWell {
extern Array<3, double> Vleft, Vright, V;
extern double V0;  // Max amplitude of potential
extern double kappa, lambda;
extern double xright, yright, zright;  // Position of right well
extern double xleft, yleft, zleft;     // Position of left well
void readInputs();
void calcPotential();
}  // namespace doubleWell
#endif

#if OPTICAL_LATTICE_POTENTIAL
namespace opticalLattice {
extern Array<3, double> V;  // Optical lattice potential;
extern double a;            // lattice constsnt in nm
extern double V0;           // Max amplitude of potential
void readInputs();
void calcPotential();
}  // namespace opticalLattice
#endif

}  // namespace Potential
