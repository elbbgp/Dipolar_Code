#include "calculus.h"

void solvePoisson(Array<2, double> &Phi, const Array<2, double> &RHS, double dx, double dy,
                  boundaryCondition bdc) {
    switch (bdc) {
        {
            case Dirichlet:
                size_t nx = RHS.numGridX() - 2, ny = RHS.numGridY() - 2;

                double fact1 = 2 * M_PI / (dx * (nx + 1)), fact2 = 2 * M_PI / (dy * (ny + 1));
                Array<2, double> tempOut(nx, ny), tempIn(nx, ny);

                fftw_plan p = fftw_plan_r2r_2d(nx, ny, tempIn.Data(), tempOut.Data(), FFTW_RODFT00,
                                               FFTW_RODFT00, FFTW_ESTIMATE);
                for (size_t j = 0; j < ny; j++) {
                    for (size_t i = 0; i < nx; i++) {
                        tempIn(i, j) = RHS(i + 1, j + 1);
                    }
                }

                fftw_execute(p);

                for (size_t i = 0; i < nx; i++) {
                    double kx = fact1 * (i + 1);
                    for (size_t j = 0; j < ny; j++) {
                        double ky = fact2 * (j + 1);

                        double fact3 = (kx * kx + ky * ky);
                        tempIn(i, j) = (fact3 != 0) ? (tempOut(i, j) / fact3) : 0;
                    }
                }

                fftw_execute(p);

                fftw_destroy_plan(p);

                double fact = 1.0 / ((nx + 1) * (ny + 1));

                Phi.resize(nx + 2, ny + 2);
                Phi.fill(0);

                for (size_t i = 1; i < nx + 1; i++) {
                    for (size_t j = 1; j < ny + 1; j++) {
                        Phi(i, j) = tempOut(i - 1, j - 1) * fact;
                    }
                }

                fftw_cleanup();
                break;
        }
        {
            case Neumann:
                size_t nx = RHS.numGridX(), ny = RHS.numGridY();

                double fact1 = 2 * M_PI / (dx * (nx - 1)), fact2 = 2 * M_PI / (dy * (ny - 1));
                Array<2, double> tempOut(nx, ny), tempIn(nx, ny);

                fftw_plan p = fftw_plan_r2r_2d(nx, ny, tempIn.Data(), tempOut.Data(), FFTW_REDFT00,
                                               FFTW_REDFT00, FFTW_ESTIMATE);

                for (size_t i = 0; i < nx; i++) {
                    for (size_t j = 0; j < ny; j++) {
                        tempIn(i, j) = RHS(i, j);
                    }
                }

                fftw_execute(p);

                for (size_t i = 0; i < nx; i++) {
                    double kx = (2 * i < nx) ? fact1 * i : fact1 * (nx - i);
                    for (size_t j = 0; j < ny; j++) {
                        double ky    = (2 * j < ny) ? fact2 * j : fact2 * (ny - j);
                        double fact3 = (kx * kx + ky * ky);
                        tempIn(i, j) = (fact3 != 0) ? (tempOut(i, j) / fact3) : 0;
                    }
                }

                fftw_execute(p);

                fftw_destroy_plan(p);

                double fact = 1.0 / ((nx - 1) * (ny - 1));

                multiplication(tempOut, fact, Phi);

                fftw_cleanup();
                break;
        }
        {
            case Periodic:
                size_t nx = RHS.numGridX() - 1, ny = RHS.numGridY() - 1;
                double fact1 = 2 * M_PI / (dx * (nx)), fact2 = 2 * M_PI / (dy * (ny));
                Array<2, dComplex> tempIn(nx, ny), tempOut(nx, ny);

                fftw_complex *in  = reinterpret_cast<fftw_complex *>(tempIn.Data());
                fftw_complex *out = reinterpret_cast<fftw_complex *>(tempOut.Data());

                fftw_plan p = fftw_plan_dft_2d(nx, ny, in, out, FFTW_FORWARD, FFTW_ESTIMATE);
                fftw_plan q = fftw_plan_dft_2d(nx, ny, in, out, FFTW_BACKWARD, FFTW_ESTIMATE);

                for (size_t i = 0; i < nx; i++) {
                    for (size_t j = 0; j < ny; j++) {
                        tempIn(i, j) = RHS(i, j);
                    }
                }

                fftw_execute(p);  // FFT forward

                for (size_t i = 0; i < nx; i++) {  // f = g / ( kx² + ky² )
                    double kx = (2 * i < nx) ? (fact1 * i) : (fact1 * (nx - int(i)));
                    for (size_t j = 0; j < ny; j++) {
                        double ky = (2 * j < ny) ? (fact2 * j) : (fact2 * (ny - int(j)));

                        double fact  = (kx * kx + ky * ky);
                        tempIn(i, j) = (fact != 0) ? tempOut(i, j) / fact : 0;
                    }
                }

                fftw_execute(q);  // FFT backward

                Phi.resize(nx + 1, ny + 1);

                double fact = 1.0 / (nx * ny);

                for (size_t i = 0; i < nx; i++) {
                    Phi(i, ny) = real(tempOut(i, 0)) * fact;
                    for (size_t j = 0; j < ny; j++) {
                        Phi(nx, j) = real(tempOut(0, j)) * fact;

                        Phi(i, j) = real(tempOut(i, j)) * fact;
                    }
                }

                Phi(nx, ny) = Phi(0, 0);

                fftw_destroy_plan(p);
                fftw_destroy_plan(q);
                fftw_cleanup();
                break;
        }
        {
            default:
                std::cerr << "Poisson Solve :: Invalid Boundary Condition\n";
                exit(EXIT_FAILURE);
        }
    }
}

void solvePoisson(Array<3, double> &Phi, const Array<3, double> &RHS, double dx, double dy,
                  double dz, boundaryCondition bdc) {
    switch (bdc) {
        {
            case Dirichlet:
                size_t nx = RHS.numGridX() - 2, ny = RHS.numGridY() - 2, nz = RHS.numGridZ();

                double fact1 = 2 * M_PI / (dx * (nx + 1)), fact2 = 2 * M_PI / (dy * (ny + 1)),
                       fact3 = 2 * M_PI / (dz * (nz + 1));
                Array<3, double> tempOut(nx, ny, nz), tempIn(nx, ny, nz);

                fftw_plan p =
                    fftw_plan_r2r_3d(nx, ny, nz, tempIn.Data(), tempOut.Data(), FFTW_RODFT00,
                                     FFTW_RODFT00, FFTW_RODFT00, FFTW_ESTIMATE);
                for (size_t i = 0; i < nx; i++) {
                    for (size_t j = 0; j < ny; j++) {
                        for (size_t k = 0; k < nz; k++) {
                            tempIn(i, j, k) = RHS(i + 1, j + 1, k + 1);
                        }
                    }
                }

                fftw_execute(p);

                for (size_t i = 0; i < nx; i++) {
                    double kx = fact1 * (i + 1);
                    for (size_t j = 0; j < ny; j++) {
                        double ky = fact2 * (j + 1);
                        for (size_t k = 0; k < nz; k++) {
                            double kz       = fact3 * (k + 1);
                            double fact4    = (kx * kx + ky * ky + kz * kz);
                            tempIn(i, j, k) = (fact4 != 0) ? (tempOut(i, j, k) / fact4) : 0;
                        }
                    }
                }

                fftw_execute(p);

                fftw_destroy_plan(p);

                double fact = 1.0 / ((nx + 1) * (ny + 1) * (nz + 1));

                Phi.resize(nx + 2, ny + 2, nz + 2);
                Phi.fill(0);

                for (size_t i = 1; i < nx + 1; i++) {
                    for (size_t j = 1; j < ny + 1; j++) {
                        for (size_t k = 1; k < nz; k++) {
                            Phi(i, j, k) = tempOut(i - 1, j - 1, k - 1) * fact;
                        }
                    }
                }

                fftw_cleanup();
                break;
        }
        {
            case Neumann:
                size_t nx = RHS.numGridX(), ny = RHS.numGridY(), nz = RHS.numGridZ();

                double fact1 = 2 * M_PI / (dx * (nx - 1)), fact2 = 2 * M_PI / (dy * (ny - 1)),
                       fact3 = 2 * M_PI / (dz * (nz - 1));
                Array<3, double> tempIn(nx, ny, nz), tempOut(nx, ny, nz);

                fftw_plan p =
                    fftw_plan_r2r_3d(nx, ny, nz, tempIn.Data(), tempOut.Data(), FFTW_REDFT00,
                                     FFTW_REDFT00, FFTW_RODFT00, FFTW_ESTIMATE);

                for (size_t i = 0; i < nx; i++) {
                    for (size_t j = 0; j < ny; j++) {
                        for (size_t k = 0; k < nz; k++) {
                            tempIn(i, j, k) = RHS(i, j, k);
                        }
                    }
                }

                fftw_execute(p);

                for (size_t i = 0; i < nx; i++) {
                    double kx = (2 * i < nx) ? fact1 * i : fact1 * (nx - i);
                    for (size_t j = 0; j < ny; j++) {
                        double ky = (2 * j < ny) ? fact2 * j : fact2 * (ny - j);
                        for (size_t k = 0; k < nz; k++) {
                            double kz = (2 * k < nz) ? fact3 * k : fact3 * (nz - k);

                            double fact4    = (kx * kx + ky * ky + kz * kz);
                            tempIn(i, j, k) = (fact4 != 0) ? (tempOut(i, j, k) / fact4) : 0;
                        }
                    }

                    fftw_execute(p);

                    fftw_destroy_plan(p);

                    double fact = 1.0 / ((nx - 1) * (ny - 1) * (nz - 1));

                    multiplication(tempOut, fact, Phi);

                    fftw_cleanup();
                    break;
                }
        }
        {
            case Periodic:
                size_t nx = RHS.numGridX() - 1, ny = RHS.numGridY() - 1, nz = RHS.numGridZ() - 1;
                double fact1 = 2 * M_PI / (dx * (nx)), fact2 = 2 * M_PI / (dy * (ny)),
                       fact3 = 2 * M_PI / (dz * nz);
                Array<3, dComplex> tempIn(nx, ny, nz), tempOut(nx, ny, nz);

                fftw_complex *in  = reinterpret_cast<fftw_complex *>(tempIn.Data());
                fftw_complex *out = reinterpret_cast<fftw_complex *>(tempOut.Data());

                fftw_plan p = fftw_plan_dft_3d(nx, ny, nz, in, out, FFTW_FORWARD, FFTW_ESTIMATE);
                fftw_plan q = fftw_plan_dft_3d(nx, ny, nz, in, out, FFTW_BACKWARD, FFTW_ESTIMATE);

                for (size_t i = 0; i < nx; i++) {
                    for (size_t j = 0; j < ny; j++) {
                        for (size_t k = 0; k < nz; k++) {
                            tempIn(i, j, k) = RHS(i, j, k);
                        }
                    }
                }

                fftw_execute(p);  // FFT forward

                for (size_t i = 0; i < nx; i++) {  // f = g / ( kx² + ky² )
                    double kx = (2 * i < nx) ? (fact1 * i) : (fact1 * (nx - int(i)));
                    for (size_t j = 0; j < ny; j++) {
                        double ky = (2 * j < ny) ? (fact2 * j) : (fact2 * (ny - int(j)));
                        for (size_t k = 0; k < nz; k++) {
                            double kz = (2 * k < nz) ? (fact3 * k) : (fact3 * (nz - int(k)));

                            double fact     = (kx * kx + ky * ky + kz * kz);
                            tempIn(i, j, k) = (fact != 0) ? tempOut(i, j, k) / fact : 0;
                        }
                    }
                }

                fftw_execute(q);  // FFT backward

                Phi.resize(nx + 1, ny + 1, nz + 1);

                double fact = 1.0 / (nx * ny * nz);

                for (size_t i = 0; i < nx; i++) {
                    Phi(i, ny, nz) = real(tempOut(i, 0, 0)) * fact;
                    for (size_t j = 0; j < ny; j++) {
                        Phi(nx, j, nz) = real(tempOut(0, j, 0)) * fact;
                        for (size_t k = 0; k < nz; k++) {
                            Phi(nx, ny, k) = real(tempOut(0, 0, k)) * fact;

                            Phi(i, j, k) = real(tempOut(i, j, k)) * fact;
                        }
                    }
                }

                Phi(nx, ny, nz) = Phi(0, 0, 0);

                fftw_destroy_plan(p);
                fftw_destroy_plan(q);
                fftw_cleanup();
                break;
        }
        {
            default:
                std::cerr << "Poisson Solve :: Invalid Boundary Condition\n";
                exit(EXIT_FAILURE);
        }
    }
}