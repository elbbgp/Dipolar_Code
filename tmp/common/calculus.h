#pragma once

#include <fftw3.h>

#include "array.h"

template <class T, class U = double>
void derivativeFirst(const Array<1, T> &func, const Array<1, U> &var, Array<1, T> &Df);

template <class T, class U = double>
void derivativeFirstX(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      Array<2, T> &Dfx);

template <class T, class U = double>
void derivativeFirstY(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      Array<2, T> &Dfy);

template <class T, class U = double>
void derivativeFirstX(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      const Array<1, U> &z, Array<3, T> &Dfx);

template <class T, class U = double>
void derivativeFirstY(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      const Array<1, U> &z, Array<3, T> &Dfy);

template <class T, class U = double>
void derivativeFirstZ(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      const Array<1, U> &z, Array<3, T> &Dfz);

template <class T, class U = double>
void derivativeSecond(const Array<1, T> &func, const Array<1, U> &var, Array<1, U> &DDf);

template <class T, class U = double>
void derivativeSecondX(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                       Array<2, T> &DDfx);

template <class T, class U = double>
void derivativeSecondY(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                       Array<2, T> &DDfy);

template <class T, class U = double>
T integrationSimp(const Array<1, T> &func, const Array<1, U> &var);

template <class T, class U = double>
T integrationSimp(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y);

template <class T, class U = double>
T integrationSimp(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                  const Array<1, U> &z);

// Boundary condition for Poisson equation solving
enum boundaryCondition { Dirichlet, Neumann, Periodic };

// For solving Poisson equation using FFT in 2D.
// For all boundary condition, here dx=L/(N-1), where N is total points.
void solvePoisson(Array<2, double> &Phi, const Array<2, double> &RHS, double dx, double dy,
                  boundaryCondition bdc);

void solvePoisson(Array<3, double> &Phi, const Array<3, double> &RHS, double dx, double dy,
                  double dz, boundaryCondition bdc);

/*************************************************************************************************
 *                                        All Defination
 *************************************************************************************************/

template <class T, class U>
void derivativeFirst(const Array<1, T> &f, const Array<1, U> &x, Array<1, T> &Df) {
    size_t l = x.numGridX();
    Df.resize(l);
    U h  = std::abs(x(1) - x(0));
    T f0 = f(0), f1 = f(1), f2 = f(2);
    Df(0) = 0.5 * (-3.0 * f0 + 4.0 * f1 - f2) / h;
    // Df(1) =0.5*(-3*f(1)+4*f(2)-f(3))/h;
    Df(1) = 0.5 * (f2 - f0) / h;
    T fl1 = f(l - 1), fl2 = f(l - 2), fl3 = f(l - 3);
    Df(l - 1) = 0.5 * (3.0 * fl1 - 4.0 * fl2 + fl3) / h;
    // Df(l-2)= 0.5*(3*f(l-2)-4*f(l-3)+f(l-4))/h;
    Df(l - 2) = 0.5 * (fl1 - fl3) / h;
    for (size_t i = 2; i < (l - 2); ++i) {
        Df(i) = (1 / (12.0 * h)) * (-f(i + 2) + 8.0 * f(i + 1) - 8.0 * f(i - 1) + f(i - 2));
    }
}

template <class T, class U>
void derivativeFirstX(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      Array<2, T> &Dfx) {
    size_t r = x.totalSize(), c = y.totalSize();
    Dfx.resize(r, c);
    Array<1, T> temp(r), Dtemp(r);
    for (size_t j = 0; j < c; ++j) {
        for (size_t i = 0; i < r; i++) {
            temp(i) = func(i, j);
        }

        derivativeFirst(temp, x, Dtemp);
        for (size_t i = 0; i < r; ++i) {
            Dfx(i, j) = Dtemp(i);
        }
    }
}

template <class T, class U>
void derivativeFirstY(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      Array<2, T> &Dfy) {
    size_t r = x.totalSize(), c = y.totalSize();
    Dfy.resize(r, c);
    Array<1, T> temp(c), Dtemp(c);
    for (size_t i = 0; i < r; ++i) {
        for (size_t j = 0; j < c; j++) {
            temp(j) = func(i, j);
        }

        derivativeFirst(temp, y, Dtemp);
        for (size_t j = 0; j < c; ++j) {
            Dfy(i, j) = Dtemp(j);
        }
    }
}

template <class T, class U>
void derivativeFirstX(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      const Array<1, U> &z, Array<3, T> &Dfx) {
    size_t xdim = x.totalSize(), ydim = y.totalSize(), zdim = z.totalSize();
    Dfx.resize(xdim, ydim, zdim);
    Array<1, T> temp(xdim), Dtemp(xdim);
    for (size_t j = 0; j < ydim; j++) {
        for (size_t k = 0; k < zdim; k++) {
            for (size_t i = 0; i < xdim; i++) {
                temp(i) = func(i, j, k);
            }
            derivativeFirst(temp, x, Dtemp);
            for (size_t i = 0; i < xdim; i++) {
                Dfx(i, j, k) = Dtemp(i);
            }
        }
    }
}

template <class T, class U>
void derivativeFirstY(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      const Array<1, U> &z, Array<3, T> &Dfy) {
    size_t xdim = x.totalSize(), ydim = y.totalSize(), zdim = z.totalSize();
    Dfy.resize(xdim, ydim, zdim);
    Array<1, T> temp(ydim), Dtemp(ydim);
    for (size_t i = 0; i < xdim; i++) {
        for (size_t k = 0; k < zdim; k++) {
            for (size_t j = 0; j < ydim; j++) {
                temp(j) = func(i, j, k);
            }
            derivativeFirst(temp, y, Dtemp);
            for (size_t j = 0; j < ydim; j++) {
                Dfy(i, j, k) = Dtemp(j);
            }
        }
    }
}

template <class T, class U>
void derivativeFirstZ(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                      const Array<1, U> &z, Array<3, T> &Dfz) {
    size_t xdim = x.totalSize(), ydim = y.totalSize(), zdim = z.totalSize();
    Dfz.resize(xdim, ydim, zdim);
    Array<1, T> temp(zdim), Dtemp(zdim);
    for (size_t i = 0; i < xdim; i++) {
        for (size_t j = 0; j < ydim; j++) {
            for (size_t k = 0; k < zdim; k++) {
                temp(k) = func(i, j, k);
            }
            derivativeFirst(temp, z, Dtemp);
            for (size_t k = 0; k < zdim; k++) {
                Dfz(i, j, k) = Dtemp(k);
            }
        }
    }
}

/////////////////////////////////////////////////////////////////////////////////////
template <class T, class U>
void derivativeSecond(const Array<1, T> &f, const Array<1, U> &x, Array<1, U> &DDf) {
    size_t l = x.numGridX();
    DDf.resize(l);
    U h  = std::abs(x(1) - x(0));
    U h2 = h * h;
    T f0 = f(0), f1 = f(1), f2 = f(2);
    // DDf(0)= (1/(h2))*(2*f(0)-5*f(1)+4*f(2)-f(3));
    DDf(0) = (1.0 / h2) * (2.0 * f0 - 5.0 * f1 + 4.0 * f2 - f(3));
    // DDf(1)=(1/h2)*(2*f(1)-5*f(2)+4*f(3)-f(4));
    // DDf(1)=(1/h2)*(f(2)-2*f(1)+f(0));
    DDf(1) = (1.0 / h2) * (f2 - 2.0 * f1 + f0);
    T fl1 = f(l - 1), fl2 = f(l - 2), fl3 = f(l - 3);
    // DDf(l-1)=(1/h2)*(2*f(l-1)-5*f(l-2)+4*f(l-3)-f(l-4));
    DDf(l - 1) = (1.0 / h2) * (2.0 * fl1 - 5 * fl2 + 4.0 * fl3 - f(l - 4));
    // DDf(l-2)=(1/h2)*(2*f(l-2)-5*f(l-3)+4*f(l-4)-f(l-5));
    // DDf(l-2)=(1/h2)*(f(l-1)-2*f(l-2)+f(l-3));
    DDf(l - 2) = (1.0 / h2) * (fl1 - 2.0 * fl2 + fl3);
    for (size_t i = 2; i < (l - 2); ++i) {
        DDf(i) = (1.0 / (12 * h2)) *
                 (-f(i + 2) + 16.0 * f(i + 1) - 30.0 * f(i) + 16.0 * f(i - 1) - f(i - 2));
    }
}

/////////////////////////////////////////////////////////////////////////////////////
template <class T, class U>
void derivativeSecondX(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                       Array<2, T> &DDfx) {
    size_t ht = x.numGridX(), wd = y.numGridX();
    DDfx.resize(ht, wd);
    Array<1, T> temp(ht), DDtemp(ht);
    for (size_t j = 0; j < wd; ++j) {
        for (size_t i = 0; i < ht; i++) {
            temp(i) = func(i, j);
        }
        derivativeSecond(temp, x, DDtemp);
        for (size_t i = 0; i < ht; ++i) {
            DDfx(i, j) = DDtemp(i);
        }
    }
}

template <class T, class U>
void derivativeSecondY(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                       Array<2, T> &DDfx) {
    size_t ht = x.numGridX();
    size_t wd = y.numGridX();
    DDfx.resize(ht, wd);
    Array<1, T> temp(wd), DDtemp(wd);
    for (size_t i = 0; i < ht; ++i) {
        for (size_t j = 0; j < wd; j++) {
            temp(j) = func(i, j);
        }
        derivativeSecond(temp, y, DDtemp);
        for (size_t j = 0; j < wd; ++j) {
            DDfx(i, j) = DDtemp(j);
        }
    }
}

/////////////////////////////////////////////////////////////////////////////////////
template <class T, class U>
T integrationSimp(const Array<1, T> &f, const Array<1, U> &x) {
    size_t l = x.numGridX();
    U h      = std::abs(x(1) - x(0));
    T temp   = 0;
    if (l % 2 == 0 && l > 3) {
        l = l - 3;
        temp += (3 * h / 8.) * (f(l - 1) + 3 * f(l) + 3 * f(l + 1) + f(l + 2));
    }
    T temp1 = 0.0;
    for (size_t i = 1; i < (l - 2); i = i + 2) {
        temp1 += 4.0 * f(i) + 2.0 * f(i + 1);
    }
    temp += (h / 3.) * (temp1 + f(0) + 4 * f(l - 2) + f(l - 1));
    return temp;
}

template <class T, class U>
T integrationSimp(const Array<2, T> &func, const Array<1, U> &x, const Array<1, U> &y) {
    size_t l1 = x.numGridX(), l2 = y.numGridX();
    Array<1, T> tempIntX(l2), temp(l1);
    for (size_t j = 0; j < l2; ++j) {
        for (size_t i = 0; i < l1; ++i) {
            temp(i) = func(i, j);
        }
        tempIntX(j) = integrationSimp(temp, x);
    }
    return integrationSimp(tempIntX, y);
}

template <class T, class U>
T integrationSimp(const Array<3, T> &func, const Array<1, U> &x, const Array<1, U> &y,
                  const Array<1, U> &z) {
    size_t l1 = x.numGridX(), l2 = y.numGridX(), l3 = z.numGridX();
    Array<1, T> temp(l1), tempIntX(l2), tempIntY(l3);
    for (size_t k = 0; k < l3; k++) {
        for (size_t j = 0; j < l2; ++j) {
            for (size_t i = 0; i < l1; ++i) {
                temp(i) = func(i, j, k);
            }
            tempIntX(j) = integrationSimp(temp, x);
        }
        tempIntY(k) = integrationSimp(tempIntX, y);
    }
    return integrationSimp(tempIntY, z);
}

/* *************************************************************************************************
 *                                           SOLVEPOISSON
 *****************************************************************************************************/

void solvePoisson(Array<2, double> &Phi, const Array<2, double> &RHS, double dx, double dy,
                  boundaryCondition bdc);
