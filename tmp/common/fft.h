#pragma once

#include <fftw3.h>

#include <algorithm>

#include "array.h"

template <int d>
class FFT {
   private:
    fftw_plan planForward, planBackward;

   public:
    FFT(Array<d, dComplex> &In, Array<d, dComplex> &Out);
    ~FFT();
    void executeForward();
    void executeBackward();
};

template <int d>
FFT<d>::FFT(Array<d, dComplex> &In, Array<d, dComplex> &Out) {
    size_t rr = In.numGridX(), cc = In.numGridY(), ww = In.numGridZ();
    size_t rrO = Out.numGridX(), ccO = Out.numGridY(), wwO = Out.numGridZ();
    if (rr != rrO || cc != ccO || ww != wwO) {
        std::cerr << "FFT error:: input and output dimension mismatch\n";
        exit(EXIT_FAILURE);
    }

    // Don't resize after the use of reinterpret_cast
    fftw_complex *InPtr  = reinterpret_cast<fftw_complex *>(In.Data());
    fftw_complex *OutPtr = reinterpret_cast<fftw_complex *>(Out.Data());

    if (d == 1) {
        planForward  = fftw_plan_dft_1d(rr, InPtr, OutPtr, FFTW_FORWARD, FFTW_ESTIMATE);
        planBackward = fftw_plan_dft_1d(rr, InPtr, OutPtr, FFTW_BACKWARD, FFTW_ESTIMATE);

    } else if (d == 2) {
        planForward  = fftw_plan_dft_2d(rr, cc, InPtr, OutPtr, FFTW_FORWARD, FFTW_ESTIMATE);
        planBackward = fftw_plan_dft_2d(rr, cc, InPtr, OutPtr, FFTW_BACKWARD, FFTW_ESTIMATE);
    } else if (d == 3) {
        planForward  = fftw_plan_dft_3d(rr, cc, ww, InPtr, OutPtr, FFTW_FORWARD, FFTW_ESTIMATE);
        planBackward = fftw_plan_dft_3d(rr, cc, ww, InPtr, OutPtr, FFTW_BACKWARD, FFTW_ESTIMATE);
    }
}

template <int d>
FFT<d>::~FFT() {
    fftw_destroy_plan(planForward);
    fftw_destroy_plan(planBackward);
}

template <int d>
void FFT<d>::executeForward() {
    fftw_execute(planForward);
}

template <int d>
void FFT<d>::executeBackward() {
    fftw_execute(planBackward);
}

template <class T>
void FFTshift(Array<1, T> &A, int flag = FFTW_FORWARD) {
    size_t num_Col = A.numGridX();
    size_t center_index;
    if (flag == FFTW_FORWARD) {
        center_index = int(num_Col / 2) + (num_Col % 2);
    } else if (flag == FFTW_BACKWARD) {
        // half_Row += (num_Row % 2), half_Col += (num_Col % 2);
        center_index = int(num_Col / 2);
    }

    std::rotate(A.begin(), A.begin() + center_index, A.end());
}

template <class T>
void FFTshift(Array<2, T> &A, int flag = FFTW_FORWARD) {
    size_t num_Col = A.numGridX(), num_Row = A.numGridY();
    size_t half_Row = num_Row / 2, half_Col = num_Col / 2;

    if (flag == FFTW_BACKWARD) {
        half_Row += (num_Row % 2), half_Col += (num_Col % 2);
    }

    if ((num_Row * num_Col) % 2 != 0) {
        Array<2, T> temp(num_Row, num_Col);
        for (size_t i_row = 0; i_row < num_Row; i_row++) {
            size_t row_index = (i_row + half_Row) % num_Row;
            for (size_t j_col = 0; j_col < num_Col; j_col++) {
                size_t col_index           = (j_col + half_Col) % num_Col;
                temp(col_index, row_index) = A(j_col, i_row);
            }
        }
        A = temp;
    } else {
        for (size_t i_row = 0; i_row < half_Row; i_row++) {
            size_t row_index = (i_row + half_Row) % num_Row;
            for (size_t j_col = 0; j_col < num_Col; j_col++) {
                size_t col_index = (j_col + half_Col) % num_Col;
                std::swap(A(col_index, row_index), A(j_col, i_row));
            }
        }
    }
}
