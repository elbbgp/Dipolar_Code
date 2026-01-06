#pragma once

#include <complex>
#include <iostream>
#include <vector>

#ifndef ErrorCheck
#define ErrorCheck(a, b)                                              \
    if (a) {                                                          \
        std::cerr << b << std::endl;                                  \
        printf("Need for line  %d in file %s\n", __LINE__, __FILE__); \
        exit(EXIT_FAILURE);                                           \
    }
#endif

// python like print function
template <typename T>
void print(T obj) {
    std::cout << obj << std::endl;
}

// python like print function
template <typename T, typename... TAIL>
void print(const T &t, TAIL... tail) {
    std::cout << t << ' ';
    print(tail...);
}

#define DATA_ALLOCATION_TYPE_VECTOR
// #define DATA_ALLOCATION_TYPE_POINTER

using dComplex = std::complex<double>;

template <int d, class T>
class Array {
   private:
    size_t xDim = 0, yDim = 0, zDim = 0;
    size_t sizeArray, dim = d;

#ifdef DATA_ALLOCATION_TYPE_POINTER
    T *mData;
    inline void allocate() {
        sizeArray = (d == 1) ? xDim : (d == 2) ? (xDim * yDim) : (xDim * yDim * zDim);
        mData = new T[sizeArray];
        if (mData == nullptr) {
            std::cout << "Memory Allocation failed" << '\n';
            exit(EXIT_FAILURE);
        }
        // std::cout << "Pointer called" << '\n';
    }
#endif
#ifdef DATA_ALLOCATION_TYPE_VECTOR
    std::vector<T> mData;
    inline void allocate() {
        sizeArray = (d == 1) ? xDim : (d == 2) ? (xDim * yDim) : (xDim * yDim * zDim);
        mData.resize(sizeArray);
        if (!mData.size()) {
            std::cerr << "Memory allocation failed\n";
            exit(EXIT_FAILURE);
        }
        // std::cout << "Vector called" << '\n';
    }
#endif

    template <int ad, class U>
    friend class Array;

   public:
    /*************************************************************************************************
     *                                          Constructor
     *************************************************************************************************/
    template <int dimen = d>
    Array(typename std::enable_if<dimen == 1, size_t>::type xd = 1) : xDim(xd) {
        allocate();
    }
    template <int dimen = d>
    Array(typename std::enable_if<dimen == 2, size_t>::type xd = 1, size_t yd = 1)
        : xDim(xd), yDim(yd) {
        allocate();
    }
    template <int dimen = d>
    Array(typename std::enable_if<dimen == 3, size_t>::type xd = 1, size_t yd = 1, size_t zd = 1)
        : xDim(xd), yDim(yd), zDim(zd) {
        allocate();
    }

    /*************************************************************************************************
     *                                       Copy Constructor
     *************************************************************************************************/
    // A=B
    Array(const Array &that) {
        resize(that);
        for (size_t i = 0; i < that.sizeArray; i++) {
            mData[i] = that.mData[i];
        }
    }

    template <class U>
    Array(const Array<d, U> &that) {
        resize(that);
        for (size_t i = 0; i < that.sizeArray; i++) {
            mData[i] = that.mData[i];
        }
    }

    /*************************************************************************************************
     *                                      Assignment Operator
     *************************************************************************************************/
    // A=B
    Array &operator=(const Array &that) {
        if (xDim != that.xDim || yDim != that.yDim || zDim != that.zDim) {
            resize(that);
        }

        for (size_t i = 0; i < sizeArray; i++) {
            mData[i] = that.mData[i];
        }
        return *this;
    }

    template <class U>
    Array &operator=(const Array<d, U> &that) {
        resize(that);
        for (size_t i = 0; i < sizeArray; i++) {
            mData[i] = that.mData[i];
        }
        return *this;
    }

    /*************************************************************************************************
     *                                          Destructor
     *************************************************************************************************/

#ifdef DATA_ALLOCATION_TYPE_POINTER
    ~Array() { delete[] mData; }
    T *Data() { return mData; }
    const T *begin() const { return mData; }
    const T *end() const { return mData + sizeArray; }

    T *begin() { return mData; }
    T *end() { return mData + sizeArray; }
#endif
#ifdef DATA_ALLOCATION_TYPE_VECTOR
    ~Array() {}
    typename std::vector<T>::iterator begin() { return mData.begin(); }
    typename std::vector<T>::iterator end() { return mData.end(); }
    T *Data() { return mData.data(); }
#endif

    /*************************************************************************************************
     *                             Operator overloading for data access
     *************************************************************************************************/
    /* Data is stored in Row-major order,
       the last dimension is contiguous.
    */
    template <int dimen = d>
    typename std::enable_if<(dimen == 1), T>::type &operator()(const size_t i) {
        return mData[i];
    }
    template <int dimen = d>
    typename std::enable_if<(dimen == 1), T>::type operator()(const size_t i) const {
        return mData[i];
    }

    template <int dimen = d>
    typename std::enable_if<(dimen == 2), T>::type &operator()(const size_t i, const size_t j) {
        return mData[i * yDim + j];
    }
    template <int dimen = d>
    typename std::enable_if<(dimen == 2), T>::type operator()(const size_t i,
                                                              const size_t j) const {
        return mData[i * yDim + j];
    }
    template <int dimen = d>
    typename std::enable_if<(dimen == 3), T>::type &operator()(const size_t i, const size_t j,
                                                               const size_t k) {
        return mData[zDim * (yDim * i + j) + k];
    }
    template <int dimen = d>
    typename std::enable_if<(dimen == 3), T>::type operator()(const size_t i, const size_t j,
                                                              const size_t k) const {
        return mData[zDim * (yDim * i + j) + k];
    }

    // /*************************************************************************************************
    //  *                                         Resize Array
    //  *************************************************************************************************/
    // Example:   A.resize(10);
    template <int dimen = d>
    typename std::enable_if<(dimen == 1), void>::type resize(const size_t i) {
        xDim = i;
        allocate();
    }
    // Example:   A.resize(10,10);
    template <int dimen = d>
    typename std::enable_if<(dimen == 2), void>::type resize(const size_t i, const size_t j) {
        xDim = i, yDim = j;
        allocate();
    }
    // Example:   A.resize(10,10,10);
    template <int dimen = d>
    typename std::enable_if<(dimen == 3), void>::type resize(const size_t i, const size_t j,
                                                             const size_t k) {
        xDim = i, yDim = j, zDim = k;
        allocate();
    }

    template <class U>
    void resize(const Array<d, U> &A) {
        if (dim == A.dim) {
            xDim = A.xDim, yDim = A.yDim, zDim = A.zDim;
            allocate();
        }
    }

    size_t numGridX() const { return xDim; }
    size_t numGridY() const { return yDim; }
    size_t numGridZ() const { return zDim; }
    size_t totalSize() const { return sizeArray; }
    size_t dimension() const { return dim; }

    /*************************************************************************************************
     *                                     Operator overloading
     *************************************************************************************************/
    // A += B means A=A+B
    template <class U>
    Array &operator+=(const Array<d, U> &);

    // A -= B means A=A-B
    template <class U>
    Array &operator-=(const Array<d, U> &);

    // A *= B means A=A*B, elementwise
    template <class U>
    Array &operator*=(const Array<d, U> &);

    // A *= b means A=A*b, b is a number
    template <class U>
    Array &operator*=(U);

    // A /= b means A=A/b, b is a number
    template <class U>
    Array &operator/=(U);

    // A ^= b means A=A^b, b is a number
    template <class U>
    Array &operator^=(U);

    /*************************************************************************************************
     *                                       Helper functions
     *************************************************************************************************/

    template <class U>
    void abs(Array<d, U> &out) const;

    template <class U>
    void absSquare(Array<d, U> &out) const;

    template <class U>
    void square(Array<d, U> &out) const;

    template <class U>
    void sqrt(Array<d, U> &out) const;

    template <class U>
    void power(const double a, Array<d, U> &out) const;

    void fill(double a) {
        for (size_t i = 0; i < sizeArray; i++) {
            mData[i] = a;
        }
    }

    /* *************************************************************************************************
     *                                      FOR COMPLEX TYPE ARRAY
     *****************************************************************************************************/

    template <class U = T,
              typename = typename std::enable_if<std::is_same<U, dComplex>::value>::type>
    Array conjugate() const {
        Array temp = *this;
        for (size_t i = 0; i < sizeArray; i++) {
            temp.mData[i] = std::conj(mData[i]);
        }
        return (temp);
    }

    /*************************************************************************************************
     *                                    Friend Helper functions
     *************************************************************************************************/
    // Example:: C=A+B, addition(A,B,C)
    template <int dd, class U, class V, class W>
    friend void addition(Array<dd, U> &A, Array<dd, V> &B, Array<dd, W> &C);

    // Example:: subtraction(A,B,C) means C=A-B
    template <int dd, class U, class V, class W>
    friend void subtraction(Array<dd, U> &A, Array<dd, V> &B, Array<dd, W> &C);

    // Example:: multiplication(A,B,C) means C=A*B, elementwise
    template <int dd, class U, class V, class W>
    friend void multiplication(Array<dd, U> &A, Array<dd, V> &B, Array<dd, W> &C);

    // Example:: multiplication(A,b,C) means C=A*b, elementwise
    template <int dd, class U, class v, class W>
    friend void multiplication(Array<dd, U> &A, v b, Array<dd, W> &C);

    // Example:: multiplication(a,B,C) means C=a*B, elementwise
    template <int dd, class u, class V, class W>
    friend void multiplication(u a, Array<dd, V> B, Array<dd, W> &C);

    // Example:: A=power(B,c) means A=B^c
    template <int dd, class U, class V>
    friend Array<dd, U> power(const Array<dd, U> &A, const V p);
};

/*************************************************************************************************
 *                              Array Member  Functions definations
 *************************************************************************************************/

//
template <int d, class T>
template <class U>
Array<d, T> &Array<d, T>::operator+=(const Array<d, U> &that) {
    if (xDim == that.xDim && yDim == that.yDim && zDim == that.zDim) {
        for (size_t i = 0; i < sizeArray; i++) {
            mData[i] += that.mData[i];
        }
        return *this;
    } else {
        std::cerr << "Addition:: Dimension mismatch\n";
        exit(EXIT_FAILURE);
    }
}

template <int d, class T>
template <class U>
Array<d, T> &Array<d, T>::operator-=(const Array<d, U> &that) {
    if (xDim == that.xDim && yDim == that.yDim && zDim == that.zDim) {
        for (size_t i = 0; i < sizeArray; i++) {
            mData[i] -= that.mData[i];
        }
        return *this;
    } else {
        std::cerr << "Subtraction:: Dimension mismatch\n";
        exit(EXIT_FAILURE);
    }
}

template <int d = 1, class T = double>
Array<d, T> linspaceStep(double min, double max, double interval, bool endpoint = true);
template <int d = 1, class T = double>
Array<d, T> linspacePoint(double min, double max, size_t points, bool endpoint = true);

template <int d, class T>
template <class U>
Array<d, T> &Array<d, T>::operator*=(const Array<d, U> &that) {
    if (xDim == that.xDim && yDim == that.yDim && zDim == that.zDim) {
        for (size_t i = 0; i < sizeArray; i++) {
            mData[i] *= that.mData[i];
        }
        return *this;
    } else {
        std::cerr << "Multiplication:: Dimension mismatch\n";
        exit(EXIT_FAILURE);
    }
}

template <int d, class T>
template <class U>
Array<d, T> &Array<d, T>::operator*=(U b) {
    for (size_t i = 0; i < sizeArray; i++) {
        mData[i] *= b;
    }
    return *this;
}

template <int d, class T>
template <class U>
Array<d, T> &Array<d, T>::operator/=(U b) {
    for (size_t i = 0; i < sizeArray; i++) {
        mData[i] /= b;
    }
    return *this;
}

template <int d, class T>
template <class U>
Array<d, T> &Array<d, T>::operator^=(U b) {
    for (size_t i = 0; i < sizeArray; i++) {
        mData[i] = std::pow(mData[i], b);
    }
    return *this;
}

template <int d, class T>
template <class U>
void Array<d, T>::abs(Array<d, U> &out) const {
    out.resize(*this);
    for (size_t i = 0; i < sizeArray; i++) {
        out.mData[i] = std::abs(mData[i]);
    }
}

template <int d, class T>
template <class U>
void Array<d, T>::absSquare(Array<d, U> &out) const {
    out.resize(*this);
    for (size_t i = 0; i < sizeArray; i++) {
        out.mData[i] = std::norm(mData[i]);
    }
}

template <int d, class T>
template <class U>
void Array<d, T>::square(Array<d, U> &out) const {
    out.resize(*this);
    for (size_t i = 0; i < sizeArray; i++) {
        out.mData[i] = mData[i] * mData[i];
    }
}

template <int d, class T>
template <class U>
void Array<d, T>::sqrt(Array<d, U> &out) const {
    out.resize(*this);
    for (size_t i = 0; i < sizeArray; i++) {
        out.mData[i] = std::sqrt(mData[i]);
    }
}

template <int d, class T>
template <class U>
void Array<d, T>::power(const double a, Array<d, U> &out) const {
    out.resize(*this);
    for (size_t i = 0; i < sizeArray; i++) {
        out.mData[i] = std::pow(mData[i], a);
    }
}

// Example:: addition(A,B,C) means C=A+B
template <int d, class U, class V, class W>
void addition(Array<d, U> &A, Array<d, V> &B, Array<d, W> &C) {
    if (A.xDim == B.xDim && A.yDim == B.yDim && A.zDim == B.zDim) {
        C.resize(A);
        for (size_t i = 0; i < A.sizeArray; i++) {
            C.mData[i] = A.mData[i] + B.mData[i];
        }
    } else {
        std::cerr << "Addition:: Dimension mismatch\n";
        exit(EXIT_FAILURE);
    }
}

// Example:: subtraction(A,B,C) means C=A-B
template <int d, class U, class V, class W>
void subtraction(Array<d, U> &A, Array<d, V> &B, Array<d, W> &C) {
    if (A.xDim == B.xDim && A.yDim == B.yDim && A.zDim == B.zDim) {
        C.resize(A);
        for (size_t i = 0; i < A.sizeArray; i++) {
            C.mData[i] = A.mData[i] - B.mData[i];
        }
    } else {
        std::cerr << "Subtraction:: Dimension mismatch\n";
        exit(EXIT_FAILURE);
    }
}

// Example:: multiplication(A,B,C) means C=A*B, elementwise
template <int d, class U, class V, class W>
void multiplication(Array<d, U> &A, Array<d, V> &B, Array<d, W> &C) {
    if (A.xDim == B.xDim && A.yDim == B.yDim && A.zDim == B.zDim) {
        C.resize(A);
        for (size_t i = 0; i < A.sizeArray; i++) {
            C.mData[i] = A.mData[i] * B.mData[i];
        }
    } else {
        std::cerr << "Multiplication:: Dimension mismatch\n";
        exit(EXIT_FAILURE);
    }
}

// Example:: multiplication(A,b,C) means C=A*b, elementwise
template <int d, class U, class v, class W>
void multiplication(Array<d, U> &A, v b, Array<d, W> &C) {
    C.resize(A);
    for (size_t i = 0; i < A.sizeArray; i++) {
        C.mData[i] = A.mData[i] * b;
    }
}

// Example:: multiplication(a,B,C) means C=a*B, elementwise
template <int d, class u, class V, class W>
void multiplication(u a, Array<d, V> B, Array<d, W> &C) {
    C.resize(B);
    for (size_t i = 0; i < B.sizeArray; i++) {
        C.mData[i] = a * B.mData[i];
    }
}

//

template <int d, class U, class V>
Array<d, U> power(const Array<d, U> &A, const V p) {
    Array<d, U> C;
    C.resize(A);
    for (size_t i = 0; i < C.sizeArray; i++) {
        C.mData[i] = std::pow(A.mData[i], p);
    }

    return C;
}

//
template <int d, class T>
Array<d, T> linspaceStep(double minX, double maxX, double stepSize, bool endPoint) {
    size_t l = static_cast<int>(round((maxX - minX) / stepSize));
    if (std::abs(minX + l * stepSize - maxX) < std::abs(stepSize / 1000.0) &&
        stepSize < (maxX - minX)) {
        if (endPoint == true) l++;
        Array<1, double> A(l);
        // double value = minX;
        for (size_t i = 0; i < l; ++i) {
            // A(i)=value;
            // value+=stepSize;
            A(i) = minX + double(i) * stepSize;
        }
        return (A);
    } else {
        std::cerr << "LinespaceStep :: Give proper step size or range\n";
        exit(EXIT_FAILURE);
    }
}

template <int d, class T>
Array<d, T> linspacePoint(double minX, double maxX, size_t points, bool endPoint) {
    if (points == 0 || (points == 1 && endPoint)) {
        std::cerr << "LinespacePoint :: Give proper number of points\n";
        exit(EXIT_FAILURE);
    }
    size_t q = (endPoint) ? (points - 1) : points;

    double dx = (maxX - minX) / q;
    Array<1, double> A(points);
    for (size_t i = 0; i < points; i++) {
        A(i) = minX + int(i) * dx;
    }
    return (A);
}