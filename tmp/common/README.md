# common
#### Python like `print` function and Execution time

```c++
print(a);
print(a,b);
print(a,b,c,d,e,f);

// a,b are type double, float, int, complex
```

```c++
ExecutionTime<> T("Main program");//  it will print total time (second) untill it is destroyed
ExecutionTime<milliseconds> T("Main program");
```



Complex data type

```c++
using dComplex = std::complex<double>;
```



### Array 

##### Array initialize

```c++
Array<1,double> A(n); // 1D Array of length n, datatype double
Array<1,dComplex> B(n); // 1D Array of length n, datatype complex double
Array<1,double> C; // 1D Array without initializing size

Array<2,double> A(nx,ny); // 2D Array of length nx and ny, datatype double
Array<2,double> C; // 2D Array without initializing size

Array<3,double> A(nx,ny,nz); // 3D Array of length nx and ny, datatype double

Array<1,double> D = A; // initialize D from A with coping the data values
Array<1,double> D(A); // initialize D from A with coping the data values
```

##### Resize

```c++
Array<1,double> A;
Array<2,double> B;
A.resize(n); // resize 1D array
B.resize(nx,ny); // resize 2D array

Array<2,double> C(nx,ny);
B.resize(C); // B will be resized with the shape of C, no data will be copied
```

##### Data operation

```c++
Array<1,double> A(5);
A(0)=5.5;
A(1)=2.6;
.
.
A(4)=-56;

Array<1,dComplex> B(5);
B(0)=dComplex(0,-6);
B(1)=dComplex(2,-3);
B(2)=2; // imaginary part will be zero


Array<3,double> C(5,5,5);
for(size_t i=0; i< 5; i++){
    for(size_t j=0; j<5; j++){
        for(size_t k=0; k<5; k++)
            C(i,j,k)=sin(i)+sin(j)+sin(k);
    }
}

size_t i2 = 10;
double a= 5-i2; // Never write "-" before size_t type
//either use 
double a= 5-(i2);

///////////////////////////////////////////////////////////
Array<3,double> Test(5,4,15);
int n1 = Test.numGridX(); // 5
int n2 = Test.numGridY(); // 4
int n3 = Test.numGridZ(); // 15
int tot = Test.totalSize(); // 5x4x15
int d = Test.dimension(); // 3
```

##### Member functions

```c++
Array<2,double> A(nx,ny);
Array<2,double> B(nx,ny);

A += B; // A = A+B
A -= B; // A = A-B
A *= B; // A(i) = A(i)*B(i) for all elements
A ^= 3; // A(i) = A(i)^3 for all elements
A /= 3; // A(i) = A(i)/3 for all elements
A *= 4; // A(i) = A(i)*4 for all elements

A.fill(b); // A(i)=b for all elements
Array<2,double> C;
A.abs(C); // C(i) = |A(i)| for all elements
A.absSquare(C); // C(i) = |A(i)|^2 for all elements
A.square(C); // C(i) = A(i)^2 for all elements
A.power(a,C); // C(i) = |A(i)|^a for all elements    
```

##### Friend functions

```c++
Array<2,double> A(nx,ny);
Array<2,double> B(nx,ny);
Array<2,double> C;

addition(A,B,C); // Example:: C=A+B
subtraction(A,B,C); // Example:: C=A-B
multiplication(A,B,C); // Example:: C=A*B, elementwis
multiplication(A,b,C); // Example::  C=A*b, elementwise
multiplication(a,B,C); // Example:: C=a*B, elementwise
A=power(B,c); // Example::  means A=B^c 
```

#### Extra functions

```c++
Array<1,double> X = linspaceStep(-10,10,0.5,true);
Array<1,double> Y = linspacePoint(0,10,100,true);
```

# Calculus

```c++
Array<1,double> F(nx);
Array<1,double> X(nx);
Array<1,double> DF;
derivativeFirst(F,X,Df); // F -> 1D

Array<2,double> F(nx,ny);
Array<1,double> X(nx), Y(ny);
Array<2,double> DFx, DFy;
derivativeFirstX(F,X,Y,DFx); // F -> 2D
derivativeFirstY(F,X,Y,DFy); // F -> 2D

derivativeFirstX(F,X,Y,Z,Dfx); // F -> 3D
derivativeFirstY(F,X,Y,Z,Dfy); // F -> 3D
derivativeFirstZ(F,X,Y,Z,Dfz); // F -> 3D

derivativeSecond(F,X,DDf); // F -> 1D

derivativeSecondX(F,X,Y,DDfx); // F -> 2D
derivativeSecondY(F,X,Y,DDfy); // F -> 2D

double res = integrationSimp(F,X); // F -> 1D
double res = integrationSimp(F,X,Y); // F -> 2D
double res = integrationSimp(F,X,Y,Z); // F -> 3D
```

##### Poisson Equation

```c++
// Boundary condition for Poisson equation solving
enum boundaryCondition { Dirichlet, Neumann, Periodic };

// For solving Poisson equation using FFT in 2D.
// For all boundary condition, here dx=L/(N-1), where N is total points.
void solvePoisson(Array<2, double> &Phi, const Array<2, double> &RHS, double dx, double dy,
                  boundaryCondition bdc);

void solvePoisson(Array<3, double> &Phi, const Array<3, double> &RHS, double dx, double dy,
                  double dz, boundaryCondition bdc);
```

