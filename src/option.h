#pragma once

// For parallel OpenMP
#define NUMBER_OF_THREADS 16

/*************************************************************************************************
 *                               Choose the options for your code
 *************************************************************************************************/

#define NO_OF_COMPONENT 1  // Number of component in BEC, either 1 or 2

#define DIPOLAR_BEC 1  // Are the condensates Dipolar? 3=Both, 1=BEC A, 2=BEC B, 0 = None

#define GENERATE_GROUND_STATE false  // Set "true" if you want to generate ground state
#define CONVERGENCE_CONDITION true // Set convergence condition for solving ground state

#if DIPOLAR_BEC
#define MAGENETIC 1
#define ELECTRIC 2
#define DIPOLAR_TYPE MAGENETIC  // MAGENETIC or ELECTRIC
#define KSPACE true             // Do you need momentum K-space ?
#endif

#define FREQUENCY_INPUT_BY_VALUE false  // true for omega_x, omega_y, omega_z input value and
// false for lamdda_x, lambda_y, lambda_y and frequancy input value

#define ENABLE_HARMONIC_TRAP true
#define USE_DEFAULT_TRIAL_WAVEFUNCTION true

/*********************************************************************
                Add LHY correction
**********************************************************************/
#define LHY_CORRECTION_NON_DIPOLAR false  // for non dipolar
#define LHY_CORRECTION_DIPOLAR true       // for dipolar

/*********************************************************************
              Rotating BEC having axis along Z-direction
**********************************************************************/
#define ROTATING_BEC 1  // 3=Both, 1=BEC A, 2=BEC B, 0 = None

/*********************************************************************
                           Extra potentials
**********************************************************************/
#define OPTICAL_LATTICE_POTENTIAL false
#define DOUBLE_WELL_POTENTIAL false
#define JOSEPHSON_JUNCTION false  // enable josephson junction during dynamics ?

/*********************************************************************
           Apply Magnetic field gradient along z-direction
**********************************************************************/
#define APPLY_MAGNETIC_FIELD_GRADIENT false
#if APPLY_MAGNETIC_FIELD_GRADIENT
#if DIPOLAR_BEC == 1
#define MAGNETIC_FIELD_GRADIENT 1  // for 1st component
#elif DIPOLAR_BEC == 2
#define MAGNETIC_FIELD_GRADIENT 2  // for 2nd component
#elif DIPOLAR_BEC == 3
#define MAGNETIC_FIELD_GRADIENT 3  // for both component
#endif
#endif

/*********************************************************************
       Dissipative system (phenomenological damping)
**********************************************************************/
#define DISSIPATIVE_SYSTEM false

/*********************************************************************
                             Safet check
**********************************************************************/
#define CHECK_IS_NORM_NON_ZERO false  // Check the normalization const,
#define EXIT_ON_ZERO_NORM_CONSTANT false

/*************************************************************************************************
 *                                 Change carefully
 *************************************************************************************************/

#if GENERATE_GROUND_STATE
#define REAL_TIME_PROPAGATION false
#define IMAGINARY_TIME_PROPAGATION true
#undef JOSEPHSON_JUNCTION
#else
#define REAL_TIME_PROPAGATION true
#define IMAGINARY_TIME_PROPAGATION false
#define STUDY_BEC_DYNAMICS true  //  Set "true" if you want to study real time dynamics
#endif

#define READ_GROUND_STATE_FROM_FILE true  // Are you reading initial state from data file?

#if (NO_OF_COMPONENT == 1 || NO_OF_COMPONENT == 2)
#if NO_OF_COMPONENT == 1
#if DIPOLAR_BEC > 1
#warning "Check DIPLAR_BEC index. set to 1"
#undef DIPOLAR_BEC
#define DIPOLAR_BEC 1
#endif
#endif
#else
#error "Set number of component properly. 1 or 2"
#endif
