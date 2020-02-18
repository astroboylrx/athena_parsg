#ifndef PARTICLE_H
#define PARTICLE_H
#include "../copyright.h"
/*============================================================================*/
/*! \file particle.h
 *  \brief Global variables for all functions in in the src/particles
 *   directory.								      */
/*============================================================================*/

#include <stdio.h>
#include <stdarg.h>
#include "../athena.h"
#include "../defs.h"

#include "../config.h"

#ifdef MAIN_C

/*----------------------------------------------------------------------------*/
#ifdef PARTICLES

/*---------------------------- Particle Properties ---------------------------*/
int npartypes;               /*!< number of particle types */
Grain_Property *grproperty;  /*!< array of particle properties of all types */

/*--------------------------- grid limit quantities -----------------------==-*/
/* left and right limit of grid indices */
int ilp,iup, jlp,jup, klp,kup;
/* left and right limit of grid boundary */
Real x1lpar, x1upar, x2lpar, x2upar, x3lpar, x3upar;

/*----------------- Quantities for Stopping time calculation -----------------*/
/*! \var Real *tstop0
 *  \brief Array of particle stopping time (for tstop=const) for each particle
 *  type */
Real *tstop0;
/*! \var Real *grrhoa
 *  \brief an array of particle solid density times particle size in
 *  normalized unit */
Real *grrhoa;
/*! \var Real alamcoeff
 *  \brief coefficient for the calculation of a/lambda */
Real alamcoeff;


/*! \var int ncell
 *  \brief number of neighbouring cells involved in 1D interpolation */
int ncell;

/* Flag to determine whether or not to employ outflow boundaries in z */
int zbc_out;
/* Threshold stiffness ensured by reducing dt */
Real stiff_thresh;

#ifdef PARTICLE_SELF_GRAVITY
/* function pointer to particle self-gravity, set at runtime */
VDFun_t ParticleSelfGrav;

/* Flag to determine whether to bin particle mass into grid density */
int distribute_mass;
#endif

#ifdef SHEARING_BOX
/*! \var Real vshear
 *  \brief Shear velocity */
Real vshear;
#endif

#endif /* PARTICLES */

#else /* MAIN_C */

/*----------------------------------------------------------------------------*/
#ifdef PARTICLES

/*---------------------------- Particle Properties ---------------------------*/
extern int npartypes;               /*!< number of particle types */
extern Grain_Property *grproperty;  /*!< array of particle properties of all types */

/*--------------------------- grid limit quantities -----------------------==-*/
/* left and right limit of grid indices */
extern int ilp,iup, jlp,jup, klp,kup;
/* left and right limit of grid boundary */
extern Real x1lpar, x1upar, x2lpar, x2upar, x3lpar, x3upar;

/*----------------- Quantities for Stopping time calculation -----------------*/
/*! \var Real *tstop0
 *  \brief Array of particle stopping time (for tstop=const) for each particle
 *  type */
extern Real *tstop0;
/*! \var Real *grrhoa
 *  \brief an array of particle solid density times particle size in
 *  normalized unit */
extern Real *grrhoa;
/*! \var Real alamcoeff
 *  \brief coefficient for the calculation of a/lambda */
extern Real alamcoeff;


/*! \var int ncell
 *  \brief number of neighbouring cells involved in 1D interpolation */
extern int ncell;

/* Flag to determine whether or not to employ outflow boundaries in z */
extern int zbc_out;
/* Threshold stiffness ensured by reducing dt */
extern Real stiff_thresh;

#ifdef PARTICLE_SELF_GRAVITY
/* function pointer to particle self-gravity, set at runtime */
extern VDFun_t ParticleSelfGrav;

/* Flag to determine whether to bin particle mass into grid density */
extern int distribute_mass;
#endif

#ifdef SHEARING_BOX
/*! \var Real vshear
 *  \brief Shear velocity */
extern Real vshear;
#endif

#endif /* PARTICLES */

#endif /* MAIN_C */
#endif /* PARTICLE_H */
