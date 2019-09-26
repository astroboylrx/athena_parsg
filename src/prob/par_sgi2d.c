#include "copyright.h"
/*============================================================================*/
/*! \file par_sgi2d.c
 *  \brief Problem generator for a coupled system of dust-gas with dust
 *   self-gravity on the uniform density background derived from TI14.
 *
 * PURPOSE: Problem generator for a coupled system of dust-gas dust
 *   self-gravity on the uniform density background derived from TI14.
 *   This code works in 2D ONLY. Isothermal eos is assumed.
 *   MPI domain decomposition in x is allowed, but not in z.
 *
 * Perturbation modes:
 *  - ipert = 0: multi-nsh equilibrium
 * -  ipert = 1: white noise within the entire grid
 * -  ipert = 2: non-nsh velocity*
 *
 *  Must be configured using --enable-shearing-box and --with-eos=isothermal.
 *  FARGO is recommended.
 *
 * Reference:
 *   Takahashi & Inutsuka 2014                                                */
/*============================================================================*/

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "defs.h"
#include "athena.h"
#include "globals.h"
#include "prototypes.h"
#include "particles/particle.h"
#include "particles/prototypes.h"

#ifndef SHEARING_BOX
#error : The par_sgi2d problem requires shearing-box to be enabled.
#endif /* SHEARING_BOX */

#ifndef PARTICLES
#error : The par_sgi2d problem requires particles to be enabled.
#endif /* PARTICLES */

#ifndef ISOTHERMAL
#error : The par_sgi2d problem requires isothermal equation of state.
#endif /* ISOTHERMAL */

/*------------------------ filewide global variables -------------------------*/
/* flow properties */
Real vsc1,vsc2;
/* domain size variables */
Real x1min,x1max,x2min,x2max,Lx,Lz,Lg;
long Npar, Npar2;
/* eigen vector */
Real Rewx, Imwx, Rewy, Imwy, Rerhog, Imrhog, Reux, Imux, Reuy, Imuy;
/* perturbation variables */
Real amp, kx, kz, s;
int ipert, nwave;
/* output variables */
long ntrack;   /* number of tracer particles */
long nlis;     /* number of output particles for list output */
int mytype;    /* specific particle type for output */
Real dpar_thresh; /* threshold particle density */

/*==============================================================================
 * PRIVATE FUNCTION PROTOTYPES:
 * ran2()            - random number generator
 * Normal()          - normal distribution generator
 * Erf()             - error function
 * MultiNSH()        - multiple component NSH equilibrium solver
 * ShearingBoxPot()  - shearing box tidal gravitational potential
 * hst_rho_Vx_dVy()  - total Reynolds stress for history dump
 * property_???()    - particle property selection function
 *============================================================================*/
double ran2(long int *idum);
double Normal(long int *idum);
Real Erf(Real z);

void MultiNSH(int n, Real *tstop, Real *mratio, Real etavk,
              Real *uxNSH, Real *uyNSH,  Real *wxNSH, Real *wyNSH);
static Real hst_rho_Vx_dVy(const GridS *pG,const int i,const int j,const int k);
static Real UnstratifiedDisk(const Real x1, const Real x2, const Real x3);
static Real VertGrav(const Real x1, const Real x2, const Real x3);
static void strat_ix2(GridS *pG);
static void strat_ox2(GridS *pG);

static int property_limit(const GrainS *gr, const GrainAux *grsub);
static int property_trace(const GrainS *gr, const GrainAux *grsub);
static int property_type(const GrainS *gr, const GrainAux *grsub);
static int property_dense(const GrainS *gr, const GrainAux *grsub);

extern Real expr_dpar(const GridS *pG, const int i, const int j, const int k);
extern Real expr_V1par(const GridS *pG, const int i, const int j, const int k);
extern Real expr_V2par(const GridS *pG, const int i, const int j, const int k);
extern Real expr_V3par(const GridS *pG, const int i, const int j, const int k);
extern Real expr_V2(const GridS *pG, const int i, const int j, const int k);
/* top and bottom of root Domain, shared with outputs, etc. */
static Real ztop, zbtm;
/* Total mass in grid */
static Real mass;
/* Apply a density floor - useful for large |z| regions */
static Real D_FLOOR = 1.e-8;

/*=========================== PUBLIC FUNCTIONS =================================
 *============================================================================*/
/*----------------------------------------------------------------------------*/
/* problem:   */

void problem(DomainS *pDomain)
{
    GridS *pGrid = pDomain->Grid;
    int i,j,js,ip,jp,tsmode;
    long p,q;
    Real ScaleHg;
    Real mratio, etavk;
    Real rho0,rhog,h,x1,x2,x3,t,x1l,x1u,x2l,x2u,x1p,x2p,x3p,zmin,zmax,dx2_1,b;
    Real dVol,mtot=0.0,my_mtot;
    long int iseed = myID_Comm_world; /* Initialize on the first call to ran2 */

    if (pDomain->Nx[1] == 1) {
        ath_error("[par_sgi2d]: par_sgi2d only works for 2D problem.\n");
    }
    if (pDomain->Nx[2] > 1) {
        ath_error("[par_sgi2d]: par_sgi2d only works for 2D problem.\n");
    }
#ifdef MPI_PARALLEL
    int ierr;
    if (pDomain->NGrid[1] > 2) {
        ath_error(
                "[par_sgi2d]: The z-domain can not be decomposed into more than 2 grids\n");
    }
#endif
#ifdef PARTICLE_SELF_GRAVITY
    four_pi_G_par = par_getd_def("problem","four_pi_G_par",1.0);
#endif

    /* Initialize boxsize */
    x1min = par_getd("domain1","x1min");
    x1max = par_getd("domain1","x1max");
    Lx = x1max - x1min;

    x2min = par_getd("domain1","x2min");
    x2max = par_getd("domain1","x2max");
    Lz = x2max - x2min;

    Lg = nghost*pGrid->dx2; /* size of the ghost zone */

    js = pGrid->js;

    /* Initialize boxsize */
    ztop = x2max;
    zbtm = x2min;

    /* Read initial conditions */
    rho0 = 1.0;
    Omega_0 = par_getd("problem","omega");
    amp = par_getd_def("problem","amp",0.0);
    nwave = par_getd_def("problem","nwave",1);
    qshear = par_getd_def("problem","qshear",1.5);
    ipert = par_geti_def("problem","ipert",2);
    vsc1 = par_getd_def("problem","vsc1",0.0); /* in unit of iso_sound (N.B.!) */
    vsc2 = par_getd_def("problem","vsc2",0.0);
    mratio = par_getd_def("problem","mratio",1.0);

    vsc1 = vsc1 * Iso_csound;
    vsc2 = vsc2 * Iso_csound;

    ScaleHg = Iso_csound/Omega_0;

    /* RL: it turned out PARTICLE_SELF_GRAVITY_ON_GAS only works if dust-to-gas ratio is 1.0.
     * Since the hydrodynamic part uses the stress tensor of gravitation field to calculate flux-correction,
     * where gas density should be eliminated using Poisson equation. But here we apply particle
     * self-gravity to gas instead of its own self-gravity.
     * Thus when dust-to-gas ratio is not 1.0, everything goes wrong.
     */


#ifdef PARTICLE_SELF_GRAVITY_ON_GAS
#ifndef PARTICLE_SELF_GRAVITY
    ath_error("[par_sgi2d]: PARTICLE_SELF_GRAVITY_ON_GAS requires PARTICLE_SELF_GRAVITY\n");
#endif
    four_pi_G = four_pi_G_par;
    grav_mean_rho = 1.0;
#endif

    /* particle number */
    if (npartypes != 1) {
        ath_error("[par_sgi2d]: This test only allows ONE particle species!\n");
    }
    Npar  = (long)(par_geti("particle","parnumgrid"));
    Npar2 = SQR(Npar);

    pGrid->nparticle = Npar2 * pGrid->Nx[0] * pGrid->Nx[1];
    grproperty[0].num = pGrid->nparticle;

    if (pGrid->nparticle+2 > pGrid->arrsize) {
        particle_realloc(pGrid, pGrid->nparticle + 2);
    }

    /* particle stopping time */
    tstop0[0] = par_getd("problem","tstop"); /* in code unit */

#ifdef FEEDBACK
    mratio = par_getd_def("problem","mratio",0.0); /* total mass fraction */
    if (mratio < 0.0) {
        ath_error("[par_sgi2d]: mratio must be positive!\n");
    }
#else
    mratio = 0.0;
#endif

    //amp = amp * mratio; // RL: not necessary

    if (ipert == 2) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100
        /*
        Rewx = +1.6825440675e-17 * amp * mratio;
        Imwx = +2.4802076698e-03 * amp * mratio;
        Rewy = +9.2784939546e-17 * amp * mratio;
        Imwy = -1.2555559944e-02 * amp * mratio;
      Rerhog = +2.4850927045e-03 * amp * mratio;
      Imrhog = -1.6658492028e-17 * amp * mratio;
        Reux = -9.3455085050e-19 * amp * mratio;
        Imux = +6.1635459858e-06 * amp * mratio;
        Reuy = +9.1853361081e-17 * amp * mratio;
        Imuy = -1.2493861943e-02 * amp * mratio;
        s = +4.9629313344e-02; // -2.7693764675e-16j
        //*/
        //
        Rewx = +8.0693440922e-20 * amp * mratio;
        Imwx = +2.4814655941e-03 * amp * mratio;
        Rewy = -1.1385632082e-17 * amp * mratio;
        Imwy = -1.2561959454e-02 * amp * mratio;
      Rerhog = +2.4876079058e-03 * amp * mratio;
      Imrhog = +1.8156269049e-18 * amp * mratio;
        Reux = -5.4680355411e-19 * amp * mratio;
        Imux = +6.1729134298e-06 * amp * mratio;
        Reuy = -1.2807371299e-17 * amp * mratio;
        Imuy = -1.2500230316e-02 * amp * mratio;
        s = +4.9629313344e-02; // -2.7693764675e-16j
        //*/
        tstop0[0] = 0.1;
        mratio = 1.0;
    }

    // new calculations with mpmath for better precision
    // the oscillation of the lowest perturbation does not go away
    // though it still decrease with increasing resolution
    if (ipert == 2) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.4

        Rewx = -0.00000000000000000000e+00 * amp * mratio;
        Imwx = +3.15947618747362346872e-03 * amp * mratio;
        Rewy = -0.00000000000000000000e+00 * amp * mratio;
        Imwy = -1.60188152103039639640e-02 * amp * mratio;
      Rerhog = +4.02650604781582162339e-03 * amp * mratio;
      Imrhog = -0.00000000000000000000e+00 * amp * mratio;
        Reux = -0.00000000000000000000e+00 * amp * mratio;
        Imux = +1.27216499767926207273e-05 * amp * mratio;
        Reuy = -0.00000000000000000000e+00 * amp * mratio;
        Imuy = -1.59403410762549643809e-02 * amp * mratio;
        s = +4.96289358987951206847e-02; // -0.00000000000000000000e+00j
        tstop0[0] = 0.1;
        mratio = 1.0;
    }

    if (ipert == 3) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        //
        Rewx = +4.3248966766e-16 * amp * mratio;
        Imwx = +2.4985449147e-04 * amp * mratio;
        Rewy = +2.1533097626e-14 * amp * mratio;
        Imwy = -1.2525098549e-02 * amp * mratio;
      Rerhog = +2.4911816318e-03 * amp * mratio;
      Imrhog = -4.3034531484e-15 * amp * mratio;
        Reux = -6.8790079398e-19 * amp * mratio;
        Imux = +6.2243291974e-07 * amp * mratio;
        Reuy = +2.1534832627e-14 * amp * mratio;
        Imuy = -1.2524475484e-02 * amp * mratio;
        s = +4.9996244258e-03; // -7.9869654406e-15j
        //*/

        /*
        Rewx = +2.6179543140e-16 * amp * mratio;
        Imwx = +2.4998121700e-04 * amp * mratio;
        Rewy = +1.2951784747e-14 * amp * mratio;
        Imwy = -1.2531482763e-02 * amp * mratio;
      Rerhog = +2.4937030110e-03 * amp * mratio;
      Imrhog = -2.5968632043e-15 * amp * mratio;
        Reux = +2.1593268814e-18 * amp * mratio;
        Imux = +6.2337891350e-07 * amp * mratio;
        Reuy = +1.2953519749e-14 * amp * mratio;
        Imuy = -1.2530859384e-02 * amp * mratio;
        s = +4.9996244252e-03; // -4.8166881181e-15j
        //*/
        tstop0[0] = 0.01;
        mratio = 1.0;
    }

    if (ipert == 4) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        Rewx = -7.6163914011e-17 * amp * mratio;
        Imwx = +4.4966684129e-04 * amp * mratio;
        Rewy = -4.4865792893e-16 * amp * mratio;
        Imwy = -2.2751519235e-02 * amp * mratio;
      Rerhog = +2.4937453265e-04 * amp * mratio;
      Imrhog = +4.8956704920e-17 * amp * mratio;
        Reux = -1.7303400594e-18 * amp * mratio;
        Imux = +1.1213545846e-08 * amp * mratio;
        Reuy = -4.4084763616e-16 * amp * mratio;
        Imuy = -2.2731082013e-02 * amp * mratio;
        s = +8.9933369791e-04; // +1.3400212045e-16j
        tstop0[0] = 0.1;
        mratio = 0.1;
    }

    if (ipert == 5) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        Rewx = +8.2824239999e-18 * amp * mratio;
        Imwx = +1.1436787675e-03 * amp * mratio;
        Rewy = +1.9170271995e-18 * amp * mratio;
        Imwy = -1.9278964961e-02 * amp * mratio;
      Rerhog = +7.4801213598e-04 * amp * mratio;
      Imrhog = -1.1001081122e-18 * amp * mratio;
        Reux = +7.3777486192e-19 * amp * mratio;
        Imux = +2.5664567934e-07 * amp * mratio;
        Reuy = +1.7599270951e-18 * amp * mratio;
        Imuy = -1.9235010388e-02 * amp * mratio;
        s = +6.8620727223e-03; // -5.3324287259e-17j
        tstop0[0] = 0.1;
        mratio = 0.3;
    }

    if (ipert == 6) { // RL: this is dust only case -- dust self-gravity only affects dust
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100
        
        Rewx = +6.6910768068e-18 * amp * mratio;
        Imwx = +2.4814960044e-03 * amp * mratio;
        Rewy = +3.4932122175e-17 * amp * mratio;
        Imwy = -1.2530865114e-02 * amp * mratio;
      Rerhog = -6.1424285248e-06 * amp * mratio;
      Imrhog = -1.1321324858e-17 * amp * mratio;
        Reux = -3.5847589829e-18 * amp * mratio;
        Imux = -1.5242411823e-08 * amp * mratio;
        Reuy = +3.4008846170e-17 * amp * mratio;
        Imuy = -1.2468980899e-02 * amp * mratio;
        s = +4.9629920934e-02; // -1.5024977530e-16j
        tstop0[0] = 0.1;
        mratio = 1.0;
    }

    if (ipert == 7) { // RL: this is dust only case -- dust self-gravity only affects dust
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        Rewx = +3.9349726166e-17 * amp * mratio;
        Imwx = +1.1523417938e-03 * amp * mratio;
        Rewy = +2.0373773246e-16 * amp * mratio;
        Imwy = -1.9231289370e-02 * amp * mratio;
      Rerhog = -1.7457548549e-03 * amp * mratio;
      Imrhog = -2.6743806773e-17 * amp * mratio;
        Reux = -1.5593303767e-18 * amp * mratio;
        Imux = -6.0351188432e-07 * amp * mratio;
        Reuy = +2.0372127934e-16 * amp * mratio;
        Imuy = -1.9186968892e-02 * amp * mratio;
        s = +6.9140508807e-03; // -2.3576082266e-16j
        tstop0[0] = 0.1;
        mratio = 0.3;
    }

    if (ipert == 8) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100, four_pi_G_par = 0.8521
        
        Rewx = +8.1369899139e-18 * amp * mratio;
        Imwx = +4.1081457116e-04 * amp * mratio;
        Rewy = +1.8904946579e-18 * amp * mratio;
        Imwy = -1.9248086016e-02 * amp * mratio;
      Rerhog = +2.6863820207e-04 * amp * mratio;
      Imrhog = -9.0227577161e-19 * amp * mratio;
        Reux = +2.5871705723e-19 * amp * mratio;
        Imux = +3.3108146334e-08 * amp * mratio;
        Reuy = +1.7390192477e-18 * amp * mratio;
        Imuy = -1.9232289724e-02 * amp * mratio;
        s = +2.4648874690e-03; // -5.3134549560e-17j
        tstop0[0] = 0.1;
        mratio = 0.3;
    }

    if (ipert == 9) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100, four_pi_G_par = 0.9544

        Rewx = +2.3970435101e-15 * amp * mratio;
        Imwx = +3.0692855050e-05 * amp * mratio;
        Rewy = +1.1936158717e-13 * amp * mratio;
        Imwy = -2.2325387365e-02 * amp * mratio;
      Rerhog = +1.7189025493e-04 * amp * mratio;
      Imrhog = -1.3369287890e-14 * amp * mratio;
        Reux = +1.3236276488e-17 * amp * mratio;
        Imux = +6.3309631592e-10 * amp * mratio;
        Reuy = +1.1936332276e-13 * amp * mratio;
        Imuy = -2.2325250346e-02 * amp * mratio;

        s = +7.3662853383e-05; // -5.5468894166e-15j
        tstop0[0] = 0.01;
        mratio = 0.12;
    }

    if (ipert == 10) {
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        Rewx = -2.9619149101e-15 * amp * mratio;
        Imwx = +1.2406487444e-06 * amp * mratio;
        Rewy = -2.9651949832e-13 * amp * mratio;
        Imwy = -2.4875934707e-02 * amp * mratio;
      Rerhog = +1.2468827517e-05 * amp * mratio;
      Imrhog = +2.9800089949e-14 * amp * mratio;
        Reux = -8.5563671690e-19 * amp * mratio;
        Imux = +7.7336753209e-14 * amp * mratio;
        Reuy = -2.9652333825e-13 * amp * mratio;
        Imuy = -2.4875931621e-02 * amp * mratio;

        s = +1.2406485629e-07; // +2.9330499700e-16j
        tstop0[0] = 0.005;
        mratio = 0.005;
    }

    if (ipert == 11) { // RL: this is gas+dust case
        kx = nwave * 2*PI/Lx;  // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        Rewx = +2.1905354956e-17 * amp * mratio;
        Imwx = +2.4938425883e-03 * amp * mratio;
        Rewy = +9.7884481371e-17 * amp * mratio;
        Imwy = -1.2562267722e-02 * amp * mratio;
      Rerhog = +2.5000151533e-03 * amp * mratio;
      Imrhog = -1.9129106412e-17 * amp * mratio;
        Reux = +8.3278670621e-19 * amp * mratio;
        Imux = +6.2346442607e-06 * amp * mratio;
        Reuy = +9.6585225855e-17 * amp * mratio;
        Imuy = -1.2500232230e-02 * amp * mratio;

        s = +4.9876852617e-02; // -4.3720054947e-16j
        tstop0[0] = 0.1;
        mratio = 1.0;
    }

    if (ipert == 12) { // RL: this is gas+dust gas
        kx = nwave * 2*PI/Lx;  // numbers below from nwave=1, Lx=0.31415926, Lz=0.100

        Rewx = -1.0133298018e-16 * amp * mratio;
        Imwx = +1.1473962319e-03 * amp * mratio;
        Rewy = -4.9175557398e-16 * amp * mratio;
        Imwy = -1.9279121550e-02 * amp * mratio;
      Rerhog = +7.5044423202e-04 * amp * mratio;
      Imrhog = +6.4716513807e-17 * amp * mratio;
        Reux = -2.2025288442e-19 * amp * mratio;
        Imux = +2.5831706521e-07 * amp * mratio;
        Reuy = -4.9551389942e-16 * amp * mratio;
        Imuy = -1.9235024214e-02 * amp * mratio;

        s = +6.8843775089e-03; // +5.7984311710e-16j
        tstop0[0] = 0.1;
        mratio = 0.3;
    }

    if (ipert == 13) { // RL: this is dust only case -- dust self-gravity only affects dust
        kx = nwave * 2*PI/Lx; // numbers below from nwave=1, Lx=0.4

        Rewx = +2.3853839433e-16 * amp * mratio;
        Imwx = +1.4541284804e-03 * amp * mratio;
        Rewy = +1.1682631783e-15 * amp * mratio;
        Imwy = -2.4558004961e-02 * amp * mratio;
      Rerhog = +1.2107566573e-03 * amp * mratio;
      Imrhog = -1.9422676180e-16 * amp * mratio;
        Reux = -8.7789147175e-20 * amp * mratio;
        Imux = +5.2817872148e-07 * amp * mratio;
        Reuy = +1.1692284041e-15 * amp * mratio;
        Imuy = -2.4502126711e-02 * amp * mratio;

        s = +6.8524190269e-03; // -1.0730805443e-15j
        tstop0[0] = 0.1;
        mratio = 0.3;
    }


    // convert to line density
    grproperty[0].m = rho0 * mratio;
    ath_pout(0, "%d: m = %e; growth rate = %e\n", myID_Comm_world, grproperty[0].m, s);

    /* Now set initial conditions for the gas */
    for (j=pGrid->js; j<=pGrid->je; j++) {
        for (i=pGrid->is; i<=pGrid->ie; i++) {
            cc_pos(pGrid,i,j,pGrid->ks,&x1,&x2,&x3);

            rhog = Rerhog * cos(kx * x1) - Imrhog * sin(kx * x1);
            pGrid->U[pGrid->ks][j][i].d = rho0 + rhog;

            if (ipert == 1) {
                pGrid->U[pGrid->ks][j][i].M1 = 0.0;
                pGrid->U[pGrid->ks][j][i].M3 = 0.0;
            } else if (ipert >= 2) {
                pGrid->U[pGrid->ks][j][i].M1 = pGrid->U[pGrid->ks][j][i].d * (Reux * cos(kx * x1) - Imux * sin(kx * x1));
                pGrid->U[pGrid->ks][j][i].M3 = pGrid->U[pGrid->ks][j][i].d * (Reuy * cos(kx * x1) - Imuy * sin(kx * x1));
            }

            pGrid->U[pGrid->ks][j][i].M2 = 0.0;
#ifndef FARGO
            pGrid->U[pGrid->ks][j][i].M3 -= qshear*rhog*Omega_0*x1;
#endif
        }
    }

    /* Now set initial conditions for the particles */
    p = 0;
    x3p = 0.5*(pGrid->MinX[2]+pGrid->MaxX[2]);

    Lx = pGrid->Nx[0]*pGrid->dx1;
    Lz = pGrid->Nx[1]*pGrid->dx2;

    x1min = pGrid->MinX[0];
    x2min = pGrid->MinX[1];

    for (j=pGrid->js; j<=pGrid->je; j++)
    {
        x2l = pGrid->MinX[1] + (j-pGrid->js)*pGrid->dx2;
        x2u = pGrid->MinX[1] + (j-pGrid->js+1.0)*pGrid->dx2;
        for (i=pGrid->is; i<=pGrid->ie; i++)
        {
            x1l = pGrid->MinX[0] + (i-pGrid->is)*pGrid->dx1;
            x1u = pGrid->MinX[0] + (i-pGrid->is+1.0)*pGrid->dx1;
            for (ip=0;ip<Npar;ip++)
            {
                x1p = x1l+pGrid->dx1/Npar*(ip+0.5);

                for (jp=0;jp<Npar;jp++)
                {
                    x2p = x2l+pGrid->dx2/Npar*(jp+0.5);

                    pGrid->particle[p].property = 0;
                    pGrid->particle[p].x1 = x1p - amp * sin(kx * x1p) / kx;// + amp*amp * sin(2*kx * x1p) / (2*kx);
                    pGrid->particle[p].x2 = x2p;
                    pGrid->particle[p].x3 = x3p;

                    if (ipert == 1) {
                        pGrid->particle[p].v1 = 0.0;
                        pGrid->particle[p].v3 = vsc1+vsc2*SQR(x2p);
                    } else if (ipert >= 2) {
                        pGrid->particle[p].v1 = Rewx * cos(kx * x1p) - Imwx * sin(kx * x1p);
                        pGrid->particle[p].v3 = Rewy * cos(kx * x1p) - Imwy * sin(kx * x1p);
                    }
                    pGrid->particle[p].v2 = 0.0;
#ifndef FARGO
                    pGrid->particle[p].v3 -= qshear*Omega_0*x1p;
#endif
                    pGrid->particle[p].pos = 1; /* grid particle */
                    pGrid->particle[p].my_id = p;
#ifdef MPI_PARALLEL
                    pGrid->particle[p].init_id = myID_Comm_world;
#endif
                    p += 1;
                }
            }
        }
    }

    /* enroll gravitational potential function, shearing sheet BC functions */
    //StaticGravPot = VertGrav;
    ShearingBoxPot = UnstratifiedDisk;

    /* Enroll vertically stratified outflow boundaries */
    if (zbc_out == 1) {
        set_bvals_particle_fun(left_x2, strat_ix2);
        set_bvals_particle_fun(right_x2, strat_ox2);
    }

    ShBoxCoord = xz;

    dump_history_enroll(hst_rho_Vx_dVy, "<rho Vx dVy>");

    /* set the # of the particles in list output
     * (by default, output 1 particle per cell)
     */
    nlis = par_geti_def("problem","nlis",pGrid->Nx[0]*pGrid->Nx[1]);

    /* set the number of particles to keep track of */
    ntrack = par_geti_def("problem","ntrack",2000);

    /* set the threshold particle density */
    dpar_thresh = par_geti_def("problem","dpar_thresh",10.0);

    /* Calculate total mass on mesh */
    dVol = pGrid->dx1 * pGrid->dx2; // pGrid->dx3 = 0.0;

    for (j=pGrid->js; j<=pGrid->je; j++) {
        for (i=pGrid->is; i<=pGrid->ie; i++) {
            mtot += pGrid->U[pGrid->ks][j][i].d;
        }
    }
    mtot *= dVol;

#ifdef MPI_PARALLEL
    ierr = MPI_Reduce(&(mtot), &(my_mtot), 1,
                      MPI_DOUBLE, MPI_SUM, 0, pDomain->Comm_Domain);
#else
    my_mtot = mtot;
#endif

    if(myID_Comm_world==0){  /* I'm the parent */

        dVol = (pDomain->MaxX[0]-pDomain->MinX[0])*(pDomain->MaxX[1]-pDomain->MinX[1]);
        my_mtot /= dVol;

        /* calculate the mass conversion ratio */
        mass = my_mtot;
    }

#ifdef MPI_PARALLEL
    ierr = MPI_Bcast(&(mass), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

    /* finalize */
}

/*==============================================================================
 * PROBLEM USER FUNCTIONS:
 * problem_write_restart() - writes problem-specific user data to restart files
 * problem_read_restart()  - reads problem-specific user data from restart files
 * get_usr_expr()          - sets pointer to expression for special output data
 * get_usr_out_fun()       - returns a user defined output function pointer
 * Userwork_in_loop        - problem specific work IN     main loop
 * Userwork_after_loop     - problem specific work AFTER  main loop
 *----------------------------------------------------------------------------*/

void problem_write_restart(MeshS *pM, FILE *fp)
{
    return;
}

void problem_read_restart(MeshS *pM, FILE *fp)
{
    DomainS *pD = (DomainS*)&(pM->Domain[0][0]);
    GridS *pG = pD->Grid;
    Real x1,x2,x3;
    Real rho0,dVol,mtot=0.0,my_mtot;
    int i,j,k;
#ifdef MPI_PARALLEL
    int ierr;
#endif
#ifdef PARTICLE_SELF_GRAVITY
    four_pi_G_par = par_getd_def("problem","four_pi_G_par",1.0);
#endif

    ShearingBoxPot = UnstratifiedDisk;
    //StaticGravPot = VertGrav;
    ShBoxCoord = xz;

    rho0 = 1;
    Omega_0 = par_getd("problem","omega");
    qshear = par_getd_def("problem","qshear",1.5);
    ipert = par_geti_def("problem","ipert",1);

#ifdef PARTICLE_SELF_GRAVITY_ON_GAS
#ifndef PARTICLE_SELF_GRAVITY
    ath_error("[par_sgi2d]: PARTICLE_SELF_GRAVITY_ON_GAS requires PARTICLE_SELF_GRAVITY\n");
#endif
    four_pi_G = four_pi_G_par;
    grav_mean_rho = rho0;
#endif

    x1min = pG->MinX[0];
    x1max = pG->MaxX[0];
    Lx = x1max - x1min;

    x2min = pM->RootMinX[1];
    x2max = pM->RootMaxX[1];
    Lz = x2max - x2min;

    /* Initialize boxsize */
    ztop = x2max;
    zbtm = x2min;

    Lg = nghost*pG->dx2; /* size of the ghost zone */

    vsc1 = par_getd_def("problem","vsc1",0.0); /* in unit of iso_sound (N.B.!) */
    vsc2 = par_getd_def("problem","vsc2",0.0);

    vsc1 = vsc1 * Iso_csound;
    vsc2 = vsc2 * Iso_csound;

    Npar  = (int)(sqrt(par_geti("particle","parnumgrid")));
    nlis = par_geti_def("problem","nlis",pG->Nx[0]*pG->Nx[1]);
    ntrack = par_geti_def("problem","ntrack",2000);

    dump_history_enroll(hst_rho_Vx_dVy, "<rho Vx dVy>");

    /* If using outflow boundaries, have to enroll them here too */
    if (zbc_out == 1) {
        set_bvals_particle_fun(left_x3, strat_ix2);
        set_bvals_particle_fun(right_x3, strat_ox2);
    }

    /* Calculate total mass on mesh */
    dVol = pG->dx1 * pG->dx2;

    for (j=pG->js; j<=pG->je; j++) {
        for (i=pG->is; i<=pG->ie; i++) {
            mtot += pG->U[k][j][i].d;
        }
    }

    mtot *= dVol;

#ifdef MPI_PARALLEL
    ierr = MPI_Reduce(&(mtot), &(my_mtot), 1,
                      MPI_DOUBLE, MPI_SUM, 0, pD->Comm_Domain);
#else
    my_mtot = mtot;
#endif

    if(myID_Comm_world==0){  /* I'm the parent */

        dVol = (pD->MaxX[0]-pD->MinX[0])*(pD->MaxX[1]-pD->MinX[1]);
        my_mtot /= dVol;

        /* calculate the mass conversion ratio */
        mass = my_mtot;
    }

#ifdef MPI_PARALLEL
    ierr = MPI_Bcast(&(mass), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

    return;
}

/* Enforce mass conservation */
static Real mass_cons(MeshS *pM)
{
    GridS *pG;
    DomainS *pD;
    int i,j,k,ierr;
    Real dVol,mtot=0.0,my_mtot,mratio;

    /* Loop over the root domain */
    if (pM->Domain[0][0].Grid != NULL){
        pG = pM->Domain[0][0].Grid;
        pD = (DomainS*)&(pM->Domain[0][0]);
        k = pG->ks;

        dVol = pG->dx1 * pG->dx2;
        for (j=pG->js; j<=pG->je; j++) {
            for (i=pG->is; i<=pG->ie; i++) {
                mtot += pG->U[k][j][i].d;
            }
        }
        mtot *= dVol;

#ifdef MPI_PARALLEL
        ierr = MPI_Reduce(&(mtot), &(my_mtot), 1,
                          MPI_DOUBLE, MPI_SUM, 0, pD->Comm_Domain);
#else
        my_mtot = mtot;
#endif

        if(myID_Comm_world==0){  /* I'm the parent */

            dVol = (pD->MaxX[0]-pD->MinX[0]) * (pD->MaxX[1]-pD->MinX[1]);
            my_mtot /= dVol;

            /* calculate the mass conversion ratio */
            mratio = mass / my_mtot;
        }
    }

#ifdef MPI_PARALLEL
    ierr = MPI_Bcast(&(mratio), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

    return mratio;
}

static Real hst_rho_Vx_dVy(const GridS *pG,
                           const int i, const int j, const int k)
{
    Real x1,x2,x3;
    cc_pos(pG,i,j,k,&x1,&x2,&x3);
#ifdef FARGO
    return pG->U[k][j][i].M1*pG->U[k][j][i].M3/pG->U[k][j][i].d;
#else
    return pG->U[k][j][i].M1*(pG->U[k][j][i].M3/pG->U[k][j][i].d
                             + qshear*Omega_0*x1);
#endif
}

ConsFun_t get_usr_expr(const char *expr)
{
    return NULL;
}

VOutFun_t get_usr_out_fun(const char *name){
    return NULL;
}

#ifdef PARTICLES
PropFun_t get_usr_par_prop(const char *name)
{
    if (strcmp(name,"limit")==0)    return property_limit;
    if (strcmp(name,"trace")==0)    return property_trace;
    if (strcmp(name,"type")==0)    return property_type;

    return NULL;
}

void gasvshift(const Real x1, const Real x2, const Real x3,
               Real *u1, Real *u2, Real *u3)
{
    return;
}

void Userforce_particle(Real3Vect *ft, const Real x1, const Real x2, const Real x3,
                        const Real v1, const Real v2, const Real v3)
{
    /* RL: remember that stratification is implemented different for gas and particles!
    Real z,fac;

    ft->x1 -= 2.0*(vsc1 + vsc2*SQR(x2))*Omega_0;

    if(x2 > ztop)
        z = x2-Lz;
    else if (x2 < zbtm)
        z = x2+Lz;
    else
        z = x2;

    fac = Lg/(0.5*Lz+Lg-fabs(z));
    ft->x2 -= SQR(Omega_0)*z*(1.0-SQR(fac)*fac); /* 3rd order sharp */
//  ft->x2 -= SQR(Omega_0)*z*(1.0-SQR(fac));  /* 2nd order sharp */

    return;
}
#endif

void Userwork_in_loop(MeshS *pM)
{
    GridS *pG;
    int nl,nd,i,j,k;
    Real mratio;

    if (zbc_out == 1) {
        /* Enforce mass conservation */
        mratio = mass_cons(pM);

        // RL: output gas mass loss
        ath_pout(0, "mratio = %21.16e\n", mratio);

        for (nl=0; nl<(pM->NLevels); nl++){
            for (nd=0; nd<(pM->DomainsPerLevel[nl]); nd++){
                if (pM->Domain[nl][nd].Grid != NULL){

                    pG = pM->Domain[nl][nd].Grid;
                    for (k=pG->ks; k<=pG->ke; k++) {
                        for (j=pG->js; j<=pG->je; j++) {
                            for (i=pG->is; i<=pG->ie; i++) {
                                pG->U[k][j][i].d = MAX(pG->U[k][j][i].d * mratio, D_FLOOR);
                            }
                        }
                    }
                }
            }
        }
    }

    return;
}

/*---------------------------------------------------------------------------
 * Userwork_after_loop: computes L1-error in linear waves,
 * ASSUMING WAVE HAS PROPAGATED AN INTEGER NUMBER OF PERIODS
 * Must set parameters in input file appropriately so that this is true
 */

void Userwork_after_loop(MeshS *pM)
{
    return;
}

/*=========================== PRIVATE FUNCTIONS ==============================*/
/*--------------------------------------------------------------------------- */
/*! \fn static Real UnstratifiedDisk(const Real x1, const Real x2,const Real x3)
 *  \brief tidal potential in shearing box */
static Real UnstratifiedDisk(const Real x1, const Real x2, const Real x3)
{
    Real phi=0.0;
#ifndef FARGO
    phi -= qshear*Omega_0*Omega_0*x1*x1;
#endif
    return phi;
}

/*----------------------------------------------------------------------------*/
/*! \fn static Real VertGrav(const Real x1, const Real x2, const Real x3)
 *  \brief potential for vertical component of gravity (N.B. for gas) */
static Real VertGrav(const Real x1, const Real x2, const Real x3)
{
    Real phi=0.0,z,z0;

    /* If outflow boundaries are used in z, we just use the normal
     z potential.  Otherwise, we ensure periodicity and also
     smooth the potential near the vertical boundaries */

    if (zbc_out == 1) {
        z = x2;
        phi += 0.5*SQR(Omega_0*z);
    } else {
        if(x2 > ztop)
            z=x2-Lz;
        else if (x2 < zbtm)
            z=x2+Lz;
        else
            z=x2;

        phi += 0.5*SQR(Omega_0*z);

        /* smooth the potential at domain edges */
        z0 = 0.5*Lz+Lg;
        z = fabs(z); // RL: fix a bug: add fabs() to calcualte correct potential
        phi -= SQR(Omega_0*Lg)*Lg*(2.0*z-z0)/(2.0*SQR(z0-z)); /* 3rd order sharp */
        //  phi -= SQR(Omega_0*Lg)*(z/(z0-z)+log(z0/(z0-z))); /* 2nd order sharp */
    }
    return phi;
}

/*! \fn static void strat_ix2(GridS *pG)
 *  \brief  Here is the lower z outflow boundary.
 The basic idea is that the pressure and density
 are exponentially extrapolated in the ghost zones
 assuming a constant temperature there (i.e., an
 isothermal atmosphere). The z velocity (NOT the
 momentum) are set to zero in the ghost zones in the
 case of the last lower physical zone having an inward
 flow.  All other variables are extrapolated into the
 ghost zones with zero slope.
 * RL: such a BC will induce unphysical outflow from the very beginning due to CTU
 */

static void strat_ix2(GridS *pG)
{
    int ks = pG->ks;
    int js = pG->js;
    int i,j,k,il,iu; /* i-lower/upper */
    Real x1,x2,x3;
    Real press,pressjs,csq;
    static Real x2b;

    x2b = zbtm+0.5*pG->dx2;

    if (pG->Nx[0] > 1){
        iu = pG->ie + nghost;
        il = pG->is - nghost;
    } else {
        iu = pG->ie;
        il = pG->is;
    }
    if (pG->Nx[2] > 1){
        ath_error("[strat_ix2]: par_sgi2d only works for 2D problem.\n");
    }

    for (j=1; j<=nghost; j++) {
        for (i=il; i<=iu; i++) {
            cc_pos(pG,i,js-j,ks,&x1,&x2,&x3);
            /* First calculate the effective gas temperature in the last physical zone */
#ifdef ADIABATIC
            pressjs = pG->U[ks][js][i].E - 0.5*(SQR(pG->U[ks][js][i].M1)
                                               + SQR(pG->U[ks][js][i].M2)
                                               + SQR(pG->U[ks][js][i].M3))/pG->U[ks][js][i].d;
            pressjs *= Gamma_1;
            pressjs = MAX(pressks,TINY_NUMBER);
            csq = pressjs/pG->U[ks][js][i].d;
#else
            csq = Iso_csound2;
#endif /* ADIABATIC */
            /* Now extrapolate the density to balance gravity assuming a constant temperature in the ghost zones */
            pG->U[ks][js-j][i].d = pG->U[ks][js][i].d*exp(-(x2*x2-x2b*x2b)/(2.0*csq/(Omega_0*Omega_0)));
            /* Copy the velocities, but not the momenta --- important because of the density extrapolation above */
            pG->U[ks][js-j][i].M1 = pG->U[ks][js][i].M1/pG->U[ks][js][i].d*pG->U[ks][js-j][i].d;
            /* If there's inflow into the grid, set the normal velocity to zero */
            if (pG->U[ks][js][i].M2 >= 0.0) {
                pG->U[ks][js-j][i].M2 = 0.0;
            } else {
                pG->U[ks][js-j][i].M2 = pG->U[ks][js][i].M2/pG->U[ks][js][i].d*pG->U[ks][js-j][i].d;
            }
            pG->U[ks][js-j][i].M3 = pG->U[ks][js][i].M3/pG->U[ks][js][i].d*pG->U[ks][js-k][i].d;
#ifdef ADIABATIC
            press = pG->U[ks][js-j][i].d*csq;
            pG->U[ks][js-j][i].E = press/Gamma_1
            + 0.5*(SQR(pG->U[ks][js-j][i].M1) + SQR(pG->U[ks][js-j][i].M2)
                   + SQR(pG->U[ks][js-j][i].M3))/pG->U[ks][js-j][i].d;
#endif /* ADIABATIC */
        }
    }

    return;

}

/*! \fn static void strat_ox3(GridS *pG)
 *  \brief  Here is the upper z outflow boundary.
 The basic idea is that the pressure and density
 are exponentially extrapolated in the ghost zones
 assuming a constant temperature there (i.e., an
 isothermal atmosphere). The z velocity (NOT the
 momentum) are set to zero in the ghost zones in the
 case of the last upper physical zone having an inward
 flow.  All other variables are extrapolated into the
 ghost zones with zero slope.
 */

static void strat_ox2(GridS *pG)
{
    int ke = pG->ke;
    int je = pG->je;
    int i,j,k,il,iu; /* i-lower/upper */
    Real x1,x2,x3;
    Real press,presske,csq;
    static Real x2t;

    x2t = ztop-0.5*pG->dx2;

    if (pG->Nx[0] > 1){
        iu = pG->ie + nghost;
        il = pG->is - nghost;
    } else {
        iu = pG->ie;
        il = pG->is;
    }
    if (pG->Nx[2] > 1){
        ath_error("[strat_ox2]: par_sgi2d only works for 2D problem.\n");
    }

    for (j=1; j<=nghost; j++) {
        for (i=il; i<=iu; i++) {
            cc_pos(pG,i,je+j,ke,&x1,&x2,&x3);
#ifdef ADIABATIC
            presske = pG->U[ke][je][i].E - 0.5*(SQR(pG->U[ke][je][i].M1)
                                               + SQR(pG->U[ke][je][i].M2)
                                               + SQR(pG->U[ke][je][i].M3))/pG->U[ke][je][i].d;
            + SQR(pG->U[ke][je][i].M2)
            + SQR(pG->U[ke][je][i].M3))/pG->U[ke][je][i].d;
            presske *= Gamma_1;
            presske = MAX(presske,TINY_NUMBER);
            csq = presske/pG->U[ke][je][i].d;
#else
            csq = Iso_csound2;
#endif /* ADIABATIC */
            /* Now extrapolate the density to balance gravity assuming a constant temperature in the ghost zones */
            pG->U[ke][je+j][i].d = pG->U[ke][je][i].d*exp(-(x2*x2-x2t*x2t)/(2.0*csq/(Omega_0*Omega_0)));
            /* Copy the velocities, but not the momenta --- important because of the density extrapolation above */
            pG->U[ke][je+j][i].M1 = pG->U[ke][je][i].M1/pG->U[ke][je][i].d*pG->U[ke][je+j][i].d;
            /* If there's inflow into the grid, set the normal velocity to zero */
            if (pG->U[ke][je][i].M2 <= 0.0) {
                pG->U[ke][je+j][i].M2 = 0.0;
            } else {
                pG->U[ke][je+j][i].M2 = pG->U[ke][je][i].M2/pG->U[ke][je][i].d*pG->U[ke][je+j][i].d;
            }
            pG->U[ke][je+j][i].M3 = pG->U[ke][je][i].M3/pG->U[ke][je][i].d*pG->U[ke][je+j][i].d;
#ifdef ADIABATIC
            press = pG->U[ke][je+j][i].d*csq;
            pG->U[ke][je+j][i].E = press/Gamma_1
            + 0.5*(SQR(pG->U[ke][je+j][i].M1) + SQR(pG->U[ke][je+j][i].M2)
                   + SQR(pG->U[ke][je+j][i].M3))/pG->U[ke][je+j][i].d;
#endif /* ADIABATIC */
        }
    }

    return;

}

/*! \fn static int property_limit(const GrainS *gr, const GrainAux *grsub)
 *  \brief User defined particle selection function (1: true; 0: false) */
static int property_limit(const GrainS *gr, const GrainAux *grsub)
{
    if ((gr->pos == 1) && (gr->my_id<nlis))
        return 1;
    else
        return 0;
}

/*! \fn static int property_trace(const GrainS *gr, const GrainAux *grsub)
 *  \brief User defined particle selection function (1: true; 0: false) */
static int property_trace(const GrainS *gr, const GrainAux *grsub)
{
    if ((gr->pos == 1) && (gr->my_id<ntrack))
        return 1;
    else
        return 0;
}

/*! \fn static int property_type(const GrainS *gr, const GrainAux *grsub)
 *  \brief User defined particle selection function (1: true; 0: false) */
static int property_type(const GrainS *gr, const GrainAux *grsub)
{
    if ((gr->pos == 1) && (gr->property == mytype))
        return 1;
    else
        return 0;
}

/*! \fn static int property_dense(const GrainS *gr, const GrainAux *grsub)
 *  \brief User defined particle selection function (1: true; 0: false) */
static int property_dense(const GrainS *gr, const GrainAux *grsub)
{
    if ((gr->pos == 1) && (grsub->dpar > dpar_thresh))
        return 1;
    else
        return 0;
}

/*----------------------------------------------------------------------------*/
/*! \fn void MultiNSH(int n, Real *tstop, Real *mratio, Real etavk,
 *                   Real *uxNSH, Real *uyNSH, Real *wxNSH, Real *wyNSH)
 *  \brief Multi-species NSH equilibrium
 *
 * Input: # of particle types (n), dust stopping time and mass ratio array, and
 *        drift speed etavk.
 * Output: gas NSH equlibrium velocity (u), and dust NSH equilibrium velocity
 *         array (w).
 */
void MultiNSH(int n, Real *tstop, Real *mratio, Real etavk,
              Real *uxNSH, Real *uyNSH, Real *wxNSH, Real *wyNSH)
{
    int i,j;
    Real *Lambda1,**Lam1GamP1, **A, **B, **Tmp;

    Lambda1 = (Real*)calloc_1d_array(n, sizeof(Real));     /* Lambda^{-1} */
    Lam1GamP1=(Real**)calloc_2d_array(n, n, sizeof(Real)); /* Lambda1*(1+Gamma) */
    A       = (Real**)calloc_2d_array(n, n, sizeof(Real));
    B       = (Real**)calloc_2d_array(n, n, sizeof(Real));
    Tmp     = (Real**)calloc_2d_array(n, n, sizeof(Real));

    /* definitions */
    for (i=0; i<n; i++){
        for (j=0; j<n; j++)
            Lam1GamP1[i][j] = mratio[j];
        Lam1GamP1[i][i] += 1.0;
        Lambda1[i] = 1.0/(tstop[i]+1.0e-16);
        for (j=0; j<n; j++)
            Lam1GamP1[i][j] *= Lambda1[i];
    }

    /* Calculate A and B */
    MatrixMult(Lam1GamP1, Lam1GamP1, n,n,n, Tmp);
    for (i=0; i<n; i++) Tmp[i][i] += 1.0;
    InverseMatrix(Tmp, n, B);
    for (i=0; i<n; i++)
        for (j=0; j<n; j++)
            B[i][j] *= Lambda1[j];
    MatrixMult(Lam1GamP1, B, n,n,n, A);

    /* Obtain NSH velocities */
    *uxNSH = 0.0;  *uyNSH = 0.0;
    for (i=0; i<n; i++){
        wxNSH[i] = 0.0;
        wyNSH[i] = 0.0;
        for (j=0; j<n; j++){
            wxNSH[i] -= B[i][j];
            wyNSH[i] -= A[i][j];
        }
        wxNSH[i] *= 2.0*etavk;
        wyNSH[i] *= etavk;
        *uxNSH -= mratio[i]*wxNSH[i];
        *uyNSH -= mratio[i]*wyNSH[i];
        wyNSH[i] += etavk;
    }

    free(Lambda1);
    free_2d_array(A);         free_2d_array(B);
    free_2d_array(Lam1GamP1); free_2d_array(Tmp);

    return;
}

/*------------------------------------------------------------------------------
 */

#define IM1 2147483563
#define IM2 2147483399
#define AM (1.0/IM1)
#define IMM1 (IM1-1)
#define IA1 40014
#define IA2 40692
#define IQ1 53668
#define IQ2 52774
#define IR1 12211
#define IR2 3791
#define NTAB 32
#define NDIV (1+IMM1/NTAB)
#define RNMX (1.0-DBL_EPSILON)

/*! \fn double ran2(long int *idum)
 *  \brief Extracted from the Numerical Recipes in C (version 2) code.  Modified
 *   to use doubles instead of floats. -- T. A. Gardiner -- Aug. 12, 2003
 *
 * Long period (> 2 x 10^{18}) random number generator of L'Ecuyer
 * with Bays-Durham shuffle and added safeguards.  Returns a uniform
 * random deviate between 0.0 and 1.0 (exclusive of the endpoint
 * values).  Call with idum = a negative integer to initialize;
 * thereafter, do not alter idum between successive deviates in a
 * sequence.  RNMX should appriximate the largest floating point value
 * that is less than 1.
 */

double ran2(long int *idum)
{
    int j;
    long int k;
    static long int idum2=123456789;
    static long int iy=0;
    static long int iv[NTAB];
    double temp;

    if (*idum <= 0) { /* Initialize */
        if (-(*idum) < 1) *idum=1; /* Be sure to prevent idum = 0 */
        else *idum = -(*idum);
        idum2=(*idum);
        for (j=NTAB+7;j>=0;j--) { /* Load the shuffle table (after 8 warm-ups) */
            k=(*idum)/IQ1;
            *idum=IA1*(*idum-k*IQ1)-k*IR1;
            if (*idum < 0) *idum += IM1;
            if (j < NTAB) iv[j] = *idum;
        }
        iy=iv[0];
    }
    k=(*idum)/IQ1;                 /* Start here when not initializing */
    *idum=IA1*(*idum-k*IQ1)-k*IR1; /* Compute idum=(IA1*idum) % IM1 without */
    if (*idum < 0) *idum += IM1;   /* overflows by Schrage's method */
    k=idum2/IQ2;
    idum2=IA2*(idum2-k*IQ2)-k*IR2; /* Compute idum2=(IA2*idum) % IM2 likewise */
    if (idum2 < 0) idum2 += IM2;
    j=(int)(iy/NDIV);              /* Will be in the range 0...NTAB-1 */
    iy=iv[j]-idum2;                /* Here idum is shuffled, idum and idum2 */
    iv[j] = *idum;                 /* are combined to generate output */
    if (iy < 1) iy += IMM1;
    if ((temp=AM*iy) > RNMX) return RNMX; /* No endpoint values */
    else return temp;
}

/*--------------------------------------------------------------------------- */
/*! \fn double Normal(long int *idum)
 *  \brief Normal distribution random number generator */
double Normal(long int *idum)
{
    double Y,X1,X2;

    X1 = ran2(idum);
    X2 = ran2(idum);

    Y = sqrt(-2.0*log(X1+TINY_NUMBER))*cos(2*PI*X2);

    return Y;
}

/*--------------------------------------------------------------------------- */
/*! \fn Real Erf(Real z)
 *  \brief Error function  */
Real Erf(Real z)
{
    /* arrays of the error function y=erf(x) */
    static double x[101]={
            0.000000e+000,  3.783387e-003,  7.709914e-003,  1.178500e-002,  1.601425e-002,  2.040352e-002,
            2.495885e-002,  2.968653e-002,  3.459307e-002,  3.968525e-002,  4.497008e-002,  5.045486e-002,
            5.614715e-002,  6.205480e-002,  6.818596e-002,  7.454909e-002,  8.115295e-002,  8.800667e-002,
            9.511969e-002,  1.025018e-001,  1.101632e-001,  1.181145e-001,  1.263667e-001,  1.349310e-001,
            1.438193e-001,  1.530440e-001,  1.626176e-001,  1.725534e-001,  1.828652e-001,  1.935671e-001,
            2.046738e-001,  2.162008e-001,  2.281639e-001,  2.405796e-001,  2.534651e-001,  2.668380e-001,
            2.807169e-001,  2.951209e-001,  3.100699e-001,  3.255844e-001,  3.416859e-001,  3.583966e-001,
            3.757395e-001,  3.937386e-001,  4.124186e-001,  4.318054e-001,  4.519256e-001,  4.728071e-001,
            4.944786e-001,  5.169701e-001,  5.403124e-001,  5.645379e-001,  5.896800e-001,  6.157732e-001,
            6.428537e-001,  6.709587e-001,  7.001271e-001,  7.303990e-001,  7.618162e-001,  7.944220e-001,
            8.282614e-001,  8.633812e-001,  8.998296e-001,  9.376570e-001,  9.769156e-001,  1.017659e+000,
            1.059945e+000,  1.103830e+000,  1.149376e+000,  1.196644e+000,  1.245701e+000,  1.296614e+000,
            1.349454e+000,  1.404292e+000,  1.461205e+000,  1.520272e+000,  1.581573e+000,  1.645193e+000,
            1.711221e+000,  1.779746e+000,  1.850864e+000,  1.924673e+000,  2.001274e+000,  2.080774e+000,
            2.163281e+000,  2.248909e+000,  2.337778e+000,  2.430008e+000,  2.525728e+000,  2.625070e+000,
            2.728170e+000,  2.835170e+000,  2.946219e+000,  3.061469e+000,  3.181080e+000,  3.305216e+000,
            3.434048e+000,  3.567755e+000,  3.706521e+000,  3.850536e+000,  4.000000e+000
    };
    static double y[101]={
            0.00000000e+000,  4.26907434e-003,  8.69953340e-003,  1.32973284e-002,  1.80686067e-002,  2.30197153e-002,
            2.81572033e-002,  3.34878242e-002,  3.90185379e-002,  4.47565113e-002,  5.07091186e-002,  5.68839404e-002,
            6.32887618e-002,  6.99315688e-002,  7.68205444e-002,  8.39640613e-002,  9.13706742e-002,  9.90491090e-002,
            1.07008250e-001,  1.15257124e-001,  1.23804883e-001,  1.32660778e-001,  1.41834139e-001,  1.51334337e-001,
            1.61170754e-001,  1.71352743e-001,  1.81889576e-001,  1.92790394e-001,  2.04064148e-001,  2.15719527e-001,
            2.27764884e-001,  2.40208149e-001,  2.53056730e-001,  2.66317410e-001,  2.79996226e-001,  2.94098338e-001,
            3.08627885e-001,  3.23587825e-001,  3.38979770e-001,  3.54803790e-001,  3.71058224e-001,  3.87739454e-001,
            4.04841688e-001,  4.22356710e-001,  4.40273635e-001,  4.58578645e-001,  4.77254725e-001,  4.96281391e-001,
            5.15634428e-001,  5.35285634e-001,  5.55202571e-001,  5.75348359e-001,  5.95681482e-001,  6.16155658e-001,
            6.36719759e-001,  6.57317799e-001,  6.77889021e-001,  6.98368078e-001,  7.18685336e-001,  7.38767318e-001,
            7.58537287e-001,  7.77916009e-001,  7.96822665e-001,  8.15175962e-001,  8.32895397e-001,  8.49902691e-001,
            8.66123358e-001,  8.81488386e-001,  8.95935967e-001,  9.09413237e-001,  9.21877939e-001,  9.33299942e-001,
            9.43662512e-001,  9.52963249e-001,  9.61214608e-001,  9.68443923e-001,  9.74692870e-001,  9.80016358e-001,
            9.84480847e-001,  9.88162149e-001,  9.91142807e-001,  9.93509200e-001,  9.95348535e-001,  9.96745927e-001,
            9.97781755e-001,  9.98529475e-001,  9.99054014e-001,  9.99410828e-001,  9.99645625e-001,  9.99794704e-001,
            9.99885782e-001,  9.99939162e-001,  9.99969080e-001,  9.99985060e-001,  9.99993164e-001,  9.99997050e-001,
            9.99998805e-001,  9.99999548e-001,  9.99999841e-001,  9.99999948e-001,  9.99999985e-001
    };
    double z1, g;
    int il, iu, im;
    z1 = fabs(z);
    /* look for the location of z1 in the x array */
    il=0; iu=100;
    while(iu-il>1) {
        im = (iu+il)/2;
        if (x[im] > z1) iu = im;
        else il = im;
    }
    /* linear interpolation */
    g = (y[iu]*(z1-x[il])+y[il]*(x[iu]-z1))/(x[iu]-x[il]);

    g = MIN(g,1.0);
    if (z<0.0) g = -g;
    return g;
}

#undef IM1
#undef IM2
#undef AM
#undef IMM1
#undef IA1
#undef IA2
#undef IQ1
#undef IQ2
#undef IR1
#undef IR2
#undef NTAB
#undef NDIV
#undef RNMX
