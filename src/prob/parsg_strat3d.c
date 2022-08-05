#include "copyright.h"
/*============================================================================*/
/*! \file parsg_strat3d.c
 *  \brief Problem generator for a coupled system of dust-gas in
 *   stratified disks.
 *
 * PURPOSE: Problem generator for a coupled system of dust-gas in
 *   stratified disks. This code works in 3D ONLY. Isothermal eos is assumed,
 *   and the value etavk/iso_sound is fixed. MPI domain decomposition in x is
 *   allowed, but not in z.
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
 *   Li & Youdin in prep
 */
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
#error : The parsg_strat3d problem requires shearing-box to be enabled.
#endif /* SHEARING_BOX */

#ifndef PARTICLES
#error : The parsg_strat3d problem requires particles to be enabled.
#endif /* PARTICLES */

#ifndef ISOTHERMAL
#error : The parsg_strat3d problem requires isothermal equation of state.
#endif /* ISOTHERMAL */

/*------------------------ filewide global variables -------------------------*/
/* flow properties */
Real vsc1,vsc2;
int ipert;
/* domain size variables */
Real x1min,x1max,x2min,x2max,x3min,x3max,Lx,Ly,Lz,Lg;
long Npar;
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
 * UnstratifiedDisk() - tidal potential in 3D shearing box
 * VertGrav()        - potential for vertical component of gravity
 * MultiNSH()        - multiple component NSH equilibrium solver
 * ShearingBoxPot()  - shearing box tidal gravitational potential
 * strat_ix3()       - vertical outflow boundary for bottom of grid
 * strat_ox2()       - vertical outflow boundary for top of grid
 * hst_rho_Vx_dVy()  - total Reynolds stress for history dump
 * expr_*()          - computes new output variables
 * hst_*             - adds new history variables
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
static void strat_ix3(GridS *pG);
static void strat_ox3(GridS *pG);
static Real mass_cons(MeshS *pM);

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
/* Surface density ratio */
static Real Z;
/* Apply a density floor - useful for large |z| regions */
static Real D_FLOOR = 1.e-8;
/* for all self-gravity */
static Real Sigma_gas, Sigma_box, rho_0;
static Real new_rho_0, ori_rho_0, new_mass, mass_last_step, new_Z, ori_Z;
static Real t_ramp, t_ramp_i, t_ramp_f;
static int ramp_on;
static Real *ep, epsum, pwind;

/*=========================== PUBLIC FUNCTIONS =================================
 *============================================================================*/
/*----------------------------------------------------------------------------*/
/* problem:   */

void problem(DomainS *pDomain)
{
    GridS *pGrid = pDomain->Grid;
    int i,j,k,ks,pt,tsmode;
    long p,q;
    Real ScaleHg,tsmin,tsmax,tscrit,amin,amax,Hparmin,Hparmax;
    Real *ScaleHpar,mratio,rhoaconv,etavk;
    Real *epsilon,*uxNSH,*uyNSH,**wxNSH,**wyNSH;
    Real rhog,h,x1,x2,x3,t,x1p,x2p,x3p,zmin,zmax,dx3_1,b;
    Real dVol,mtot=0.0,my_mtot;
    long int iseed = myID_Comm_world; /* Initialize on the first call to ran2 */

    if (pDomain->Nx[2] == 1) {
        ath_error("[parsg_strat3d]: parsg_strat3d only works for 3D problem.\n");
    }
#ifdef MPI_PARALLEL
    int ierr;
    if (pDomain->NGrid[2] > 2) {
        ath_error("[parsg_strat3d]: The z-domain can not be decomposed into more than 2 grids\n");
    }
#endif
    if (pDomain->Level > 0) {
        ath_error("[parsg_strat3d]: parsg_strat3d does not work with SMR.\n");
    }
#ifdef PARTICLE_SELF_GRAVITY
    four_pi_G_par = par_getd_def("problem","four_pi_G_par",1.0);
#endif

    /* Initialize boxsize */
    x1min = pGrid->MinX[0];
    x1max = pGrid->MaxX[0];
    Lx = x1max - x1min;

    x2min = pGrid->MinX[1];
    x2max = pGrid->MaxX[1];
    Ly = x2max - x2min;

    x3min = par_getd("domain1","x3min");
    x3max = par_getd("domain1","x3max");
    Lz = x3max - x3min;

    ks = pGrid->ks;
    ztop = x3max;
    zbtm = x3min;
    Lg = nghost*pGrid->dx3; /* size of the ghost zone */

/* Read initial conditions */
    Omega_0 = par_getd("problem","omega");
    qshear = par_getd_def("problem","qshear",1.5);
    ipert = par_geti_def("problem","ipert",0);
    vsc1 = par_getd_def("problem","vsc1",0.05); /* in unit of iso_sound (N.B.!) */
    vsc2 = par_getd_def("problem","vsc2",0.0);

    vsc1 = vsc1 * Iso_csound;
    vsc2 = vsc2 * Iso_csound;

    ScaleHg = Iso_csound/Omega_0;

#ifdef PLUS_GAS_SELF_GRAVITY // RL: prerequisites are checked in init_particle.c
    rho_0 = par_getd_def("problem", "rho_0", 0.5);
    Sigma_box = par_getd_def("problem", "Sigma_box", 0.2);
    Sigma_gas = 1.0;
#else
    Sigma_gas = sqrt(2.0*PI)*ScaleHg;
#endif

    /* particle number */
    Npar  = (long)(par_geti("particle","parnumgrid"));

    pGrid->nparticle = Npar*npartypes;
    for (i=0; i<npartypes; i++)
        grproperty[i].num = Npar;

    if (pGrid->nparticle+2 > pGrid->arrsize)
        particle_realloc(pGrid, pGrid->nparticle+2);

    ep = (Real*)calloc_1d_array(npartypes, sizeof(Real)); // now a global var, SMR check make sure calloc once
    ScaleHpar = (Real*)calloc_1d_array(npartypes, sizeof(Real));

    epsilon = (Real*)calloc_1d_array(npartypes, sizeof(Real));
    wxNSH   = (Real**)calloc_2d_array(pGrid->Nx[2]+1, npartypes,sizeof(Real));
    wyNSH   = (Real**)calloc_2d_array(pGrid->Nx[2]+1, npartypes,sizeof(Real));
    uxNSH   = (Real*)calloc_1d_array(pGrid->Nx[2]+1, sizeof(Real));
    uyNSH   = (Real*)calloc_1d_array(pGrid->Nx[2]+1, sizeof(Real));

    /* particle stopping time */
    tsmode = par_geti("particle","tsmode");
    if (tsmode == 3) {/* fixed stopping time */
        tsmin = par_getd("problem","tsmin"); /* in code unit */
        tsmax = par_getd("problem","tsmax");
        tscrit= par_getd("problem","tscrit");

        for (i=0; i<npartypes; i++) {
            tstop0[i] = tsmin*exp(i*log(tsmax/tsmin)/MAX(npartypes-1,1.0));
            grproperty[i].rad = tstop0[i];
            printf("tstop0[%d]=%f, grproperty[%d].rad=%f\n", i, tstop0[i], i, grproperty[i].rad); // RL: add a new line for output
            /* use fully implicit integrator for well coupled particles */
            if (tstop0[i] < tscrit) grproperty[i].integrator = 3;
        }
    }
    else {
        amin = par_getd("problem","amin");
        amax = par_getd("problem","amax");

        for (i=0; i<npartypes; i++) {
            grproperty[i].rad = amin * exp(i * log(amax / amin) / MAX(npartypes - 1, 1.0));
            printf("grproperty[%d].rad=%f\n", i, grproperty[i].rad); // RL: add a printf()
        }

        if (tsmode <= 2) {/* Epstein/General regime */
            /* conversion factor for rhoa */
            rhoaconv = par_getd_def("problem","rhoaconv",1.0);
            for (i=0; i<npartypes; i++)
                grrhoa[i]=grproperty[i].rad*rhoaconv;
        }

        if (tsmode == 1)  /* General drag formula */
            alamcoeff = par_getd("problem","alamcoeff");
    }

    /* particle scale height */
    Hparmax = par_getd("problem","hparmax"); /* in unit of gas scale height */
    Hparmin = par_getd("problem","hparmin");
    for (i=0; i<npartypes; i++) {
        // RL: basically, the scaling is --> x[i] = x_max * Exp[(-i/(n-1)) * ln(x_max/x_min)], for i from 0 to n-1 --> x[i] < x[i-1]
        ScaleHpar[i] = Hparmax * exp(-i*log(Hparmax/Hparmin)/MAX(npartypes-1,1.0));
    }


#ifdef FEEDBACK
    mratio = par_getd_def("problem","mratio",0.0); /* total mass fraction */
    pwind = par_getd_def("problem","pwind",0.0);   /* power law index */
    if (mratio < 0.0)
        ath_error("[parsg_strat3d]: mratio must be positive!\n");
    Z = mratio;

    epsum = 0.0; // now a global var
    for (i=0; i<npartypes; i++)
    {
        ep[i] = pow(grproperty[i].rad,pwind);
        epsum += ep[i];
    }

    for (i=0; i<npartypes; i++)
    {
        ep[i] = mratio*ep[i]/epsum;
        grproperty[i].m = Sigma_gas/Lz*ep[i] * pGrid->Nx[0]*pGrid->Nx[1]*pGrid->Nx[2]/Npar;
        printf("ScaleHg=%f, Lz=%f, ep[%d]=%f, Npar=%ld, m=%f, ScaleHpar[%d]=%f\n", ScaleHg, Lz, i, ep[i], Npar, grproperty[i].m, i, ScaleHpar[i]); // RL: add a new line for output
    }
#else
    mratio = 0.0;
    for (i=0; i<npartypes; i++)
        ep[i] = 0.0;
#endif

    /* NSH equilibrium */
    for (k=pGrid->ks; k<=pGrid->ke+1; k++) {

        h = pGrid->MinX[2] + (k-pGrid->ks)*pGrid->dx3;
        q = k - ks;
        etavk = fabs(vsc1+vsc2*SQR(h));

        for (i=0; i<npartypes; i++) {
            // RL: as long as Lz >> ScaleHpar[i]*ScaleHg, erf(...) ~ 1
            epsilon[i] = ep[i]/ScaleHpar[i]/erf(Lz/(sqrt(8.0)*ScaleHpar[i]*ScaleHg))*
                         exp(-0.5*SQR(h/ScaleHg)*(SQR(1.0/ScaleHpar[i])-1.0));

            if (tsmode != 3)
                tstop0[i] = get_ts(pGrid,i,exp(-0.5*SQR(h/ScaleHg)),Iso_csound,etavk);
        }

        MultiNSH(npartypes, tstop0, epsilon, etavk,
                 &uxNSH[q], &uyNSH[q], wxNSH[q], wyNSH[q]);
    }

/* Now set initial conditions for the gas */
    for (k=pGrid->ks; k<=pGrid->ke; k++) {
        for (j=pGrid->js; j<=pGrid->je; j++) {
            for (i=pGrid->is; i<=pGrid->ie; i++) {
                cc_pos(pGrid,i,j,k,&x1,&x2,&x3);
    #ifdef PARTICLE_SELF_GRAVITY_AS_FEEDBACK
    #ifdef PLUS_GAS_SELF_GRAVITY
                rhog = rho_0 * exp(-x3*x3/2. * (four_pi_G_par * rho_0 + 1) - four_pi_G_par/2.*Z*fabs(x3));
    #else
                rhog = exp(-0.5*SQR(1/ScaleHg)*(SQR(x3)+sqrt(2*PI)*Z*ScaleHg*four_pi_G_par*fabs(x3)));
    #endif
    #else
                rhog = exp(-0.5*SQR(x3/ScaleHg));
    #endif
                pGrid->U[k][j][i].d = rhog;

                if (ipert != 1) {/* NSH velocity */
                    pGrid->U[k][j][i].M1 = 0.5*rhog*(uxNSH[k-ks]+uxNSH[k-ks+1]);
                    pGrid->U[k][j][i].M2 = 0.5*rhog*(uyNSH[k-ks]+uyNSH[k-ks+1]);
                } else {
                    pGrid->U[k][j][i].M1 = 0.0;
                    pGrid->U[k][j][i].M2 = 0.0;
                }

                pGrid->U[k][j][i].M3 = 0.0;
    #ifndef FARGO
                pGrid->U[k][j][i].M2 -= qshear*rhog*Omega_0*x1;
    #endif

            }}}

/* Now set initial conditions for the particles */
    p = 0;
    dx3_1 = 1.0/pGrid->dx3;
    zmin = pGrid->MinX[2];
    zmax = pGrid->MaxX[2];

    for (q=0; q<Npar; q++) {

        for (pt=0; pt<npartypes; pt++) {

            x1p = x1min + Lx*ran2(&iseed);
            x2p = x2min + Ly*ran2(&iseed);
            x3p = ScaleHpar[pt]*ScaleHg*Normal(&iseed);
            while ((x3p >= zmax) || (x3p < zmin))
                x3p = ScaleHpar[pt]*ScaleHg*Normal(&iseed);

            pGrid->particle[p].property = pt;
            pGrid->particle[p].x1 = x1p;
            pGrid->particle[p].x2 = x2p;
            pGrid->particle[p].x3 = x3p;

            if (ipert != 1) {/* NSH velocity */

                cellk(pGrid, x3p, dx3_1, &k, &b);
                k = k-pGrid->ks;  b = b - pGrid->ks;

                pGrid->particle[p].v1 = (k+1-b)*wxNSH[k][pt]+(b-k)*wxNSH[k+1][pt];
                pGrid->particle[p].v2 = (k+1-b)*wyNSH[k][pt]+(b-k)*wyNSH[k+1][pt];

            } else {

                pGrid->particle[p].v1 = 0.0;
                pGrid->particle[p].v2 = vsc1+vsc2*SQR(x3p);

            }

            pGrid->particle[p].v3 = 0.0;
#ifndef FARGO
            pGrid->particle[p].v2 -= qshear*Omega_0*x1p;
#endif

            pGrid->particle[p].pos = 1; /* grid particle */
            pGrid->particle[p].my_id = p;
#ifdef MPI_PARALLEL
            pGrid->particle[p].init_id = myID_Comm_world;
#endif
            p++;
        }}

    /* enroll gravitational potential function, shearing sheet BC functions */
    StaticGravPot = VertGrav;
    ShearingBoxPot = UnstratifiedDisk;

    /* Enroll vertically stratified outflow boundaries */
    if (zbc_out == 1) {
        set_bvals_particle_fun(left_x3, strat_ix3);
        set_bvals_particle_fun(right_x3, strat_ox3);
    }

    ShBoxCoord = xy;

    dump_history_enroll(hst_rho_Vx_dVy, "<rho Vx dVy>");

    /* set the # of the particles in list output
     * (by default, output 1 particle per cell)
     */
    nlis = par_geti_def("problem","nlis",pGrid->Nx[0]*pGrid->Nx[1]*pGrid->Nx[2]);

    /* set the number of particles to keep track of */
    ntrack = par_geti_def("problem","ntrack",2000);

    /* set the threshold particle density */
    dpar_thresh = par_geti_def("problem","dpar_thresh",10.0);

    /* Calculate total mass on mesh */
    /* RL: the caveat of using the hydrostatic solution values as the total mass in the box while
     * initializing rho_g with the approx formula: the first cycle will perform a big mass replenishment,
     * causing a gas wave propagate away from the midplane such that the regimes near vertical boundaries
     * would require a longer timescale to become relatively stable.
     * The relative offset is actually tiny in short boxes: 3.8e-6 for Q=8, Z=0.02, Lz=0.4.
     *
     * So, if we prioritize the midplane gas density being rho_0, we should stick to the approx formula
     * and count the total mass in box. But if we want to make sure the total mass in the box
     * matches the solution, we should do a mass replenishment before starting the simulation.
     * The difference won't be too obvious, and <rho_g>_xy at midplane naturally has fluctuations.
     */
    dVol = pGrid->dx1 * pGrid->dx2 * pGrid->dx3;

    for (k=pGrid->ks; k<=pGrid->ke; k++) {
        for (j=pGrid->js; j<=pGrid->je; j++) {
            for (i=pGrid->is; i<=pGrid->ie; i++) {
                mtot += pGrid->U[k][j][i].d;
            }
        }
    }
    mtot *= dVol;

    /* RL: PRIORITIZE_SIGMA is not used by default.
     *     After adding support to ramp up Z and rho_0, this flag is not maintained anymore.
     *     (Sigma_box is not used for computing outside this flag)
     */
//#define PRIORITIZE_SIGMA // RL: not used by default
#if defined(PRIORITIZE_SIGMA) && defined(PLUS_GAS_SELF_GRAVITY)
    Sigma_box *= Lx * Ly;
    if (pDomain->NGrid[2] == 2) Sigma_box /= 2;
    for (k=pGrid=>ks; k<=pGrid->ke; k++) {
        for (j=pGrid->js; j<=pGrid->je; j++) {
            for (i=pGrid->is; i<=pGrid->ie; i++) {
                pGrid->U[k][j][i].d *= Sigma_box/mtot;

            }
        }
    }
    mtot = Sigma_box; // RL: the original Sigma_box won't be used again
#endif

#ifdef MPI_PARALLEL
    ierr = MPI_Reduce(&(mtot), &(my_mtot), 1,
                      MPI_DOUBLE, MPI_SUM, 0, pDomain->Comm_Domain);
#else
    my_mtot = mtot;
#endif

    if(myID_Comm_world==0){  /* I'm the parent */
        /* calculate the mass conversion ratio
         * In 2D version, mass = my_mtot / domain_volume, which doesn't make sense. It could "mean" mass in unit volume.
         * However, rho_gas drops with z, so it is not the actual "mean". The same fix is also applied to mass_cons()
         */
        mass = my_mtot;
    }

#ifdef MPI_PARALLEL
    ierr = MPI_Bcast(&(mass), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
#ifdef REPLENISH_GAS_EXACTLY
    /* RL: I found that mass becomes different after restart (~1e-15).
     *     Although the gas density before exit and after restart are exactly the same, somehow the
     * summation after reading data gives slightly different result due to round-off errors.
     *     Such a small difference propagates around and eventually becomes larger. Thus, we added
     * a variable to make sure restarted simulations produce the exact same results.
     *     For old version simulations, one can add problem/mass4rst=value to the restart command
     * line. It has been tested that, by adding this output to the restart command line, the
     * restarted simulations will also be able to produce the exact same results.
     */
    pGrid->gas_mtot = mass; // to be used in restart
    ath_pout(-1, "calculated total gas mass in domain: %22.16e\n", pGrid->gas_mtot);
#endif

    /* finalize */
    //free(ep); // not freed b/c it may be used below
    free(ScaleHpar);
    free(epsilon);
    free_2d_array(wxNSH);  free_2d_array(wyNSH);
    free(uxNSH);           free(uyNSH);

    return;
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
    Real ScaleHg,dVol,mtot=0.0,my_mtot, new_mtot=0,my_new_mtot;
    int i,j,k;
#ifdef MPI_PARALLEL
    int ierr;
#endif
#ifdef PARTICLE_SELF_GRAVITY
    four_pi_G_par = par_getd_def("problem","four_pi_G_par",1.0);
#endif

    ShearingBoxPot = UnstratifiedDisk;
    StaticGravPot = VertGrav;
    ShBoxCoord = xy;

    Omega_0 = par_getd("problem","omega");
    qshear = par_getd_def("problem","qshear",1.5);
    ipert = par_geti_def("problem","ipert",1);

    /* Initialize boxsize */
    x3min = pM->RootMinX[2];
    x3max = pM->RootMaxX[2];
    Lz = x3max - x3min;

    ztop = x3max;
    zbtm = x3min;
    Lg = nghost*pG->dx3; /* size of the ghost zone */

    vsc1 = par_getd_def("problem","vsc1",0.05); /* in unit of iso_sound (N.B.!) */
    vsc2 = par_getd_def("problem","vsc2",0.0);

    vsc1 = vsc1 * Iso_csound;
    vsc2 = vsc2 * Iso_csound;

    ScaleHg = Iso_csound/Omega_0;

#ifdef PLUS_GAS_SELF_GRAVITY // RL: prerequisites are checked in init_particle.c
    rho_0 = par_getd_def("problem", "rho_0", 0.5); // will be used in strat_ix3 and strat_ox3
    Sigma_gas = 1.0;

    ramp_on = par_geti_def("problem", "ramp_on", 0);
    if (ramp_on == 1) {
        ori_rho_0 = rho_0;
        new_rho_0 = par_getd_def("problem", "new_rho_0", rho_0); // will be used in strat_ix3 and strat_ox3

        t_ramp = par_getd_def("problem", "t_ramp", 10);
        t_ramp_i = par_getd_def("problem", "t_ramp_i", -1);
        t_ramp_f = par_getd_def("problem", "t_ramp_f", -1);
        if (t_ramp_i < 0) {
            t_ramp_i = pM->time;
            par_setd("problem", "t_ramp_i", "%.17e", t_ramp_i, "time to start ramping (reset to -1 when finished)");
        }
        if (t_ramp_f < 0) {
            t_ramp_f = t_ramp_i + t_ramp;
            par_setd("problem", "t_ramp_f", "%.17e", t_ramp_f, "time to end ramping (reset to -1 when finished)");
        }
    }
#else
    Sigma_gas = sqrt(2.0*PI)*ScaleHg;
#endif

    Npar  = (long)(par_geti("particle","parnumgrid"));
#ifdef FEEDBACK
    Z = par_getd_def("problem","mratio",0.0); /* total mass fraction (may be used in strat_ix3 and strat_ox3) */
#ifdef PLUS_GAS_SELF_GRAVITY
    if (ramp_on == 1) {
        ori_Z = Z;
        new_Z = par_getd_def("problem", "new_Z", Z);
        if (pM->time > t_ramp_i) { // for a restart, pM->time has been updated
            Real linear_ramp_ratio = (pM->time - t_ramp_i) / t_ramp;
            Z = ori_Z + linear_ramp_ratio * (new_Z - ori_Z);
            rho_0 = ori_rho_0 + linear_ramp_ratio * (new_rho_0 - ori_rho_0);
        }
        pwind = par_getd_def("problem","pwind",0.0);   /* power law index */
        ep = (Real*)calloc_1d_array(npartypes, sizeof(Real)); // now a global var
        epsum = 0.0; // now a global var
        for (i=0; i<npartypes; i++) {
            ep[i] = pow(grproperty[i].rad,pwind);
            epsum += ep[i];
        }
        for (i=0; i<npartypes; i++) {
            ep[i] = Z*ep[i]/epsum;
            grproperty[i].m = Sigma_gas/Lz*ep[i] * pG->Nx[0]*pG->Nx[1]*pG->Nx[2]/Npar;
        }
    }
#endif
#else
    Z = 0.0;
#endif
    nlis = par_geti_def("problem","nlis",pG->Nx[0]*pG->Nx[1]*pG->Nx[2]);
    ntrack = par_geti_def("problem","ntrack",2000);

    dump_history_enroll(hst_rho_Vx_dVy, "<rho Vx dVy>");

    /* If using outflow boundaries, have to enroll them here too */
    if (zbc_out == 1) {
        set_bvals_particle_fun(left_x3, strat_ix3);
        set_bvals_particle_fun(right_x3, strat_ox3);
    }

    /* Calculate total mass on mesh */
    dVol = pG->dx1 * pG->dx2 * pG->dx3;
    for (k=pG->ks; k<=pG->ke; k++) {
        for (j=pG->js; j<=pG->je; j++) {
            for (i=pG->is; i<=pG->ie; i++) {
                mtot += pG->U[k][j][i].d;
#ifdef PLUS_GAS_SELF_GRAVITY
                if (ramp_on == 1) {
                    cc_pos(pG,i,j,k,&x1,&x2,&x3);
                    new_mtot += new_rho_0 * exp(-x3*x3/2. * (four_pi_G_par * new_rho_0 + 1) - four_pi_G_par/2.*new_Z*fabs(x3));
                }
#endif
            }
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
        /* calculate the mass conversion ratio
         * In 2D version, mass = my_mtot / domain_volume, which doesn't make sense. It could "mean" mass in unit volume.
         * However, rho_gas drops with z, so it is not the actual "mean". The same fix is also applied to mass_cons()
         */
        mass = my_mtot;
    }

#ifdef MPI_PARALLEL
    ierr = MPI_Bcast(&(mass), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

#ifdef REPLENISH_GAS_EXACTLY
    ath_pout(4, "obtained total gas mass in domain: %22.16e\n", pG->gas_mtot);
    mass = pG->gas_mtot;
#endif

#ifdef PLUS_GAS_SELF_GRAVITY
    if (ramp_on == 1) {
        new_mtot *= dVol;
#ifdef MPI_PARALLEL
        ierr = MPI_Reduce(&(new_mtot), &(my_new_mtot), 1, MPI_DOUBLE, MPI_SUM, 0, pD->Comm_Domain);
#else
        my_new_mtot = new_mtot;
#endif
        if(myID_Comm_world==0) {  /* I'm the parent */
            new_mass = my_new_mtot;
        }
#ifdef MPI_PARALLEL
        ierr = MPI_Bcast(&(new_mass), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
        if (pM->time > t_ramp_i) {
            mass = pG->gas_mtot + (pM->time - t_ramp_i) / t_ramp * (new_mass - pG->gas_mtot);
        }
    }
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

        dVol = pG->dx1 * pG->dx2 * pG->dx3;
        for (k=pG->ks; k<=pG->ke; k++) {
            for (j=pG->js; j<=pG->je; j++) {
                for (i=pG->is; i<=pG->ie; i++) {
                    mtot += pG->U[k][j][i].d;
                }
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
    return pG->U[k][j][i].M1*pG->U[k][j][i].M2/pG->U[k][j][i].d;
#else
    return pG->U[k][j][i].M1*(pG->U[k][j][i].M2/pG->U[k][j][i].d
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
    Real z,fac;

    ft->x1 -= 2.0*(vsc1 + vsc2*SQR(x3))*Omega_0;

    if (zbc_out == 1) {
        ft->x3 -= SQR(Omega_0)*x3;
    } else {
        if(x3 > ztop)
            z = x3-Lz;
        else if (x3 < zbtm)
            z = x3+Lz;
        else
            z = x3;
        fac = Lg/(0.5*Lz+Lg-fabs(z));
        ft->x3 -= SQR(Omega_0)*z*(1.0-SQR(fac)*fac); /* 3rd order sharp */
        //  ft->x3 -= SQR(Omega_0)*z*(1.0-SQR(fac));  /* 2nd order sharp */
    }

    return;
}
#endif

void Userwork_in_loop(MeshS *pM)
{
    GridS *pG;
    int nl,nd,i,j,k;
    Real mratio; // mratio is NOT a global var
    Real linear_ramp_ratio = 0;

    /* Enforce mass conservation */
    mratio = mass_cons(pM);

#ifdef PLUS_GAS_SELF_GRAVITY
    if (ramp_on == 1 && pM->time >= t_ramp_i) {
        pG = pM->Domain[0][0].Grid;
        if (pM->time + pM->dt >= t_ramp_f) {
            par_setd("problem","rho_0","%.17e",new_rho_0,"gas midplane density from numerical sln");
            rho_0 = new_rho_0;
            par_setd("problem", "mratio", "%.17e", new_Z, "total particle to gas mass ratio");
            Z = new_Z;
            mass = new_mass;
            par_setd("problem", "Sigma_box", "%.17e", mass, "Sigma_gas,box / Sigma_gas, the latter is 1");
#ifdef REPLENISH_GAS_EXACTLY
            pG->gas_mtot = new_mass;
#endif
            ath_pout(0, "After ramping-up, Z=%22.16e, rho_0=%22.16e, Sigma_box=%22.16e\n", Z, rho_0, pG->gas_mtot);
            ramp_on = 0;
            par_setd("problem", "ramp_on", "%d", ramp_on, "status flag for ramping up Z and rho_0");
            par_setd("problem", "t_ramp_i", "%.1f", -1.0, "time to start ramping (reset to -1 when finished)");
            par_setd("problem", "t_ramp_f", "%.1f", -1.0, "time to end ramping (reset to -1 when finished)");
        } else {
            /* RL: Numerical solution shows that rho_0 and Sigma_box just linearly scale with Z (different slopes).
             *     Here we use pM->time + pM->dt b/c time is updated after Userwork_in_loop. In this way, we can
             *     restore the intermediate values of rho_0, Z, and mass for a restart with pM->time. The old dt
             *     is not stored in rst files.
             */
            linear_ramp_ratio = (pM->time + pM->dt - t_ramp_i) / t_ramp;
            rho_0 = ori_rho_0 + linear_ramp_ratio * (new_rho_0 - ori_rho_0);
            Z = ori_Z + linear_ramp_ratio * (new_Z - ori_Z);
            mass_last_step = mass;
            mass = pG->gas_mtot + linear_ramp_ratio * (new_mass - pG->gas_mtot);
        }
        mratio *= mass / mass_last_step;
        // reset particle mass
        epsum = 0.0; // now a global var
        for (i=0; i<npartypes; i++) {
            ep[i] = pow(grproperty[i].rad,pwind);
            epsum += ep[i];
        }
        for (i=0; i<npartypes; i++) {
            ep[i] = Z*ep[i]/epsum;
            //ath_pout(0, "ep[0] = %.7e, grproperty[0].m = %.7e", ep[i], grproperty[i].m);
            grproperty[i].m = Sigma_gas/Lz*ep[i] * pG->Nx[0]*pG->Nx[1]*pG->Nx[2]/Npar;
            //ath_pout(0, "|| after update, ep[0] = %.7e, grproperty[0].m = %.7e\n", ep[i], grproperty[i].m);
        }
        ath_pout(0, "linear_ratio=%.7e, rho_0=%.7e, Z=%.7e, mass_last_step=%.7e, mass=%.7e, grproperty[0].m=%.7e\n", linear_ramp_ratio, rho_0, Z, mass_last_step, mass, grproperty[0].m);
    }
#endif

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
        z = x3;
        phi += 0.5*SQR(Omega_0*z);
    } else {
        if(x3 > ztop)
            z=x3-Lz;
        else if (x3 < zbtm)
            z=x3+Lz;
        else
            z=x3;

        phi += 0.5*SQR(Omega_0*z);

        /* smooth the potential at domain edges */
        z0 = 0.5*Lz+Lg;
        z = fabs(z); // RL: fix a bug: add fabs() to calculate correct potential
        phi -= SQR(Omega_0*Lg)*Lg*(2.0*z-z0)/(2.0*SQR(z0-z)); /* 3rd order sharp */
        //  phi -= SQR(Omega_0*Lg)*(z/(z0-z)+log(z0/(z0-z))); /* 2nd order sharp */
    }
    return phi;
}

/*! \fn static void strat_ix3(GridS *pG)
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

static void strat_ix3(GridS *pG)
{
    int ks = pG->ks;
    int i,j,k;
    Real x1,x2,x3;
    Real press,pressks,csq;
    static Real x3b;

    x3b = zbtm+0.5*pG->dx3;

    for (k=1; k<=nghost; k++) {
        for (j=jlp; j<=jup; j++) {
            for (i=ilp; i<=iup; i++) {
                cc_pos(pG,i,j,ks-k,&x1,&x2,&x3);
                /* First calculate the effective gas temperature in the last physical zone */
#ifdef ADIABATIC
                pressks = pG->U[ks][j][i].E - 0.5*(SQR(pG->U[ks][j][i].M1)
                                                   + SQR(pG->U[ks][j][i].M2)
                                                   + SQR(pG->U[ks][j][i].M3))/pG->U[ks][j][i].d;
                pressks *= Gamma_1;
                pressks = MAX(pressks,TINY_NUMBER);
                csq = pressks/pG->U[ks][j][i].d;
#else
                csq = Iso_csound2;
#endif /* ADIABATIC */
                /* Now extrapolate the density to balance gravity assuming a constant temperature in the ghost zones */
#ifdef PARTICLE_SELF_GRAVITY_AS_FEEDBACK
#ifdef PLUS_GAS_SELF_GRAVITY
                pG->U[ks-k][j][i].d = pG->U[ks][j][i].d*exp(-(x3*x3-x3b*x3b)/2. * (four_pi_G_par*rho_0+1) - four_pi_G_par/2.*Z*(fabs(x3)-fabs(x3b)));
#else
                pG->U[ks-k][j][i].d = pG->U[ks][j][i].d*exp(-(x3*x3-x3b*x3b)/(2.0*csq/(Omega_0*Omega_0)) - sqrt(2*PI)*Z*four_pi_G_par*(fabs(x3)-fabs(x3b))/(2.0*Iso_csound/Omega_0));
#endif
#else
                pG->U[ks-k][j][i].d = pG->U[ks][j][i].d*exp(-(x3*x3-x3b*x3b)/(2.0*csq/(Omega_0*Omega_0)));
#endif
                /* Copy the velocities, but not the momenta --- important because of the density extrapolation above */
                pG->U[ks-k][j][i].M1 = pG->U[ks][j][i].M1/pG->U[ks][j][i].d*pG->U[ks-k][j][i].d;
                pG->U[ks-k][j][i].M2 = pG->U[ks][j][i].M2/pG->U[ks][j][i].d*pG->U[ks-k][j][i].d;
                /* If there's inflow into the grid, set the normal velocity to zero */
                if (pG->U[ks][j][i].M3 >= 0.0) {
                    pG->U[ks-k][j][i].M3 = 0.0;
                } else {
                    pG->U[ks-k][j][i].M3 = pG->U[ks][j][i].M3/pG->U[ks][j][i].d*pG->U[ks-k][j][i].d;
                }
#ifdef ADIABATIC
                press = pG->U[ks-k][j][i].d*csq;
                pG->U[ks-k][j][i].E = press/Gamma_1
                + 0.5*(SQR(pG->U[ks-k][j][i].M1) + SQR(pG->U[ks-k][j][i].M2)
                       + SQR(pG->U[ks-k][j][i].M3))/pG->U[ks-k][j][i].d;
#endif /* ADIABATIC */
            }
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

static void strat_ox3(GridS *pG)
{
    int ke = pG->ke;
    int i,j,k;
    Real x1,x2,x3;
    Real press,presske,csq;
    static Real x3t;

    x3t = ztop-0.5*pG->dx3;

    for (k=1; k<=nghost; k++) {
        for (j=jlp; j<=jup; j++) {
            for (i=ilp; i<=iup; i++) {
                cc_pos(pG,i,j,ke+k,&x1,&x2,&x3);
#ifdef ADIABATIC
                presske = pG->U[ke][j][i].E - 0.5*(SQR(pG->U[ke][j][i].M1)
                                                   + SQR(pG->U[ke][j][i].M2)
                                                   + SQR(pG->U[ke][j][i].M3))/pG->U[ke][j][i].d;
                presske *= Gamma_1;
                presske = MAX(presske,TINY_NUMBER);
                csq = presske/pG->U[ke][j][i].d;
#else
                csq = Iso_csound2;
#endif /* ADIABATIC */
                /* Now extrapolate the density to balance gravity assuming a constant temperature in the ghost zones */
#ifdef PARTICLE_SELF_GRAVITY_AS_FEEDBACK
#ifdef PLUS_GAS_SELF_GRAVITY
                pG->U[ke+k][j][i].d = pG->U[ke][j][i].d*exp(-(x3*x3-x3t*x3t)/2. * (four_pi_G_par*rho_0+1) - four_pi_G_par/2.*Z*(fabs(x3)-fabs(x3t)));
#else
                pG->U[ke+k][j][i].d = pG->U[ke][j][i].d*exp(-(x3*x3-x3t*x3t)/(2.0*csq/(Omega_0*Omega_0)) - sqrt(2*PI)*Z*four_pi_G_par*(fabs(x3)-fabs(x3t))/(2.0*Iso_csound/Omega_0));
#endif
#else
                pG->U[ke+k][j][i].d = pG->U[ke][j][i].d*exp(-(x3*x3-x3t*x3t)/(2.0*csq/(Omega_0*Omega_0)));
#endif
                /* Copy the velocities, but not the momenta --- important because of the density extrapolation above */
                pG->U[ke+k][j][i].M1 = pG->U[ke][j][i].M1/pG->U[ke][j][i].d*pG->U[ke+k][j][i].d;
                pG->U[ke+k][j][i].M2 = pG->U[ke][j][i].M2/pG->U[ke][j][i].d*pG->U[ke+k][j][i].d;
                /* If there's inflow into the grid, set the normal velocity to zero */
                if (pG->U[ke][j][i].M3 <= 0.0) {
                    pG->U[ke+k][j][i].M3 = 0.0;
                } else {
                    pG->U[ke+k][j][i].M3 = pG->U[ke][j][i].M3/pG->U[ke][j][i].d*pG->U[ke+k][j][i].d;
                }

#ifdef ADIABATIC
                press = pG->U[ke+k][j][i].d*csq;
                pG->U[ke+k][j][i].E = press/Gamma_1
                + 0.5*(SQR(pG->U[ke+k][j][i].M1) + SQR(pG->U[ke+k][j][i].M2)
                       + SQR(pG->U[ke+k][j][i].M3))/pG->U[ke+k][j][i].d;
#endif /* ADIABATIC */    
            }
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
