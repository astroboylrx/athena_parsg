#ifndef PARTICLES_PROTOTYPES_H
#define PARTICLES_PROTOTYPES_H
#include "../copyright.h"
/*============================================================================*/
/*! \file prototypes.h
 *  \brief Prototypes for all public functions in the /src/particles dir      */
/*============================================================================*/
#include <stdio.h>
#include <stdarg.h>
#include "../athena.h"
#include "../defs.h"

#include "../config.h"

#ifdef PARTICLES

/* bvals_particle.c */
void bvals_particle(DomainS *pD);
#ifdef FARGO
void advect_particles(DomainS *pD);
#endif
void bvals_particle_init(MeshS *pM);
void set_bvals_particle_fun(enum BCDirection dir, VGFun_t prob_bc);
void bvals_final_particle(MeshS *pM);
void bvals_particle_destruct(MeshS *pM);
void bvals_particle_self_gravity_shear_destruct(void);

/* bvals_particle_self_gravity.c */
#ifdef PARTICLE_SELF_GRAVITY
void bvals_particle_self_gravity_init(MeshS *pM);
void bvals_particle_self_gravity_shear_init(MeshS *pM);
void bvals_particle_self_gravity(DomainS *pD);
#endif

/* dump_particle_history.c */
void dump_particle_history(MeshS *pM, OutputS *pOut);
void dump_parhistory_enroll(const Parfun_t pfun, const char *label, const int set);

/* exchange.c */
void exchange_gpcouple(DomainS *pD, short lab);
void exchange_gpcouple_init(MeshS *pM);
void exchange_gpcouple_fun(enum BCDirection dir, VGFun_t prob_bc);
void exchange_gpcouple_destruct(MeshS *pM);

/* init_particle.c */
void init_particle(MeshS *pM);
void particle_destruct(MeshS *pM);
void particle_realloc(GridS *pG, long n);
#ifdef PARTICLE_SELF_GRAVITY
void particle_self_gravity_destruct(void);
#endif

/* integrators_particle.c */
void Integrate_Particles(DomainS *pD);
void int_par_exp   (DomainS *pD, GridS *pG, GrainS *curG, Real3Vect cell1,
                    Real *dv1, Real *dv2, Real *dv3, Real *ts, int p);
void int_par_semimp(DomainS *pD, GridS *pG, GrainS *curG, Real3Vect cell1,
#ifdef SECOND_ORDER_PARTICLE_SELF_GRAVITY
                    Real3Vect *xhalf,
#endif
                    Real *dv1, Real *dv2, Real *dv3, Real *ts, int p);
void int_par_fulimp(DomainS *pD, GridS *pG, GrainS *curG, Real3Vect cell1,
                    Real *dv1, Real *dv2, Real *dv3, Real *ts, int p);
#ifdef FEEDBACK
void feedback_predictor(DomainS *pD);
void feedback_corrector(GridS *pG, GrainS *gri, GrainS *grf, Real3Vect cell1,
#ifdef SECOND_ORDER_PARTICLE_SELF_GRAVITY
                        Real3Vect xhalf,
#endif
                        Real dv1, Real dv2, Real dv3, Real ts, int p);
#endif

/* output_particle.c */
void particle_to_grid(DomainS *pD, PropFun_t par_prop);
void dump_particle_binary(MeshS *pM, OutputS *pOut);
int  property_all(const GrainS *gr, const GrainAux *grsub);

/* self_gravity_particle.c */
#ifdef PARTICLE_SELF_GRAVITY
VDFun_t particle_self_gravity_init(MeshS *pM);
#ifdef PARTICLE_SELF_GRAVITY_USING_FFT
void selfg_particle_fft_2d_init(MeshS *pM);
void selfg_particle_fft_2d(DomainS *pD);
void selfg_particle_fft_3d_init(MeshS *pM);
void selfg_particle_fft_3d(DomainS *pD);
#endif
#ifdef PARTICLE_SELF_GRAVITY_USING_FFT_OBC
void selfg_particle_fft_obc_2d_init(MeshS *pM);
void selfg_particle_fft_obc_2d(DomainS *pD);
void selfg_particle_fft_obc_3d_init(MeshS *pM);
void selfg_particle_fft_obc_3d(DomainS *pD);
#endif
#ifdef PARTICLE_SELF_GRAVITY_USING_FFT_DISK
void selfg_particle_fft_disk_2d_init(MeshS *pM);
void selfg_particle_fft_disk_2d(DomainS *pD);
void selfg_particle_fft_disk_3d_init(MeshS *pM);
void selfg_particle_fft_disk_3d(DomainS *pD);
#endif
void distr_mass(DomainS *pD, Real mass, Real weight[3][3][3], int is, int js, int ks);
void Calculate_Force_SG(DomainS *pD);
Real3Vect Get_Force_SG(GridS *pG, Real x1, Real x2, Real x3, Real3Vect cell1);
Real3Vect Get_Force_SG_Direct(GridS *pG, Real x1, Real x2, Real x3, int p);
#ifdef PARTICLE_SELF_GRAVITY_ON_GAS
void particle_selfg_fc(DomainS *pD);
#endif
#endif

/* utils_particle.c */
void get_gasinfo(GridS *pG);

void getwei_linear(GridS *pG, Real x1, Real x2, Real x3, Real3Vect cell1,
                   Real weight[3][3][3], int *is, int *js, int *ks);
void getwei_TSC   (GridS *pG, Real x1, Real x2, Real x3, Real3Vect cell1,
                   Real weight[3][3][3], int *is, int *js, int *ks);
void getwei_QP    (GridS *pG, Real x1, Real x2, Real x3, Real3Vect cell1,
                   Real weight[3][3][3], int *is, int *js, int *ks);

int getvalues(GridS *pG, Real weight[3][3][3], int is, int js, int ks,
#ifndef FEEDBACK
              Real *rho, Real *u1, Real *u2, Real *u3, Real *cs
#else
              Real *rho, Real *u1,  Real *u2, Real *u3, Real *cs, Real *stiff
#endif
);

Real get_ts_epstein(GridS *pG, int type, Real rho, Real cs, Real vd);
Real get_ts_general(GridS *pG, int type, Real rho, Real cs, Real vd);
Real get_ts_fixed  (GridS *pG, int type, Real rho, Real cs, Real vd);

#ifdef FEEDBACK
void feedback_clear(GridS *pG);
void distrFB_pred(GridS *pG, Real weight[3][3][3], int is, int js, int ks,
#ifndef BAROTROPIC
                  Real3Vect fb, Real stiffness, Real Elosspar
#else
                  Real3Vect fb, Real stiffness
#endif
);
void distrFB_corr(GridS *pG, Real weight[3][3][3], int is, int js, int ks,
                  Real3Vect fb, Real Elosspar);
#endif
void shuffle(GridS *pG);

#endif /* PARTICLES */
#endif /* PARTICLES_PROTOTYPES_H */
