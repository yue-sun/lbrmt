#ifndef LATTICE_HH
#define LATTICE_HH

#include <cmath>
#include <cstdio>
#include <vector>

#include "ref_map.hh"

// LB sound speed constants
static const double cs2=1./3,cs4=1./9;
// Weights for D2Q9 model
static const double w0=4./9,w1=1./9,w2=1./36;

class lattice {
    public:
        /***************** Lattice Boltzmann method variables. *****************/
        /** Macroscopic hydro variables. */
        double rho,ux,uy;
        /** Populations at current state. */
        double f0,f1,f2,f3,f4,f5,f6,f7,f8;
        /** Equilibrium populations of the initial state, then the streamed populations. */
        double feq0,feq1,feq2,feq3,feq4,feq5,feq6,feq7,feq8;
        /** Smooth flux correction of the last collision (stored, so that it is rounded on its own). */
        double fc0,fc1,fc2,fc3,fc4,fc5,fc6,fc7,fc8;
        /** Net (smooth Heavisided solid and fluid) external force density. */
        double Fx,Fy;
        /** Magnitude of solid stress. */
        double ss;
        /** Obstacle flag. */
        bool obs;

        /***************** Reference map technique variables. ******************/
        /** A multimaps pointer to all ref_map objects. */
        ref_map* mmap;
        /** Counter of the mmap array, i.e. number of current ref_map objects. */
        int counter_mmap;
        /** Max length of the mmap array, can be continuously doubled. */
        int max_mmap;
        /** Components of solid stress. */
        double sla,slb,slc,sld; // solid stress left
        double sba,sbb,sbc,sbd; // solid stress right
        /** Total solid fraction. */
        double total_lambda;
        /** Left and bottom determinant of inverse of deformation gradient. */
        double invdetF_left,invdetF_bottom;
        /** Average of the inverse of detF. */
        double avg_invdetF;

        /** Instantiate class object with every field set to zero and an empty mmap array, so that
         * no routine reads uninitialized memory (e.g. delete [] mmap when the array is first grown,
         * or total_lambda in equilibrium() before total_solid_fraction() has run). */
        lattice() : obs(false), mmap(NULL), counter_mmap(0), max_mmap(0) {
            rho=ux=uy=0.;
            f0=f1=f2=f3=f4=f5=f6=f7=f8=0.;
            feq0=feq1=feq2=feq3=feq4=feq5=feq6=feq7=feq8=0.;
            fc0=fc1=fc2=fc3=fc4=fc5=fc6=fc7=fc8=0.;
            Fx=Fy=ss=0.;
            sla=slb=slc=sld=0.;
            sba=sbb=sbc=sbd=0.;
            total_lambda=invdetF_left=invdetF_bottom=avg_invdetF=0.;
        }
        /** Destroy function (not virtual, to keep a node small). */
        ~lattice() {}

        /** Initialize hydro variables with force fields, p.p 249 Kruger's book.
         * \param[in] macro_rho the Heavisided macroscopic density.
         * \param[in] macro_ux the x component of macroscopic velocity.
         * \param[in] macro_uy the y component of macroscopic velocity.
         * \param[in] fx_h the x component of Heavisided external force density.
         * \param[in] fy_h the y component of Heavisided external force density. */
        inline void init_hydro(double macro_rho,double macro_ux,double macro_uy,double fx_h,double fy_h) {
            rho=macro_rho;
            ux=macro_ux-0.5/rho*fx_h;
            uy=macro_uy-0.5/rho*fy_h;
        }

        /** Initialize hydro variables to equilibrium. */
        inline void init_pop() {
            f0=feq0;
            f1=feq1;
            f2=feq2;
            f3=feq3;
            f4=feq4;
            f5=feq5;
            f6=feq6;
            f7=feq7;
            f8=feq8;
        }

        /** Calculate updated macroscopic hydro variables rho, ux and uy with the 
         * smoothed force densities, p.p 233 Kruger's book. */
        inline void hydro() {
            rho=f0+f1+f2+f3+f4+f5+f6+f7+f8;
            ux=1./rho*(f1+f5+f8-f3-f6-f7)+0.5/rho*Fx;
            uy=1./rho*(f2+f5+f6-f4-f7-f8)+0.5/rho*Fy;
        }

        /** Calculate the equilibrium populations of the initial state into feq.
         * \param[in] drho target density difference. */
        inline void equilibrium(double drho) {
            double uxsq=ux*ux;
            double uysq=uy*uy;
            double usq=uxsq+uysq;

            // Smooth flux correction
            fc1=w1*drho;
            fc2=w1*drho;
            fc3=w1*drho;
            fc4=w1*drho;
            fc5=w2*drho;
            fc6=w2*drho;
            fc7=w2*drho;
            fc8=w2*drho;
            fc0=-fc1-fc2-fc3-fc4-fc5-fc6-fc7-fc8;

            feq0=w0*rho*(1.-0.5*usq/cs2)                                       -fc0;
            feq1=w1*rho*(1.+ux/cs2+0.5*uxsq/cs4-0.5*usq/cs2)                   -fc1;
            feq2=w1*rho*(1.+uy/cs2+0.5*uysq/cs4-0.5*usq/cs2)                   -fc2;
            feq3=w1*rho*(1.-ux/cs2+0.5*uxsq/cs4-0.5*usq/cs2)                   -fc3;
            feq4=w1*rho*(1.-uy/cs2+0.5*uysq/cs4-0.5*usq/cs2)                   -fc4;
            feq5=w2*rho*(1.+( ux+uy)/cs2+0.5*( ux+uy)*( ux+uy)/cs4-0.5*usq/cs2)-fc5;
            feq6=w2*rho*(1.+(-ux+uy)/cs2+0.5*(-ux+uy)*(-ux+uy)/cs4-0.5*usq/cs2)-fc6;
            feq7=w2*rho*(1.+(-ux-uy)/cs2+0.5*(-ux-uy)*(-ux-uy)/cs4-0.5*usq/cs2)-fc7;
            feq8=w2*rho*(1.+( ux-uy)/cs2+0.5*( ux-uy)*( ux-uy)/cs4-0.5*usq/cs2)-fc8;
        }

        /** Relax the populations for the next timestep: the equilibrium populations with the smooth
         * flux correction, Guo's forcing term (pp. 236-237 of Kruger's book) and the BGK collision.
         * \param[in] drho target density difference.
         * \param[in] invtau 1/tau. */
        inline void collide(double drho,double invtau) {
            double uxsq=ux*ux;
            double uysq=uy*uy;
            double usq=uxsq+uysq;

            // Smooth flux correction
            fc1=w1*drho;
            fc2=w1*drho;
            fc3=w1*drho;
            fc4=w1*drho;
            fc5=w2*drho;
            fc6=w2*drho;
            fc7=w2*drho;
            fc8=w2*drho;
            fc0=-fc1-fc2-fc3-fc4-fc5-fc6-fc7-fc8;

            // Equilibrium populations
            double e0=w0*rho*(1.-0.5*usq/cs2)                                       -fc0;
            double e1=w1*rho*(1.+ux/cs2+0.5*uxsq/cs4-0.5*usq/cs2)                   -fc1;
            double e2=w1*rho*(1.+uy/cs2+0.5*uysq/cs4-0.5*usq/cs2)                   -fc2;
            double e3=w1*rho*(1.-ux/cs2+0.5*uxsq/cs4-0.5*usq/cs2)                   -fc3;
            double e4=w1*rho*(1.-uy/cs2+0.5*uysq/cs4-0.5*usq/cs2)                   -fc4;
            double e5=w2*rho*(1.+( ux+uy)/cs2+0.5*( ux+uy)*( ux+uy)/cs4-0.5*usq/cs2)-fc5;
            double e6=w2*rho*(1.+(-ux+uy)/cs2+0.5*(-ux+uy)*(-ux+uy)/cs4-0.5*usq/cs2)-fc6;
            double e7=w2*rho*(1.+(-ux-uy)/cs2+0.5*(-ux-uy)*(-ux-uy)/cs4-0.5*usq/cs2)-fc7;
            double e8=w2*rho*(1.+( ux-uy)/cs2+0.5*( ux-uy)*( ux-uy)/cs4-0.5*usq/cs2)-fc8;

            // Second-order force discretization in velocity space
            double Fxux=Fx*ux;
            double Fyuy=Fy*uy;
            double Fdotu=Fxux+Fyuy;
            double F0=w0*(-Fdotu/cs2);
            double F1=w1*( Fx/cs2+Fxux/cs4-Fdotu/cs2);
            double F2=w1*( Fy/cs2+Fyuy/cs4-Fdotu/cs2);
            double F3=w1*(-Fx/cs2+Fxux/cs4-Fdotu/cs2);
            double F4=w1*(-Fy/cs2+Fyuy/cs4-Fdotu/cs2);
            double F5=w2*(( Fx+Fy)/cs2+( Fx+Fy)*( ux+uy)/cs4-Fdotu/cs2);
            double F6=w2*((-Fx+Fy)/cs2+(-Fx+Fy)*(-ux+uy)/cs4-Fdotu/cs2);
            double F7=w2*((-Fx-Fy)/cs2+(-Fx-Fy)*(-ux-uy)/cs4-Fdotu/cs2);
            double F8=w2*(( Fx-Fy)/cs2+( Fx-Fy)*( ux-uy)/cs4-Fdotu/cs2);

            // Collision operator
            double Omega0=-invtau*(f0-e0);
            double Omega1=-invtau*(f1-e1);
            double Omega2=-invtau*(f2-e2);
            double Omega3=-invtau*(f3-e3);
            double Omega4=-invtau*(f4-e4);
            double Omega5=-invtau*(f5-e5);
            double Omega6=-invtau*(f6-e6);
            double Omega7=-invtau*(f7-e7);
            double Omega8=-invtau*(f8-e8);

            // Update populations with collision operator
            f0+=Omega0;
            f1+=Omega1;
            f2+=Omega2;
            f3+=Omega3;
            f4+=Omega4;
            f5+=Omega5;
            f6+=Omega6;
            f7+=Omega7;
            f8+=Omega8;

            // Update populations with source term
            double inv2tau=0.5*invtau;
            f0+=(1.-inv2tau)*F0;
            f1+=(1.-inv2tau)*F1;
            f2+=(1.-inv2tau)*F2;
            f3+=(1.-inv2tau)*F3;
            f4+=(1.-inv2tau)*F4;
            f5+=(1.-inv2tau)*F5;
            f6+=(1.-inv2tau)*F6;
            f7+=(1.-inv2tau)*F7;
            f8+=(1.-inv2tau)*F8;
        }

        /** Update new populations in streaming. */
        inline void update_f() {
            init_pop();
        }
};

#endif