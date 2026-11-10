// #include <algorithm>
#include <climits>
#include <cstring>
#include <string>
#include <time.h>
#include <sys/types.h>
#include <sys/stat.h>
// #include <vector>

#include "flow_model.hh"
#include "frame_io.hh"
#include "lbrmt_2d.hh"

// The blur zone half-width and transition function constants shared by every ref_map
double ref_map::epsilon=0.;
double ref_map::tf1=0.;
double ref_map::tf2=0.;
double ref_map::tf3=0.;
#include "omp.h"
#include "convert_unit.hh"

/** Test whether a double is finite (x-x is NaN unless x is finite).
 * \param[in] x the value to test.
 * \return true if the value is finite, false otherwise. */
static inline bool finite_value(double x) {
    return x-x==0.;
}

/** Number of (k,id) pairs per extrap() thread; -DLBRMT_EXTRAP_NODES_PER_THREAD=1 removes the cap. */
#ifndef LBRMT_EXTRAP_NODES_PER_THREAD
#define LBRMT_EXTRAP_NODES_PER_THREAD 4000
#endif
static const int extrap_nodes_per_thread=LBRMT_EXTRAP_NODES_PER_THREAD;

/** Construct to the lbrmt class.
 * \param[in] rho_f_ the fluid density.
 * \param[in] Re_ the Reynolds number.
 * \param[in] tau_ the relaxation time.
 * \param[in] epsilon_ the blur zone half-width.
 * \param[in] nx_ the number of grid points in the x direction.
 * \param[in] ny_ the number of grid points in the y direction.
 * \param[in] ax_ the lower bound of simulation domain in the x direction.
 * \param[in] bx_ the upper bound of simulation domain in the x direction.
 * \param[in] ay_ the lower bound of simulation domain in the y direction.
 * \param[in] by_ the upper bound of simulation domain in the y direction.
 * \param[in] bctype_ the boundary condition type.
 * \param[in] nobjs_ the number of all solid objects.
 * \param[in] outdir_ the output directory.
 * \param[in] obsfile_ an optional binary file of boolean flags denoting rigid obstacles.
 * \param[in] ux0_ the initial fluid velocity in the x direction.
 * \param[in] uy0_ the initial fluid velocity in the y direction. */
lbrmt_2d::lbrmt_2d(double rho_f_,double Re_,double tau_,double epsilon_,
    int nx_,int ny_,double ax_,double bx_,double ay_,double by_,
    int bctype_,int nobjs_,char *outdir_,
    const char *obsfile_,double ux0_,double uy0_) :
    rho_f(rho_f_), Re(Re_), tau(tau_), nu((tau-0.5)/3.), epsilon(epsilon_),
    nx(nx_), nxb(nx+4), ny(ny_), nyb(ny+4), ax(ax_), bx(bx_), ay(ay_), by(by_),
    bctype(bctype_), ux0(ux0_), uy0(uy0_), nobjs(nobjs_), time(0.),
    checkpoint_interval(0), checkpoint_keep(2), resume_frame(-1), resume_step(0),
    fbase(new lattice[nxb*nyb]), f(fbase+2*nxb+2), obs(new bool[nxb*nyb]()), of_list(new obj_field*[nobjs]),
    thread_list(NULL), thread_offset(NULL), thread_list_count(0),
    extrap_count(INT_MAX), fold_fluid_count(0) {
    // The blur zone of every ref_map, before the first one is created
    ref_map::set_blur_zone(epsilon);
    // Set up output directory
    set_dir(outdir_);
    // Set up rigid obstacles boolean array (value-initialized to no obstacles above)
    if(obsfile_!=NULL) {
        FILE *fb=safe_fopen(obsfile_,"rb");
        safe_fread(obs,sizeof(bool),nxb*nyb,fb,"obstacles");
        fclose(fb);
    }
}

/** Destory the class objects. */
lbrmt_2d::~lbrmt_2d() {
    // Free object-related data
    for(int i=nobjs-1;i>=0;i--) delete of_list[i];
    delete [] of_list;
    delete [] obs;
    // Free ref_map objects
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;
            if(fbase[k].max_mmap>0) delete [] fbase[k].mmap;
        }
    }
    // Free the main grid data structure
    delete [] fbase;
    // Free the extrapolation work arrays
    delete [] thread_list;
    delete [] thread_offset;
    // Free output buffers
    delete [] outdir;
}

/** Add an object to the simulation, creating a new obj_field class for all solid fields.
 * \param[in] o the pointer to the object to add.
 * \param[in] mc the material constants for the solid object.
 * \param[in] oid the object ID. */
void lbrmt_2d::add_object(object *o,mat_const *mc,int oid) {
    // Create the new obj_field class on the list
    of_list[oid]=new obj_field(o,mc,epsilon);
}

/** Initialize reference map for solid nodes. */
void lbrmt_2d::init_remap() {
    // Initialize the obj_field and objects once, before the parallel loop, since these calls
    // write to the shared object
    for(int q=0;q<nobjs;q++) {
        object *o=of_list[q]->obj;
        o->start(*this,of_list[q]);
        o->pre_stress_setup(0.);
    }

#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;

            // Start from an empty mmap list
            fbase[k].counter_mmap=0;

            // Loop over all solid objects, q: object ID
            for(int q=0;q<nobjs;q++) {
                object *o=of_list[q]->obj;
                // Initialize the reference map fields to be the identity map
                double x=ax+i-1.5;
                double y=ay+j-1.5;
                // Initialize the level set values
                double XX,YY;
                o->transform(x,y,XX,YY); // (x,y) world space, (X,Y) object space
                double phi=o->phi(XX,YY);
                // Create ref_map if within the blur zone, storing the world space reference map
                // Nearby objects can share a node, so the mmap list grows as needed
                if(phi<(epsilon<2.?4.*epsilon:2.*epsilon)) push_ref_map(k,ref_map(x,y,phi,q));
            }
        }
    }
}

/** Initialize hydro variables of all nodes.
 * \param[in] rho the macroscopic density.
 * \param[in] macro_ux the x component of macroscopic velocity.
 * \param[in] macro_uy the y component of macroscopic velocity.
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes. */
void lbrmt_2d::init_hydro(double rho,double macro_ux,double macro_uy,double fx_fluid,double fy_fluid) {
#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;

            // Initialize macroscopic quantities to be of fluid
            double rho_h=rho_f,ux_h=macro_ux,uy_h=macro_uy;
            double drho=0.,sum_lambda=0.,total_lambda=0.;
            // Add transition to solids by looping over each object in mmap on one node
            for(int q=0;q<fbase[k].counter_mmap;q++) {
                ref_map &rmap=fbase[k].mmap[q];  
                // Initialize the solid fraction and get solid density from the corresponding object ID's obj_field
                rmap.solid_fraction();
                sum_lambda+=rmap.lambda;
                if(rmap.phi<epsilon) total_lambda+=rmap.lambda;
                double rho_s=of_list[rmap.id]->rho_s;
                // Compute the Heaviside blur density
                drho+=rmap.lambda*(rho_s-rho_f);
            }
            // Where solids overlap, use the lambda-weighted mean solid density (Eq. 31)
            if(sum_lambda>1.) drho/=sum_lambda;
            rho_h+=drho;

            // The force at t=0 is the body force of force_density(); fbase[k] is f[k-2*nxb-2]
            double fx_h,fy_h;
            body_force(i-2,j-2,k-2*nxb-2,total_lambda,fx_fluid,fy_fluid,bctype,fx_h,fy_h);

            // Open channel B.C. (not reachable: convert_cfg() rejects bctype 2)
            if(bctype==2) {
                // Inlet: set velocity
                if(i<2) ux_h=Re*nu/ny;
                // Outlet: set density
                if(i>nx-1) rho_h=rho_f;
            }

            // Convergence study: Taylor–Green vortex decay
            if(bctype==8) {
                double x=ax+i-1.5;
                double y=ay+j-1.5;
                // Real-valued grid scale
                double scale=ny/40.;
                taylor_green(0.,x,y,scale,rho_h,ux_h,uy_h);
            }
            // Initialize hydro variables of each node
            fbase[k].init_hydro(rho_h,ux_h,uy_h,fx_h,fy_h);

            // Add obstacle flags for rigid obstacles
            if(obs[k]) {
                fbase[k].obs=true;
                fbase[k].ux=0.;
                fbase[k].uy=0.;
            } else fbase[k].obs=false;
        }
    }    
}

/** Initialize populations of all nodes. */
void lbrmt_2d::init_pop() {
#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;
            // Call local routine at each node
            fbase[k].init_pop();
        }
    }
}

/** Copy the streamed populations into f, calculate the hydro variables and hold rigid obstacle
 * nodes at rest, in one pass. */
void lbrmt_2d::hydro() {
#pragma omp parallel for
    for(int j=2;j<nyb-2;j++) {
        for(int i=2;i<nxb-2;i++) {
            lattice &node=fbase[j*nxb+i];
            node.update_f();
            node.hydro();
            if(node.obs) {
                node.ux=0.;node.uy=0.;
            }
        }
    }
}

/** Calculate updated reference map field; the run stops if the map of a solid entry folds. */
void lbrmt_2d::remap() {
#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;

            // Label each ref_map solid or fluid from the level set value relabel() set
            for(int q=0;q<fbase[k].counter_mmap;q++) {
                ref_map &rmap=fbase[k].mmap[q];
                rmap.cc=rmap.phi<0.?0:-1;
            }

            // Reset the components of solid stress at each node
            // It should be in compute_stress(), moved here b/c it needs to cover the entire domain
            fbase[k].sla=0.;fbase[k].slb=0.;fbase[k].slc=0.;fbase[k].sld=0.;
            fbase[k].sba=0.;fbase[k].sbb=0.;fbase[k].sbc=0.;fbase[k].sbd=0.;
            fbase[k].Fx=0.;fbase[k].Fy=0.;fbase[k].total_lambda=0.;
            fbase[k].invdetF_left=0.;fbase[k].invdetF_bottom=0.;fbase[k].avg_invdetF=100000001.;
        }
    }

    int folded=0;
#pragma omp parallel for reduction(+:folded)
    for(int j=0;j<ny;j++) {
        for(int i=0;i<nx;i++) {
            int k=j*nxb+i;
            double u=f[k].ux;
            double v=f[k].uy;
            double Xx,Xy,Yx,Yy;

            // Loop over each object in mmap for one node
            for(int q=0;q<f[k].counter_mmap;q++) {
                if(f[k].mmap[q].phi<epsilon) {
                    int id=f[k].mmap[q].id;
                    // Second-order upwinding ENO method
                    if(u>0.) {
                        int id_right=match_id(i+1,j,k+1,id),id_left=match_id(i-1,j,k-1,id),id_left_2=match_id(i-2,j,k-2,id);
                        if(id_right==nobjs||id_left==nobjs||id_left_2==nobjs) {
#pragma omp critical(lbrmt_abort)
                            {
                                fprintf(stderr,"Can't match in remap() u>0, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                                exit(1);
                            }
                        }
                        Xx=eno2(f[k+1].mmap[id_right].X,f[k].mmap[q].X,f[k-1].mmap[id_left].X,f[k-2].mmap[id_left_2].X);
                        Yx=eno2(f[k+1].mmap[id_right].Y,f[k].mmap[q].Y,f[k-1].mmap[id_left].Y,f[k-2].mmap[id_left_2].Y);
                    } else {
                        int id_left=match_id(i-1,j,k-1,id),id_right=match_id(i+1,j,k+1,id),id_right_2=match_id(i+2,j,k+2,id);
                        if(id_left==nobjs||id_right==nobjs||id_right_2==nobjs) {
#pragma omp critical(lbrmt_abort)
                            {
                                fprintf(stderr,"Can't match in remap() u<0, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                                exit(1);
                            }
                        }
                        Xx=-eno2(f[k-1].mmap[id_left].X,f[k].mmap[q].X,f[k+1].mmap[id_right].X,f[k+2].mmap[id_right_2].X);
                        Yx=-eno2(f[k-1].mmap[id_left].Y,f[k].mmap[q].Y,f[k+1].mmap[id_right].Y,f[k+2].mmap[id_right_2].Y);
                    }
                    if(v>0.) {
                        int id_top=match_id(i,j+1,k+nxb,id),id_bottom=match_id(i,j-1,k-nxb,id),id_bottom_2=match_id(i,j-2,k-2*nxb,id);
                        if(id_top==nobjs||id_bottom==nobjs||id_bottom_2==nobjs) {
#pragma omp critical(lbrmt_abort)
                            {
                                fprintf(stderr,"Can't match in remap() v>0, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                                exit(1);
                            }
                        }
                        Xy=eno2(f[k+nxb].mmap[id_top].X,f[k].mmap[q].X,f[k-nxb].mmap[id_bottom].X,f[k-2*nxb].mmap[id_bottom_2].X);
                        Yy=eno2(f[k+nxb].mmap[id_top].Y,f[k].mmap[q].Y,f[k-nxb].mmap[id_bottom].Y,f[k-2*nxb].mmap[id_bottom_2].Y);
                    } else {
                        int id_bottom=match_id(i,j-1,k-nxb,id),id_top=match_id(i,j+1,k+nxb,id),id_top_2=match_id(i,j+2,k+2*nxb,id);
                        if(id_bottom==nobjs||id_top==nobjs||id_top_2==nobjs) {
#pragma omp critical(lbrmt_abort)
                            {
                                fprintf(stderr,"Can't match in remap() v<0, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                                exit(1);
                            }
                        }
                        Xy=-eno2(f[k-nxb].mmap[id_bottom].X,f[k].mmap[q].X,f[k+nxb].mmap[id_top].X,f[k+2*nxb].mmap[id_top_2].X);
                        Yy=-eno2(f[k-nxb].mmap[id_bottom].Y,f[k].mmap[q].Y,f[k+nxb].mmap[id_top].Y,f[k+2*nxb].mmap[id_top_2].Y);
                    }
                    if(f[k].mmap[q].phi<0.) {
                        f[k].mmap[q].cX=u*Xx+v*Xy;  
                        f[k].mmap[q].cY=u*Yx+v*Yy;
                    } else {
                        f[k].mmap[q].cX=0.;  
                        f[k].mmap[q].cY=0.;
                    }
                    
                    // Stop if the map of a solid entry folds; count the folds of fluid entries
                    if(!(Xx*Yy-Xy*Yx>0.)) {
                        if(f[k].mmap[q].cc==0) {
#pragma omp critical(lbrmt_abort)
                            {
                                fprintf(stderr,"Folded reference map (det<=0) of a solid in remap(), t=%g, id=%d, i=%d, j=%d, phi=%g\n",
                                    time,id,i,j,f[k].mmap[q].phi);
                                exit(1);
                            }
                        } else folded++;
                    }

                    // Compute determinant of deformation gradient tensor
                    double detF=calc_detF(Xx,Xy,Yx,Yy);
                    f[k].mmap[q].detF=detF;
                } else {
                    f[k].mmap[q].cX=0.;  
                    f[k].mmap[q].cY=0.;
                    f[k].mmap[q].detF=1.;
                }
            }
        }
    }
    fold_fluid_count+=folded;

#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;
            for(int q=0;q<fbase[k].counter_mmap;q++) {
                ref_map &rmap=fbase[k].mmap[q];
                // Call local routine at each node
                rmap.update();
            }
        }
    }
}

/** Extrapolate the reference map values in the blur zone positive direction, by row bands. */
void lbrmt_2d::extrap() {
    int max_ll=ceil(1.5+sqrt(2.)*epsilon+7);

    // Make sure there is one list per thread
    int nt_max=omp_get_max_threads();
    if(nt_max>thread_list_count) {
        delete [] thread_list;
        delete [] thread_offset;
        thread_list=new std::vector<int>[nt_max];
        thread_offset=new int[nt_max+1];
        thread_list_count=nt_max;
    }

    // Use fewer threads when the last call extrapolated few nodes
    int nt_use=extrap_count/extrap_nodes_per_thread;
    if(nt_use<1) nt_use=1;
    if(nt_use>nt_max) nt_use=nt_max;
    extrap_count=0;

#pragma omp parallel num_threads(nt_use)
    {
        int t=omp_get_thread_num(),nt=omp_get_num_threads();
        // Band of rows [jlo,jhi) owned by this thread
        int jlo=t*nyb/nt,jhi=(t+1)*nyb/nt;
        std::vector<int> &l=thread_list[t];
        l.clear();

        // Keep only the solid entries of each list, and collect the solid nodes that seed layer 1
        for(int j=jlo;j<jhi;j++) {
            for(int i=0;i<nxb;i++) {
                int k=j*nxb+i;
                lattice &node=fbase[k];
                int c=0;
                for(int q=0;q<node.counter_mmap;q++) if(node.mmap[q].cc==0) node.mmap[c++]=node.mmap[q];
                node.counter_mmap=c;
                if(i<2||i>=nxb-2||j<2||j>=nyb-2) continue;
                for(int q=0;q<fbase[k].counter_mmap;q++) {
                    if(fbase[k].mmap[q].cc==0) {
                        l.push_back(k);
                        l.push_back(fbase[k].mmap[q].id);
                    }
                }
            }
        }
        gather_layer(t,nt);

        for(int ll=1;ll<=max_ll;ll++) {
            // Scan the previous layer in this band and the two neighboring bands
            int p_lo=0,p_hi=thread_offset[nt]/2;
            if(nt<=nyb) {
                p_lo=thread_offset[t>0?t-1:0]/2;
                p_hi=thread_offset[t<nt-1?t+2:nt]/2;
            }
            l.clear();
            for(int p=p_lo;p<p_hi;p++) {
                int k=layer_list[2*p],id=layer_list[2*p+1],i=k%nxb,j=k/nxb;
                // Add the neighbors in this band
                if(j>0&&j-1>=jlo&&j-1<jhi) add_to_layer(k-nxb,ll,id,l);
                if(j>=jlo&&j<jhi) {
                    if(i>0) add_to_layer(k-1,ll,id,l);
                    if(i<nxb-1) add_to_layer(k+1,ll,id,l);
                }
                if(j<nyb-1&&j+1>=jlo&&j+1<jhi) add_to_layer(k+nxb,ll,id,l);
            }
            gather_layer(t,nt);

            // Set extrapolated reference map values for the current layer
            int p_max=layer_list.size()/2;
#pragma omp for schedule(dynamic,16)
            for(int p=0;p<p_max;p++) {
                int k=layer_list[2*p],id=layer_list[2*p+1],i=k%nxb,j=k/nxb;
                set_layer(i,j,k,id);
            }
        }
    }

    // Relabel with the level set of the new reference map (Algorithm 1, line 8)
    relabel();
}

/** Re-evaluate the level set and solid fraction of every ref_map from its reference map
 * (Algorithm 1, line 8); remap() relabels cc from them at the next step. */
void lbrmt_2d::relabel() {
#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;
            for(int q=0;q<fbase[k].counter_mmap;q++) {
                ref_map &rmap=fbase[k].mmap[q];
                object *o=of_list[rmap.id]->obj;
                double xx,yy;
                o->transform(rmap.X,rmap.Y,xx,yy); // (rmap.X,rmap.Y) world space, (xx,yy) object space
                rmap.phi=o->phi(xx,yy);
                rmap.solid_fraction();
            }
        }
    }
}

/** Calculate the total solid fractions for all objects. */
void lbrmt_2d::total_solid_fraction() {
#pragma omp parallel for
    for(int j=-2;j<ny+2;j++) {
        for(int i=-2;i<nx+2;i++) {
            int k=j*nxb+i;

            double temp_tsf=0.;
            // Loop over each object in mmap for one node
            for(int q=0;q<f[k].counter_mmap;q++) {
                ref_map &rmap=f[k].mmap[q];
                if(rmap.phi<epsilon) temp_tsf+=rmap.lambda;
            }
            f[k].total_lambda=temp_tsf;
        }
    }
}

/** Calculate all stress for all solid nodes, on the edges with an endpoint in a blur zone, including
 * the edges on all four walls. Where solids overlap, an edge's stress is divided by the edge's total
 * solid fraction (Eq. 31). */
void lbrmt_2d::compute_stress() {
    // Perform any object-specific calculations prior to the stress computation
    for(int q=0;q<nobjs;q++) {
        object *o=of_list[q]->obj;
        o->pre_stress_setup(time);
    }

#pragma omp parallel for
    for(int j=0;j<=ny;j++) {
        for(int i=0;i<=nx;i++) {
            // The buffer column i=nx builds only left edges and the row j=ny only bottom edges
            bool has_left=j<ny,has_bottom=i<nx;
            if(!has_left&&!has_bottom) continue;
            int k=j*nxb+i;

            // Total solid fraction of the left and bottom edges (Eq. 31)
            double weight_left=0.,weight_bottom=0.;
            if(f[k].counter_mmap>1) {
                for(int q=0;q<f[k].counter_mmap;q++) {
                    ref_map &rmap_center=f[k].mmap[q];
                    if(has_left&&edge_in_blur<true>(i,j,k,rmap_center)) weight_left+=edge_weight<true>(i,j,k,rmap_center);
                    if(has_bottom&&edge_in_blur<false>(i,j,k,rmap_center)) weight_bottom+=edge_weight<false>(i,j,k,rmap_center);
                }
            }

            // Loop over each object in mmap for one node
            for(int q=0;q<f[k].counter_mmap;q++) {
                ref_map &rmap_center=f[k].mmap[q];

                // Build the edges with an endpoint in the blur zone
                bool build_left=has_left&&edge_in_blur<true>(i,j,k,rmap_center);
                bool build_bottom=has_bottom&&edge_in_blur<false>(i,j,k,rmap_center);
                if(!build_left&&!build_bottom) continue;
                int id=rmap_center.id;
                object *o=of_list[id]->obj;
                double G=of_list[id]->G;

                // Solid stress, then collision stress when mmap has more than one ref_map
                if(build_left) {
                    solid_stress<true>(i,j,k,id,rmap_center,o,G,weight_left);
                    if(f[k].counter_mmap>1) collision_stress<true>(i,j,k,id,q,rmap_center,o,G);
                }
                if(build_bottom) {
                    solid_stress<false>(i,j,k,id,rmap_center,o,G,weight_bottom);
                    if(f[k].counter_mmap>1) collision_stress<false>(i,j,k,id,q,rmap_center,o,G);
                }
            }
        }
    }
}

/** Helper function to calculate penalized-incompressible solid stress tensor; stops if the map folds.
 * \param[in] i the x index.
 * \param[in] j the y index.
 * \param[in] k the index of solid node in the f array.
 * \param[in] id the object ID.
 * \param[in] rmap_center the reference to the center ref_map object.
 * \param[in] o the pointer to the object.
 * \param[in] G the shear modulus of the object.
 * \param[in] edge_total the total solid fraction of the edge, dividing the stress above 1 (Eq. 31). */
template<bool left>
void lbrmt_2d::solid_stress(int i,int j,int k,int id,ref_map &rmap_center,object *o,double G,double edge_total) {
    double phiv;                // the half-edge level set value
    double X,Y,Xx,Xy,Yx,Yy;     // the components of the Jacobian
    double BP11,BP12,BP21,BP22; // the components of the deviatoric part of FFT
    double invdetF;
    double J;                   // the determinant of the deformation gradient F and pow(J,-5./3)
    double sf;                  // the coefficient to smooth out blur zone solid stress at half-edge

    // Compute the edge-based reference map and deformation gradient tensor 
    if(left) {
        // Instantiate the five neighboring nodes for stress computation (six in total)
        // Look up the neighbors' entries before binding references
        int q_left=match_id(i-1,j,k-1,id);
        int q_lower_left=match_id(i-1,j-1,k-1-nxb,id);
        int q_upper_left=match_id(i-1,j+1,k-1+nxb,id);
        int q_lower_center=match_id(i,j-1,k-nxb,id);
        int q_upper_center=match_id(i,j+1,k+nxb,id);
        if(q_left==nobjs||q_lower_left==nobjs||q_upper_left==nobjs
            ||q_lower_center==nobjs||q_upper_center==nobjs) {
#pragma omp critical(lbrmt_abort)
            {
                fprintf(stderr,"Can't match in solid_stress() left, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                exit(1);
            }
        }
        ref_map &rmap_left=f[k-1].mmap[q_left];
        ref_map &rmap_lower_left=f[k-1-nxb].mmap[q_lower_left];
        ref_map &rmap_upper_left=f[k-1+nxb].mmap[q_upper_left];
        ref_map &rmap_lower_center=f[k-nxb].mmap[q_lower_center];
        ref_map &rmap_upper_center=f[k+nxb].mmap[q_upper_center];
        // Calculate half-edge reference map
        phiv=0.5*(rmap_center.phi+rmap_left.phi);
        X=0.5*(rmap_center.X+rmap_left.X);
        Y=0.5*(rmap_center.Y+rmap_left.Y);
        // Calculate the components of the Jacobian using second-order finite difference method
        Xx=rmap_center.X-rmap_left.X;
        Yx=rmap_center.Y-rmap_left.Y;
        Xy=(rmap_upper_center.X+rmap_upper_left.X-rmap_lower_center.X-rmap_lower_left.X)*0.25;
        Yy=(rmap_upper_center.Y+rmap_upper_left.Y-rmap_lower_center.Y-rmap_lower_left.Y)*0.25;
    } else {
        // Instantiate the five neighboring nodes for stress computation (six in total)
        // Look up the neighbors' entries before binding references
        int q_lower_center=match_id(i,j-1,k-nxb,id);
        int q_left=match_id(i-1,j,k-1,id);
        int q_right=match_id(i+1,j,k+1,id);
        int q_lower_left=match_id(i-1,j-1,k-1-nxb,id);
        int q_lower_right=match_id(i+1,j-1,k+1-nxb,id);
        if(q_lower_center==nobjs||q_left==nobjs||q_right==nobjs
            ||q_lower_left==nobjs||q_lower_right==nobjs) {
#pragma omp critical(lbrmt_abort)
            {
                fprintf(stderr,"Can't match in solid_stress() right, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                exit(1);
            }
        }
        ref_map &rmap_lower_center=f[k-nxb].mmap[q_lower_center];
        ref_map &rmap_left=f[k-1].mmap[q_left];
        ref_map &rmap_right=f[k+1].mmap[q_right];
        ref_map &rmap_lower_left=f[k-1-nxb].mmap[q_lower_left];
        ref_map &rmap_lower_right=f[k+1-nxb].mmap[q_lower_right];
        // Calculate half-edge reference map
        phiv=0.5*(rmap_center.phi+rmap_lower_center.phi);
        X=0.5*(rmap_center.X+rmap_lower_center.X);
        Y=0.5*(rmap_center.Y+rmap_lower_center.Y);
        // Calculate the components of the Jacobian using second-order finite difference method
        Xx=(rmap_right.X+rmap_lower_right.X-rmap_left.X-rmap_lower_left.X)*0.25;
        Yx=(rmap_right.Y+rmap_lower_right.Y-rmap_left.Y-rmap_lower_left.Y)*0.25;
        Xy=rmap_center.X-rmap_lower_center.X;
        Yy=rmap_center.Y-rmap_lower_center.Y;
    }
        
    // Stop if the map folds, as F would be inverted
    if(!(Xx*Yy-Xy*Yx>0.)) {
#pragma omp critical(lbrmt_abort)
        {
            fprintf(stderr,"Folded reference map (det<=0) in solid_stress() %s, t=%g, id=%d, i=%d, j=%d\n",
                left?"left":"bottom",time,id,i,j);
            exit(1);
        }
    }

    // Calculate the determinant of F and B'
    // Also apply an active component F_a from the object's actuate() function
    calc_fft(X,Y,Xx,Xy,Yx,Yy,J,BP11,BP12,BP21,BP22,o);
    // Compute the local the smoothing coefficient, normalized where solids overlap (Eq. 31)
    sf=heaviside(phiv);
    if(edge_total>1.) sf/=edge_total;
    // Compute the inverse of determinant of F
    invdetF=calc_invdetF(Xx,Xy,Yx,Yy);

    if(left) {
        // Compute the smoothed solid stress left components
        f[k].sla+=sf*(G*BP11);
        f[k].slb+=sf*(G*BP12);
        f[k].slc+=sf*(G*BP21);
        f[k].sld+=sf*(G*BP22);
        f[k].invdetF_left+=sf*invdetF;
    } else {
        // Compute the smoothed solid stress bottom components
        f[k].sba+=sf*(G*BP11);
        f[k].sbb+=sf*(G*BP12);
        f[k].sbc+=sf*(G*BP21);
        f[k].sbd+=sf*(G*BP22);
        f[k].invdetF_bottom+=sf*invdetF;
    }
}

/** Helper function to calculate collision stress based on contact forces between solid objects.
 * \param[in] i the x index.
 * \param[in] j the y index.
 * \param[in] k the index of solid node in the f array.
 * \param[in] id the object ID.
 * \param[in] q the index of the mmap array.
 * \param[in] rmap_center the reference to the center ref_map object.
 * \param[in] o the pointer to the object.
 * \param[in] G the shear modulus of the object. */
template<bool left>
void lbrmt_2d::collision_stress(int i,int j,int k,int id,int q,ref_map &rmap_center,object *o,double G) {
    double p1,p1x,p1y;
    // Compute the edge-based reference map and deformation gradient tensor 
    if(left) {
        // Instantiate the five neighboring nodes for stress computation (six in total)
        // Look up the neighbors' entries before binding references
        int q_left=match_id(i-1,j,k-1,id);
        int q_lower_left=match_id(i-1,j-1,k-1-nxb,id);
        int q_upper_left=match_id(i-1,j+1,k-1+nxb,id);
        int q_lower_center=match_id(i,j-1,k-nxb,id);
        int q_upper_center=match_id(i,j+1,k+nxb,id);
        if(q_left==nobjs||q_lower_left==nobjs||q_upper_left==nobjs
            ||q_lower_center==nobjs||q_upper_center==nobjs) {
#pragma omp critical(lbrmt_abort)
            {
                fprintf(stderr,"Can't match in collision_stress() left, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                exit(1);
            }
        }
        ref_map &rmap_left=f[k-1].mmap[q_left];
        ref_map &rmap_lower_left=f[k-1-nxb].mmap[q_lower_left];
        ref_map &rmap_upper_left=f[k-1+nxb].mmap[q_upper_left];
        ref_map &rmap_lower_center=f[k-nxb].mmap[q_lower_center];
        ref_map &rmap_upper_center=f[k+nxb].mmap[q_upper_center];
        // Compute the edge-based level set and its gradient using second-order finite difference method
        p1=0.5*(rmap_center.phi+rmap_left.phi);
        p1x=rmap_center.phi-rmap_left.phi;
        p1y=(rmap_upper_center.phi+rmap_upper_left.phi-rmap_lower_center.phi-rmap_lower_left.phi)*0.25;
    } else {
        // Instantiate the five neighboring nodes for stress computation (six in total)
        // Look up the neighbors' entries before binding references
        int q_lower_center=match_id(i,j-1,k-nxb,id);
        int q_left=match_id(i-1,j,k-1,id);
        int q_right=match_id(i+1,j,k+1,id);
        int q_lower_left=match_id(i-1,j-1,k-1-nxb,id);
        int q_lower_right=match_id(i+1,j-1,k+1-nxb,id);
        if(q_lower_center==nobjs||q_left==nobjs||q_right==nobjs
            ||q_lower_left==nobjs||q_lower_right==nobjs) {
#pragma omp critical(lbrmt_abort)
            {
                fprintf(stderr,"Can't match in collision_stress() bottom, t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
                exit(1);
            }
        }
        ref_map &rmap_lower_center=f[k-nxb].mmap[q_lower_center];
        ref_map &rmap_left=f[k-1].mmap[q_left];
        ref_map &rmap_right=f[k+1].mmap[q_right];
        ref_map &rmap_lower_left=f[k-1-nxb].mmap[q_lower_left];
        ref_map &rmap_lower_right=f[k+1-nxb].mmap[q_lower_right];
        // Compute the edge-based level set and its gradient using second-order finite difference method
        p1=0.5*(rmap_center.phi+rmap_lower_center.phi);
        p1x=(rmap_right.phi+rmap_lower_right.phi-rmap_left.phi-rmap_lower_left.phi)*0.25;
        p1y=rmap_center.phi-rmap_lower_center.phi;
    }

    // Loop over all other objects, considering pairs (i,j) where i<j
    for(int q2=q+1;q2<f[k].counter_mmap;q2++) {
        double p2,p2x,p2y;
        int id2=f[k].mmap[q2].id;
        ref_map rmap_center2=f[k].mmap[q2];
        // The other object's side of the same edge
        if(edge_in_blur<left>(i,j,k,rmap_center2)) {
            if(left) {
                // Instantiate the five neighboring nodes for stress computation (six in total)
                // Look up the neighbors' entries before binding references
                int q_left2=match_id(i-1,j,k-1,id2);
                int q_lower_left2=match_id(i-1,j-1,k-1-nxb,id2);
                int q_upper_left2=match_id(i-1,j+1,k-1+nxb,id2);
                int q_lower_center2=match_id(i,j-1,k-nxb,id2);
                int q_upper_center2=match_id(i,j+1,k+nxb,id2);
                if(q_left2==nobjs||q_lower_left2==nobjs||q_upper_left2==nobjs
                    ||q_lower_center2==nobjs||q_upper_center2==nobjs) {
#pragma omp critical(lbrmt_abort)
                    {
                        fprintf(stderr,"Can't match in collision_stress() other left, t=%g, id=%d, i=%d, j=%d\n",time,id2,i,j);
                        exit(1);
                    }
                }
                ref_map &rmap_left2=f[k-1].mmap[q_left2];
                ref_map &rmap_lower_left2=f[k-1-nxb].mmap[q_lower_left2];
                ref_map &rmap_upper_left2=f[k-1+nxb].mmap[q_upper_left2];
                ref_map &rmap_lower_center2=f[k-nxb].mmap[q_lower_center2];
                ref_map &rmap_upper_center2=f[k+nxb].mmap[q_upper_center2];
                // Compute the edge-based level set and its gradient using second-order finite difference method
                p2=0.5*(rmap_center2.phi+rmap_left2.phi);
                p2x=rmap_center2.phi-rmap_left2.phi;
                p2y=(rmap_upper_center2.phi+rmap_upper_left2.phi-rmap_lower_center2.phi-rmap_lower_left2.phi)*0.25;
            } else {
                // Instantiate the five neighboring nodes for stress computation (six in total)
                // Look up the neighbors' entries before binding references
                int q_lower_center2=match_id(i,j-1,k-nxb,id2);
                int q_left2=match_id(i-1,j,k-1,id2);
                int q_right2=match_id(i+1,j,k+1,id2);
                int q_lower_left2=match_id(i-1,j-1,k-1-nxb,id2);
                int q_lower_right2=match_id(i+1,j-1,k+1-nxb,id2);
                if(q_lower_center2==nobjs||q_left2==nobjs||q_right2==nobjs
                    ||q_lower_left2==nobjs||q_lower_right2==nobjs) {
#pragma omp critical(lbrmt_abort)
                    {
                        fprintf(stderr,"Can't match in collision_stress() other bottom, t=%g, id=%d, i=%d, j=%d\n",time,id2,i,j);
                        exit(1);
                    }
                }
                ref_map &rmap_lower_center2=f[k-nxb].mmap[q_lower_center2];
                ref_map &rmap_left2=f[k-1].mmap[q_left2];
                ref_map &rmap_right2=f[k+1].mmap[q_right2];
                ref_map &rmap_lower_left2=f[k-1-nxb].mmap[q_lower_left2];
                ref_map &rmap_lower_right2=f[k+1-nxb].mmap[q_lower_right2];
                // Compute the edge-based level set and its gradient using second-order finite difference method
                p2=0.5*(rmap_center2.phi+rmap_lower_center2.phi);
                p2x=(rmap_right2.phi+rmap_lower_right2.phi-rmap_left2.phi-rmap_lower_left2.phi)*0.25;
                p2y=rmap_center2.phi-rmap_lower_center2.phi;
            }
        
            // Compute collision stress
            double norx,nory,nn,fac;
            double G2=of_list[id2]->G; // G of the other object, G1 is passed as an input
            double eta=8.0;            // Dimensionless constant

            norx=p2x-p1x;
            nory=p2y-p1y;
            nn=norx*norx+nory*nory;
            fac=eta*fmin(contact_force(p1),contact_force(p2))*(G+G2);
            fac=nn<1e-12?0.:fac/nn;
            
            if(left) {
                // Stress left
                f[k].sla-=fac*0.5*(norx*norx-nory*nory);
                f[k].slb-=fac*norx*nory;
                f[k].slc-=fac*norx*nory;
                f[k].sld-=fac*0.5*(nory*nory-norx*norx);
            } else {
                // Stress bottom
                f[k].sba-=fac*0.5*(norx*norx-nory*nory);
                f[k].sbb-=fac*norx*nory;
                f[k].sbc-=fac*norx*nory;
                f[k].sbd-=fac*0.5*(nory*nory-norx*norx);
            }
        }
    }
}

/** Calculate the equilibrium populations of the initial state. */
void lbrmt_2d::equilibrium() {
#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;
            fbase[k].equilibrium(target_density(k));
        }
    }
}

/** Relax every node in one pass: the equilibrium populations with the flux correction (Eq. 12),
 * Guo's forcing term and the BGK collision. */
void lbrmt_2d::collide() {
    double invtau=1./tau;
#pragma omp parallel for
    for(int j=0;j<nyb;j++) {
        for(int i=0;i<nxb;i++) {
            int k=j*nxb+i;
            fbase[k].collide(target_density(k),invtau);
        }
    }
}

/** Add the external force density to account for forces acting on the fluid nodes (e.g. gravity, pressure gradient)
 * and the force density for forces acting on the solid nodes (e.g. external force, solid stress).
 * Only bctype 3 repels solids from the walls.
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes.
 * \param[in] bctype the type of boundary conditions. */
void lbrmt_2d::force_density(double fx_fluid,double fy_fluid,int bctype) {
#pragma omp parallel for
    for(int j=-2;j<ny+2;j++) {
        for(int i=-2;i<nx+2;i++) {
            int k=j*nxb+i;

            f[k].ss=0.;

            // Body force: the masked fluid force and the solids' accelerations and wall repulsion
            double fx_body,fy_body;
            body_force(i,j,k,f[k].total_lambda,fx_fluid,fy_fluid,bctype,fx_body,fy_body);

            // Store magnitude of solid stress (von Mises)
            if(i<nx+1&&j<ny+1) {
                for(int q=0;q<f[k].counter_mmap;q++) {
                    ref_map &rmap=f[k].mmap[q];
                    if(rmap.phi<epsilon) {
                        double s11=0.25*(f[k].sla+f[k+1].sla+f[k].sba+f[k+nxb].sba);
                        double s12=0.25*(f[k].slb+f[k+1].slb+f[k].sbb+f[k+nxb].sbb);
                        double s21=0.25*(f[k].slc+f[k+1].slc+f[k].sbc+f[k+nxb].sbc);
                        double s22=0.25*(f[k].sld+f[k+1].sld+f[k].sbd+f[k+nxb].sbd);
                        double svm=sqrt(1.5*(s11*s11+s22*s22+s12*s12+s21*s21));
                        f[k].ss+=rmap.lambda*svm;
                    }
                }
            }

            // Add divergence of solid stress and inverse of detF (overlaps normalized on the edges)
            double divsx=0.,divsy=0.,invdetF=0.;
            if(i<nx+1 && j<ny+1) {
                divsx=f[k+1].sla-f[k].sla+f[k+nxb].sbb-f[k].sbb;
                divsy=f[k+1].slc-f[k].slc+f[k+nxb].sbd-f[k].sbd;
                invdetF=0.25*(f[k+1].invdetF_left+f[k].invdetF_left
                             +f[k+nxb].invdetF_bottom+f[k].invdetF_bottom);
            }

            // Set net macroscopic force density
            f[k].Fx=fx_body+divsx;
            f[k].Fy=fy_body+divsy;
            f[k].avg_invdetF=invdetF;
        }
    }
}

/** Set the boundary conditions.
 * \param[in] bctype the type of boundary conditions.*/
void lbrmt_2d::bc(int bctype) {
    switch(bctype) {
        // Periodic channel (force-driven)
        case 0: pbc_lbm();break;
        // Open channel (pressure), not reachable: convert_cfg() rejects bctype 2
        case 2: obc_lbm();break;
        // Fully no-slip box
        case 3: fnbc_lbm();break;
        // Fully periodic box
        case 4: fpbc_lbm();break;
        // Lid-driven cavity
        case 7: ldc_lbm();break;
        // Taylor–Green vortex
        case 8: fpbc_lbm();break;
        default: fprintf(stderr,"Error: bctype %d is not supported by bc()\n",bctype);
                 exit(1);
    }
}

/** Stream post-collision populations along D2Q9 directions, with halfway bounce-back at
 *  rigid obstacles. Temporary storage of streamed populations in f_eq. */
void lbrmt_2d::stream() {
#pragma omp parallel for
    for(int j=0;j<ny;j++) {
        for(int i=0;i<nx;i++) {
            int k=j*nxb+i;
            // Standard streaming
            f[k].feq0=f[k].f0;
            f[k].feq1=f[k-1].f1;
            f[k].feq2=f[k-nxb].f2;
            f[k].feq3=f[k+1].f3;
            f[k].feq4=f[k+nxb].f4;
            f[k].feq5=f[k-nxb-1].f5;
            f[k].feq6=f[k-nxb+1].f6;
            f[k].feq7=f[k+nxb+1].f7;
            f[k].feq8=f[k+nxb-1].f8;
            // Halfway bounce-back: the population leaving towards an obstacle comes back reversed
            if(!f[k].obs) {
                if(f[k+1].obs) f[k].feq3=f[k].f1;
                if(f[k+nxb].obs) f[k].feq4=f[k].f2;
                if(f[k-1].obs) f[k].feq1=f[k].f3;
                if(f[k-nxb].obs) f[k].feq2=f[k].f4;
                if(f[k+1+nxb].obs) f[k].feq7=f[k].f5;
                if(f[k-1+nxb].obs) f[k].feq8=f[k].f6;
                if(f[k-1-nxb].obs) f[k].feq5=f[k].f7;
                if(f[k+1-nxb].obs) f[k].feq6=f[k].f8;
            }
        }
    }
}

/** Initialization function called in the main routine.
 * \param[in] rho_f fluid density.
 * \param[in] macro_ux the x component of macroscopic velocity.
 * \param[in] macro_uy the y component of macroscopic velocity.
 * \param[in] bctype the type of boundary conditions.
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes. */
void lbrmt_2d::initialize(double rho_f,double macro_ux,double macro_uy,int bctype,double fx_fluid,double fy_fluid) {
    init_remap();
    init_hydro(rho_f,macro_ux,macro_uy,fx_fluid,fy_fluid);
    total_solid_fraction();
    equilibrium();
    init_pop();
    // Obstacle nodes start at rest (init_hydro()); no bounce-back before the first stream()
    bc(bctype);
}

// Definition of the in-class constant, needed in C++98 wherever it is used as an object
const int lbrmt_2d::n_step_phases;

/** Names of the phases of step(), in the order it runs them. */
static const char *step_phase_names[lbrmt_2d::n_step_phases]={"remap","extrap",
    "total_solid_fraction","compute_stress","force_density","collide","bc","stream","hydro"};

/** The name of a phase of step(), in the order in which step() times them.
 * \param[in] p the phase index, from 0 to n_step_phases-1.
 * \return the name. */
const char* lbrmt_2d::step_phase_name(int p) {
    return step_phase_names[p];
}

/** Advance the solution by one time step of the 2D LBRMT (Algorithm 1).
 * \param[in] bctype the type of boundary conditions.
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes.
 * \param[in,out] phase_time per-phase wall-clock totals in seconds to add to, or NULL. */
void lbrmt_2d::step(int bctype,double fx_fluid,double fy_fluid,double *phase_time) {
    double t_last=phase_time!=NULL?omp_get_wtime():0.;
    // Update the reference map
    remap();                                phase_lap(phase_time,0,t_last);
    extrap();                               phase_lap(phase_time,1,t_last);
    total_solid_fraction();                 phase_lap(phase_time,2,t_last);
    // Compute external force density
    compute_stress();                       phase_lap(phase_time,3,t_last);
    force_density(fx_fluid,fy_fluid,bctype);phase_lap(phase_time,4,t_last);
    // Equilibrium, forcing and collision, one pass
    collide();                              phase_lap(phase_time,5,t_last);
    bc(bctype);                             phase_lap(phase_time,6,t_last);
    stream();                               phase_lap(phase_time,7,t_last);
    // Streamed populations into f, hydro moments, obstacles at rest, one pass
    hydro();                                phase_lap(phase_time,8,t_last);
}

/** Main solver to step forward in time using the 2D LBRMT.
 * \param[in] niters the number of iterations.
 * \param[in] nout the number of output intervals (frame f at step f*niters/nout).
 * \param[in] bctype the type of boundary conditions. 
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes. */
void lbrmt_2d::solve(int niters,int nout,int bctype,double fx_fluid,double fy_fluid) {
    int fr=resume_frame+1;
    if(resume_frame<0) output(fr++);
    for(int t=resume_step+1;t<niters+1;t++) {
        step(bctype,fx_fluid,fy_fluid);
        // diag_total_rho();
        bool frame=fr<=nout&&t==frame_step(fr,niters,nout);
        if(frame) output(fr);
        time+=1.0;
        // After time+=1, so that the checkpoint's time is its step
        if(frame) {
            if(checkpoint_interval>0&&(fr%checkpoint_interval==0||fr==nout)) write_checkpoint(fr);
            fr++;
        }
    }
}

/** Main solver with per-phase wall-clock timing: the steps and frames of solve(), then a table.
 * \param[in] niters the number of iterations.
 * \param[in] nout the number of output intervals (frame f at step f*niters/nout).
 * \param[in] bctype the type of boundary conditions. 
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes. */
void lbrmt_2d::solve_time(int niters,int nout,int bctype,double fx_fluid,double fy_fluid) {
    double phase_time[n_step_phases];
    for(int p=0;p<n_step_phases;p++) phase_time[p]=0.;
    double wall_begin=omp_get_wtime();

    int fr=resume_frame+1;
    if(resume_frame<0) output(fr++);
    double time_output=omp_get_wtime()-wall_begin;
    for(int t=resume_step+1;t<niters+1;t++) {
        step(bctype,fx_fluid,fy_fluid,phase_time);
        bool frame=fr<=nout&&t==frame_step(fr,niters,nout);
        if(frame) {
            double t_output=omp_get_wtime();
            output(fr);
            time_output+=omp_get_wtime()-t_output;
        }
        time+=1.0;
        if(frame) {
            if(checkpoint_interval>0&&(fr%checkpoint_interval==0||fr==nout)) write_checkpoint(fr);
            fr++;
        }
    }
    double time_wall=omp_get_wtime()-wall_begin;

    // Reference map phases (remap to compute_stress) and lattice Boltzmann phases, as in the paper
    double time_rmt=0.,time_lbm=0.;
    for(int p=0;p<n_step_phases;p++) {
        if(p<4) time_rmt+=phase_time[p];
        else time_lbm+=phase_time[p];
    }
    double time_total=time_rmt+time_lbm;
    printf("==========================================================================\n"
           "C++ routine                             Percentage     Wall time (s)\n"
           "==========================================================================\n");
    for(int p=0;p<n_step_phases;p++) {
        char name[64];
        sprintf(name,"%s()",step_phase_names[p]);
        printf("%-40s%.8f     %g\n",name,phase_time[p]/time_total,phase_time[p]);
    }
    printf("==========================================================================\n"
           "RMT routines                            %.8f     %g\n"
           "LBM routines                            %.8f     %g\n"
           "ALL routines                                           %g\n"
           "Frame output                                           %g\n"
           "Wall time of the run                                   %g\n"
           "==========================================================================\n"
           "%d steps, %d threads\n",
           time_rmt/time_total,time_rmt,time_lbm/time_total,time_lbm,time_total,time_output,
           time_wall,niters,omp_get_max_threads());
}

/** Periodic channel boundary conditions for lbm variables.
 *  West periodic, east periodic.
 *  North no-slip, south no-slip.  */
void lbrmt_2d::pbc_lbm() {
    // West inlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb-1;
        f[k].f1=f[k+nx].f1;
        f[k].f5=f[k+nx].f5;
        f[k].f8=f[k+nx].f8;
    }
    // East outlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb+nx;
        f[k].f3=f[k-nx].f3;
        f[k].f6=f[k-nx].f6;
        f[k].f7=f[k-nx].f7;
    }
    // North solid
    for(int i=0;i<nx;i++) {
        int k=nxb*ny+i;
        f[k].f4=f[k-nxb].f2;
        f[k].f7=f[k-nxb-1].f5;
        f[k].f8=f[k-nxb+1].f6;
    }
    // South solid
    for(int i=0;i<nx;i++) {
        int k=i-nxb;
        f[k].f2=f[k+nxb].f4;
        f[k].f5=f[k+nxb+1].f7;
        f[k].f6=f[k+nxb-1].f8;
    }
    // Northwest corner bounce-back
    f[nxb*ny-1].f8=f[nxb*(ny-1)].f6;
    // Northeast corner bounce-back
    f[nxb*ny+nx].f7=f[nxb*(ny-1)+nx-1].f5;
    // Southwest corner bounce-back
    f[-1*nxb-1].f5=f[0].f7;
    // Southeast corner bounce-back
    f[-1*nxb+nx].f6=f[nx-1].f8;
}

/** Open channel boundary conditions for lbm variables.
 *  West inlet, east outlet.
 *  North no-slip, south no-slip.
 *  Not reachable: convert_cfg() rejects bctype 2. */
void lbrmt_2d::obc_lbm() {
    // West inlet
    for(int j=-1;j<ny+1;j++) {
        int k=j*nxb-1;
        double ux=Re*nu/ny,uy=0.;
        double uxsq=ux*ux,uysq=uy*uy,usq=uxsq+uysq;
        double rho=f[k+1].rho;
        f[k].f1=w1*rho*(1.+ux/cs2+0.5*uxsq/cs4-0.5*usq/cs2);
        f[k].f5=w2*rho*(1.+( ux+uy)/cs2+0.5*( ux+uy)*( ux+uy)/cs4-0.5*usq/cs2);
        f[k].f8=w2*rho*(1.+( ux-uy)/cs2+0.5*( ux-uy)*( ux-uy)/cs4-0.5*usq/cs2);
    }
    // East outlet
    for(int j=-1;j<ny+1;j++) {
        int k=j*nxb+nx;
        double ux=f[k-1].ux,uy=f[k-1].uy;
        double uxsq=ux*ux,uysq=uy*uy,usq=uxsq+uysq;
        double rho=rho_f;
        f[k].f3=w1*rho*(1.-ux/cs2+0.5*uxsq/cs4-0.5*usq/cs2);
        f[k].f6=w2*rho*(1.+(-ux+uy)/cs2+0.5*(-ux+uy)*(-ux+uy)/cs4-0.5*usq/cs2);
        f[k].f7=w2*rho*(1.+(-ux-uy)/cs2+0.5*(-ux-uy)*(-ux-uy)/cs4-0.5*usq/cs2);
    }
    // North solid
    for(int i=0;i<nx;i++) {
        int k=nxb*ny+i;
        f[k].f4=f[k-nxb].f2;
        f[k].f7=f[k-nxb-1].f5;
        f[k].f8=f[k-nxb+1].f6;
    }
    // South solid
    for(int i=0;i<nx;i++) {
        int k=i-nxb;
        f[k].f2=f[k+nxb].f4;
        f[k].f5=f[k+nxb+1].f7;
        f[k].f6=f[k+nxb-1].f8;
    }
}

/** Fully no-slip box boundary conditions for lbm variables.
 *  West no-slip, east no-slip.
 *  North no-slip, south no-slip.  */
void lbrmt_2d::fnbc_lbm() {
    // West inlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb-1;
        f[k].f1=f[k+1].f3;
        f[k].f5=f[k+nxb+1].f7;
        f[k].f8=f[k-nxb+1].f6;
    }
    // East outlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb+nx;
        f[k].f3=f[k-1].f1;
        f[k].f6=f[k+nxb-1].f8;
        f[k].f7=f[k-nxb-1].f5;
    }
    // North solid
    for(int i=0;i<nx;i++) {
        int k=nxb*ny+i;
        f[k].f4=f[k-nxb].f2;
        f[k].f7=f[k-nxb-1].f5;
        f[k].f8=f[k-nxb+1].f6;
    }
    // South solid
    for(int i=0;i<nx;i++) {
        int k=i-nxb;
        f[k].f2=f[k+nxb].f4;
        f[k].f5=f[k+nxb+1].f7;
        f[k].f6=f[k+nxb-1].f8;
    }
    // Northwest corner bounce-back
    f[nxb*ny-1].f8=f[nxb*(ny-1)].f6;
    // Northeast corner bounce-back
    f[nxb*ny+nx].f7=f[nxb*(ny-1)+nx-1].f5;
    // Southwest corner bounce-back
    f[-1*nxb-1].f5=f[0].f7;
    // Southeast corner bounce-back
    f[-1*nxb+nx].f6=f[nx-1].f8;
}

/** Fully periodic boundary condition.
 *  West periodic, east periodic.
 *  North periodic, south periodic.  */
void lbrmt_2d::fpbc_lbm(){
    // West inlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb-1;
        f[k].f1=f[k+nx].f1;
        f[k].f5=f[k+nx].f5;
        f[k].f8=f[k+nx].f8;
    }
    // East outlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb+nx;
        f[k].f3=f[k-nx].f3;
        f[k].f6=f[k-nx].f6;
        f[k].f7=f[k-nx].f7;
    }
    // North outlet
    for(int i=0;i<nx;i++) {
        int k=nxb*ny+i;
        int kk=i;
        f[k].f4=f[kk].f4;
        f[k].f7=f[kk].f7;
        f[k].f8=f[kk].f8;
    }
    // South outlet
    for(int i=0;i<nx;i++) {
        int k=i-nxb;
        int kk=nxb*(ny-1)+i;
        f[k].f2=f[kk].f2;
        f[k].f5=f[kk].f5;
        f[k].f6=f[kk].f6;
    }
    // Northwest corner periodic
    f[nxb*ny-1].f8=f[nx-1].f8;
    // Northeast corner periodic
    f[nxb*ny+nx].f7=f[0].f7;
    // Southwest corner periodic
    f[-1*nxb-1].f5=f[nxb*(ny-1)+nx-1].f5;
    // Southeast corner periodic
    f[-1*nxb+nx].f6=f[nxb*(ny-1)].f6;
}

/** Lid-driven cavity boundary conditions for lbm variables.
 *  West no-slip, east no-slip.
 *  North prescribed velocity, south no-slip. */
void lbrmt_2d::ldc_lbm() {
    // Wall boundary velocity
    double ux_wall=Re/ny*nu;
    // West inlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb-1;
        f[k].f1=f[k+1].f3;
        f[k].f5=f[k+nxb+1].f7;
        f[k].f8=f[k-nxb+1].f6;
    }
    // East outlet
    for(int j=0;j<ny;j++) {
        int k=j*nxb+nx;
        f[k].f3=f[k-1].f1;
        f[k].f6=f[k+nxb-1].f8;
        f[k].f7=f[k-nxb-1].f5;
    }
    // North solid (volatile: no fused multiply-add)
    volatile double wall_term=1./6*rho_f*ux_wall;
    for(int i=-1;i<nx+1;i++) {
        int k=nxb*ny+i;
        // Moving wall bounce-back, p.p 180 Kruger's book
        f[k].f4=f[k-nxb].f2;
        f[k].f7=f[k-nxb-1].f5-wall_term;
        f[k].f8=f[k-nxb+1].f6+wall_term;
    }
    // South solid
    for(int i=-1;i<nx+1;i++) {
        int k=i-nxb;
        f[k].f2=f[k+nxb].f4;
        f[k].f5=f[k+nxb+1].f7;
        f[k].f6=f[k+nxb-1].f8;
    }
}

/** Set output directory.
 * \param[in] outdir_ the output directory name. */
void lbrmt_2d::set_dir(char *outdir_) {
    size_t l=strlen(outdir_)+1;
    outdir=new char[2*l+32];
    memcpy(outdir,outdir_,sizeof(char)*l);
    outbuf=outdir+l;
    // Create output directory, if it doesn't exist.
    mkdir(outdir,S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);
}

/** Write an output frame to <outdir>/fr_NNNN.bin.
 * \param[in] fr the frame number */
void lbrmt_2d::output(int fr) {
    // The fields, recording the first non-finite node
    int n=nx*ny,bad=n;
    std::vector<float> fields(6*(size_t)n);
#pragma omp parallel for reduction(min:bad)
    for(int j=0;j<ny;j++) {
        for(int i=0;i<nx;i++) {
            int k=j*nxb+i,p=j*nx+i;
            fields[p]=f[k].rho;
            fields[n+p]=f[k].ux;
            fields[2*n+p]=f[k].uy;
            fields[3*n+p]=f[k].Fx;
            fields[4*n+p]=f[k].Fy;
            fields[5*n+p]=f[k].ss;
            if(p<bad&&!(finite_value(f[k].rho)&&finite_value(f[k].ux)&&finite_value(f[k].uy))) bad=p;
        }
    }

    // The ref_map entries
    int nentries=0;
    for(int j=0;j<ny;j++) for(int i=0;i<nx;i++) nentries+=f[j*nxb+i].counter_mmap;
    std::vector<int> entry_ints(4*(size_t)nentries+1);
    std::vector<float> entry_floats(4*(size_t)nentries+1);
    int e=0;
    for(int j=0;j<ny;j++) {
        for(int i=0;i<nx;i++) {
            int k=j*nxb+i;
            for(int q=0;q<f[k].counter_mmap;q++,e++) {
                ref_map &rmap=f[k].mmap[q];
                entry_ints[e]=rmap.id;
                entry_ints[nentries+e]=i;
                entry_ints[2*nentries+e]=j;
                entry_ints[3*nentries+e]=rmap.cc;
                entry_floats[e]=rmap.X;
                entry_floats[nentries+e]=rmap.Y;
                entry_floats[2*nentries+e]=rmap.phi;
                entry_floats[3*nentries+e]=rmap.detF;
            }
        }
    }

    // Shuffle and compress the arrays, one per thread, and write the frame
    static const char *field_names[6]={"rho","ux","uy","Fx","Fy","ss"};
    static const char *entry_int_names[4]={"id","i","j","cc"};
    static const char *entry_float_names[4]={"X","Y","phi","detF"};
    std::vector<frame_array> arrays(14);
#pragma omp parallel for schedule(dynamic)
    for(int a=0;a<14;a++) {
        if(a<6) pack_frame_array(arrays[a],field_names[a],"<f4",&fields[(size_t)a*n],n,4);
        else if(a<10) pack_frame_array(arrays[a],entry_int_names[a-6],"<i4",&entry_ints[(size_t)(a-6)*nentries],nentries,4);
        else pack_frame_array(arrays[a],entry_float_names[a-10],"<f4",&entry_floats[(size_t)(a-10)*nentries],nentries,4);
    }
    sprintf(outbuf,"%s/fr_%04d.bin",outdir,fr);
    write_frame(outbuf,fr,nx,ny,nobjs,nentries,time,arrays);
    printf("Output %d done.\n",fr);
    // Report the fluid entries whose map folded since the last frame
    if(fold_fluid_count>0) {
        fprintf(stderr,"Warning: %d fluid-side ref_map entries had a folded reference map (det<=0) "
            "since the last frame (frame %d, t=%g)\n",fold_fluid_count,fr,time);
        fold_fluid_count=0;
    }
    // Stop a run that has blown up, after writing this frame
    if(bad<n) {
        fprintf(stderr,"Error: non-finite density or velocity at (i,j)=(%d,%d) in frame %d, t=%g\n",
            bad%nx,bad/nx,fr,time);
        exit(1);
    }
}

/** The step of output frame fr, fr*niters/nout rounded down.
 * \param[in] fr the frame number, from 0 to nout.
 * \param[in] niters the number of iterations.
 * \param[in] nout the number of output intervals.
 * \return The step of the frame. */
inline int lbrmt_2d::frame_step(int fr,int niters,int nout) {
    // Multiply in a long, since fr*niters can overflow an int
    return int(long(fr)*niters/nout);
}

/** Add the wall time since the last lap to a phase's total, when timing.
 * \param[in,out] phase_time the per-phase totals in seconds, or NULL when not timing.
 * \param[in] phase the index of the phase that has just finished.
 * \param[in,out] t_last the wall time at the end of the previous phase, set to now. */
inline void lbrmt_2d::phase_lap(double *phase_time,int phase,double &t_last) {
    if(phase_time==NULL) return;
    double t_now=omp_get_wtime();
    phase_time[phase]+=t_now-t_last;
    t_last=t_now;
}

/** Second-order ENO upwinding method. */
inline double lbrmt_2d::eno2(double v0,double v1,double v2,double v3) {
    return fabs(v0-2*v1+v2)<fabs(v1-2*v2+v3)?0.5*(v0-v2):1.5*v1-2*v2+0.5*v3;
}

/** Add a node to an extrapolation layer for one object.
 * \param[in] k the index of the node in the fbase array.
 * \param[in] ll the extrapolation layer ID.
 * \param[in] id the object ID. */
inline void lbrmt_2d::build_layer(int k,int ll,int id) {
    int d=push_ref_map(k,ref_map(10000.,10000.,100.,id));
    fbase[k].mmap[d].cc=ll;
}

/** Test whether a node can still join an extrapolation layer for an object.
 * \param[in] k the index of the node in the fbase array.
 * \param[in] id the object ID.
 * \return true if the node can join a layer for the object, false otherwise. */
inline bool lbrmt_2d::needs_layer(int k,int id) {
    return match_base_id(k,id)==nobjs;
}

/** Add a node to the layer being built for an object, if it can join it.
 * \param[in] k the index of the node in the fbase array.
 * \param[in] ll the extrapolation layer ID.
 * \param[in] id the object ID.
 * \param[in,out] l the thread's list of (k,id) pairs to append to. */
inline void lbrmt_2d::add_to_layer(int k,int ll,int id,std::vector<int> &l) {
    if(!needs_layer(k,id)) return;
    build_layer(k,ll,id);
    l.push_back(k);
    l.push_back(id);
}

/** Gather the per-thread lists into the layer list, in band order.
 * \param[in] t the thread number.
 * \param[in] nt the number of threads in the parallel region. */
inline void lbrmt_2d::gather_layer(int t,int nt) {
    std::vector<int> &l=thread_list[t];
    // Wait for every thread's list
#pragma omp barrier
#pragma omp single
    {
        int n=0;
        for(int s=0;s<nt;s++) {
            thread_offset[s]=n;
            n+=thread_list[s].size();
        }
        thread_offset[nt]=n;
        layer_list.resize(n);
        extrap_count+=n/2;
    }
    // Copy this thread's list into the layer list
    for(int s=0;s<(int)l.size();s++) layer_list[thread_offset[t]+s]=l[s];
#pragma omp barrier
}

inline void lbrmt_2d::set_layer(int i,int j,int k,int id) {
    // Extrapolation on one node
    double x=ax+i-1.5;
    double y=ay+j-1.5;
    // Half-width of the scan window; the first scan uses w+1, a 7x7 window
    int w=2;
    double nsolid;
    double sx;  // sum of x_i                
    double sy;  // sum of y_i
    double sxx; // sum of x_i^2
    double syy; // sum of y_i^2
    double sxy; // sum of x_i*y_i
    double sX;  // sum of X_i
    double sY;  // sum of Y_i
    double sxX; // sum of x_i*X_i
    double syX; // sum of y_i*X_i
    double sxY; // sum of x_i*Y_i
    double syY; // sum of y_i*Y_i
    double xavg;
    double yavg;
    double Xavg;
    double Yavg;    
    double ATA11;
    double ATA12;
    double ATA21;
    double ATA22;       
    double detATA;

    // Scan w*w window of solids
    // If nsolid<1, expand the window size
    int mkid=match_base_id(k,id);
    if(mkid==nobjs) {
#pragma omp critical(lbrmt_abort)
        {
            fprintf(stderr,"Can't match in set_layer(), t=%g, id=%d, i=%d, j=%d\n",time,id,i,j);
            exit(1);
        }
    }
    int ll=fbase[k].mmap[mkid].cc;
    scan_solids(id,i,j,k,ll,x,y,w,nsolid,sx,sy,sxx,syy,sxy,sX,sY,sxX,syX,sxY,syY,xavg,yavg,Xavg,Yavg,ATA11,ATA12,ATA21,ATA22,detATA);

    // (A^T*A)^{-1} = [ATAI11 ATAI12, ATAI21 ATAI22]
    double ATAI11=1./detATA*ATA22;
    double ATAI12=-1./detATA*ATA12;
    double ATAI21=-1./detATA*ATA21;
    double ATAI22=1./detATA*ATA11;
    // sum of (x_i-xavg)*(X_i-Xavg)
    double xxXX=sxX-xavg*sX-Xavg*sx+nsolid*xavg*Xavg;
    // sum of (y_i-yavg)*(X_i-Xavg)
    double yyXX=syX-yavg*sX-Xavg*sy+nsolid*yavg*Xavg;
    // sum of (x_i-xavg)*(Y_i-Yavg)
    double xxYY=sxY-xavg*sY-Yavg*sx+nsolid*xavg*Yavg;
    // sum of (y_i-yavg)*(Y_i-Yavg)
    double yyYY=syY-yavg*sY-Yavg*sy+nsolid*yavg*Yavg;
    // Calculate x = [b, c]
    double bX=ATAI11*xxXX+ATAI12*yyXX;
    double cX=ATAI21*xxXX+ATAI22*yyXX;
    double bY=ATAI11*xxYY+ATAI12*yyYY;
    double cY=ATAI21*xxYY+ATAI22*yyYY;
    // Calculate extrapolated reference map value and update
    double extrapX=Xavg+bX*(x-xavg)+cX*(y-yavg);
    double extrapY=Yavg+bY*(x-xavg)+cY*(y-yavg);

    fbase[k].mmap[mkid].X=extrapX;
    fbase[k].mmap[mkid].Y=extrapY;
}

/** Scan the window for solids for reference map values extrapolation, widening it as needed. */
inline void lbrmt_2d::scan_solids(int id,int i,int j,int k,int ll,double x,double y,int w,double &nsolid,double &sx,double &sy,
    double &sxx,double &syy,double &sxy,double &sX,double &sY,double &sxX,double &syX,double &sxY,double &syY,
    double &xavg,double &yavg,double &Xavg,double &Yavg,double &ATA11,double &ATA12,double &ATA21,double &ATA22,double &detATA) {
    // CHECK: prevent the code got stuck in this function
    int nsolve=0;
    int counter_solid;
    bool degenerate;
    do {
        // CHECK: prevent code got stuck
        nsolve++;
        if(nsolve>10) printf("time = %g, nsolve = %d, i = %d, j = %d, ll = %d\n",time,nsolve,i,j,ll);
        // END OF CHECK
        w++; // First scan: w = 2+1 = 3, a 7x7 window
        nsolid=0.;
        counter_solid=0;
        sx=0.,sy=0.,sxx=0.,syy=0.,sxy=0.,sX=0.,sY=0.,sxX=0.,syX=0.,sxY=0.,syY=0.;
        // Clip the scan window to make sure it is not out of the simulation range
        int ilo=i-w<=0?0:i-w,ihi=i+w>=nxb?nxb-1:i+w,jlo=j-w<=0?0:j-w,jhi=j+w>=nyb?nyb-1:j+w;

        // Compute normal n_e
        double displacex=0.,displacey=0.; // Sum of displacement vectors of x_d - x_e
        // Remember the known nodes of the window for the second pass when the window is the
        // default 7x7 one, to avoid looking each node up twice
        const ref_map *known[49];
        bool use_known=(ihi-ilo+1)*(jhi-jlo+1)<=49;
        int c=0;
        for(int jj=jlo;jj<=jhi;jj++) {
            for(int ii=ilo;ii<=ihi;ii++,c++) {
                // Find solid
                const ref_map *rp=known_node(ii+jj*nxb,id,ll);
                if(use_known) known[c]=rp;
                if(rp!=NULL) {
                    // x_e=(i,j), x_d=(ii,jj)
                    displacex+=ii-i;
                    displacey+=jj-j;
                }
            }
        }
        // Normal vector n_e
        double displacenorm=sqrt(displacex*displacex+displacey*displacey);
        double nex=-displacex/displacenorm;
        double ney=-displacey/displacenorm;

        // Weighted least-square extrapolation in the scan window
        c=0;
        for(int jj=jlo;jj<=jhi;jj++) {
            for(int ii=ilo;ii<=ihi;ii++,c++) {
                // Find solid
                const ref_map *rp=use_known?known[c]:known_node(ii+jj*nxb,id,ll);
                if(rp!=NULL) {
                    int level=rp->cc; // Level index in the extrapolation zone
                    // Add coordinate-based weighting
                    // Weighting scheme in RMT3D to incorporate geometric information
                    // (powers of 0.5 are exact, so the table matches pow(0.5,idx))
                    static const double powr[7]={1.,0.5,0.25,0.125,0.0625,0.03125,0.015625};
                    int idx=abs(jj-j)+abs(ii-i);
                    double r=idx<7?powr[idx]:pow(0.5,idx); // Change r when level<=2
                    if(level<=2) {
                        // Physical vector x'=x_e-x_d
                        // x_e=(i,j), x_d=(ii,jj)
                        double xpx=i-ii,xpy=j-jj;
                        double xpnorm=sqrt(xpx*xpx+xpy*xpy);
                        // Incorporate geometric when close to interface with n_e
                        double newr=(xpx*nex+xpy*ney)/xpnorm*r;
                        r=fmax(0.,newr);
                    }
                    nsolid+=r;
                    counter_solid+=1;
                    double X=rp->X,Y=rp->Y;
                    double xx=x+ii-i;
                    double yy=y+jj-j;
                    sx+=xx*r;
                    sy+=yy*r;
                    sxx+=xx*xx*r;
                    syy+=yy*yy*r;
                    sxy+=xx*yy*r;
                    sX+=X*r;
                    sY+=Y*r;
                    sxX+=xx*X*r;
                    syX+=yy*X*r;
                    sxY+=xx*Y*r;
                    syY+=yy*Y*r;
                }
            }
        }
        xavg=sx/nsolid;
        yavg=sy/nsolid;
        Xavg=sX/nsolid;
        Yavg=sY/nsolid;     
        // A^T*A = [ATA11 ATA12, ATA21 ATA22]
        ATA11=sxx-sx*sx/nsolid;
        ATA12=sxy-sx*sy/nsolid;
        ATA21=ATA12;
        ATA22=syy-sy*sy/nsolid;
        detATA=ATA11*ATA22-ATA12*ATA21;
        // Retry with a larger window while the fit is degenerate (relative to the trace; NaN fails)
        double trATA=ATA11+ATA22;
        degenerate=!(nsolid>0.)||counter_solid<3||!(fabs(detATA)>1e-10*trATA*trATA);
        if(degenerate&&w>=5) {
#pragma omp critical(lbrmt_abort)
            {
                fprintf(stderr,"Degenerate fit in scan_solids() with an 11x11 window, t=%g, id=%d, i=%d, j=%d, "
                    "layer=%d, nodes=%d, weights=%g, det=%g\n",time,id,i,j,ll,counter_solid,nsolid,detATA);
                exit(1);
            }
        }
    } while(degenerate);
}

/** Return the ref_map object of an object at a node if it is known data for the extrapolation of
 * a layer, i.e. the node is solid or in a lower layer for that object.
 * \param[in] k the index of the node in the fbase array.
 * \param[in] id the object ID.
 * \param[in] ll the extrapolation layer ID being filled.
 * \return a pointer to the ref_map object, or NULL if the node is not known data. */
inline const ref_map* lbrmt_2d::known_node(int k,int id,int ll) {
    int mkid=match_base_id(k,id);
    if(mkid==nobjs) return NULL;
    int level=fbase[k].mmap[mkid].cc; // Level index in the extrapolation zone
    return level>=0&&level<ll?fbase[k].mmap+mkid:NULL;
}

/** Calculate the deviatoric part of an incompressible solid stress tensor.
 * \param[in] (Xx,Xy,Yx,Yy) the components of the Jacobian.
 * \param[out] (J,BP11,BP12,BP21,BP22) the determinant of F and the components of deviatoric B'. */
inline void lbrmt_2d::calc_fft(double X,double Y,double Xx,double Xy,double Yx,double Yy,double &J,double &BP11,double &BP12,double &BP21,double &BP22,object *o) {
    // Calculate the deformation gradient
    // F = [F11 F12, F21 F22]
    double det=Xx*Yy-Xy*Yx;
    double F11=1./det*Yy;
    double F12=-1./det*Xy;
    double F21=-1./det*Yx;
    double F22=1./det*Xx;
    // Apply the active deformation F_a on the deformation gradient tensor
    double xx,yy;
    o->transform(X,Y,xx,yy); // (rmap.X,rmap.Y) world space, (xx,yy) object space
    o->actuate(xx,yy,F11,F12,F21,F22);
    // Calculate the determinant of F
    // J = det(F)
    J=F11*F22-F12*F21;
    // Calculate the transpose of the deformation gradient
    // FT = [FT11 FT12, FT21 FT22]
    double FT11=F11;
    double FT12=F21;
    double FT21=F12;
    double FT22=F22;
    // Calculate FFT
    // FFT = F * F^T = B
    double FFT11=F11*FT11+F12*FT21;
    double FFT12=F11*FT12+F12*FT22;
    double FFT21=F21*FT11+F22*FT21;
    double FFT22=F21*FT12+F22*FT22;
    double traceFFT=FFT11+FFT22;
    // Compute the deviatoric part of a tensor
    // B' = B - 1/3 * (trace(B)+1) * I
    // BP = [BP11 BP12, BP21 BP22]
    BP11=FFT11-1./3*(traceFFT+1.0);
    BP12=FFT12;
    BP21=FFT21;
    BP22=FFT22-1./3*(traceFFT+1.0);
}

/** Compute the determinant of the deformation gradient.
 * \param[in] (Xx,Xy,Yx,Yy) the components of the Jacobian.
 * \param[out] J the determinant of F. */
inline double lbrmt_2d::calc_detF(double Xx,double Xy,double Yx,double Yy) {
    // Calculate the deformation gradient
    // F = [F11 F12, F21 F22]
    double det=Xx*Yy-Xy*Yx;
    double F11=1./det*Yy;
    double F12=-1./det*Xy;
    double F21=-1./det*Yx;
    double F22=1./det*Xx;
    // Calculate the determinant of F
    // J = det(F)
    double J=F11*F22-F12*F21;
    return J;
}

/** Compute the inverse of determinant of the deformation gradient.
 * \param[in] (Xx,Xy,Yx,Yy) the components of the Jacobian.
 * \param[out] det the determinant of F. */
inline double lbrmt_2d::calc_invdetF(double Xx,double Xy,double Yx,double Yy) {
    // Calculate the deformation gradient
    // F = [F11 F12, F21 F22]
    double det=Xx*Yy-Xy*Yx;
    return det;
}

/** The smoothed solid fraction of one object on the left or bottom edge of a node.
 * \param[in] i the x index.
 * \param[in] j the y index.
 * \param[in] k the index of the node in the f array.
 * \param[in] rmap_center the object's ref_map at the node.
 * \return the smoothed Heaviside of the half-edge level set, or 0 if the other node has no entry. */
template<bool left>
inline double lbrmt_2d::edge_weight(int i,int j,int k,const ref_map &rmap_center) {
    int k_other=left?k-1:k-nxb;
    int q_other=left?match_id(i-1,j,k_other,rmap_center.id):match_id(i,j-1,k_other,rmap_center.id);
    if(q_other==nobjs) return 0.;
    return heaviside(0.5*(rmap_center.phi+f[k_other].mmap[q_other].phi));
}

/** Test whether either endpoint of a node's left or bottom edge is in an object's blur zone.
 * \param[in] i the x index.
 * \param[in] j the y index.
 * \param[in] k the index of the node in the f array.
 * \param[in] rmap_center the object's ref_map at the node.
 * \return true if the edge's stresses are built for the object, false otherwise. */
template<bool left>
inline bool lbrmt_2d::edge_in_blur(int i,int j,int k,const ref_map &rmap_center) {
    if(rmap_center.phi<epsilon) return true;
    int k_other=left?k-1:k-nxb;
    int q_other=left?match_id(i-1,j,k_other,rmap_center.id):match_id(i,j-1,k_other,rmap_center.id);
    return q_other!=nobjs&&f[k_other].mmap[q_other].phi<epsilon;
}

/** Calculate the target density difference drho of the smooth flux correction (Eq. 12) at a node.
 * \param[in] k the index of the node in fbase.
 * \return the target density difference. */
inline double lbrmt_2d::target_density(int k) {
    // Compute target density difference
    double drho=0.,sum_rho_s=0.,sum_detF=0.;
    // Loop over each object in mmap for one node
    for(int q=0;q<fbase[k].counter_mmap;q++) {
        ref_map &rmap=fbase[k].mmap[q];
        if(rmap.phi<epsilon) {
            double rho_s=of_list[rmap.id]->rho_s;
            sum_rho_s+=rmap.lambda*rho_s;
            sum_detF+=rmap.detF;
        }
    }
    double lambda=fbase[k].total_lambda;
    if(lambda>1.) {
        sum_rho_s/=lambda;
        sum_detF/=lambda;
    }
    if(lambda>0.) {
        // Target density; where solids overlap (lambda>1) there is no fluid share
        double rho_t=lambda>1.?sum_rho_s:sum_rho_s+(1.-lambda)*rho_f;
        drho=rho_t-rho_f;
    }
    return drho;
}

/** Compute the body force density on one node: the fluid force masked by the solids, and the
 * solids' accelerations and wall repulsion.
 * \param[in] i the x index of the node, counted from the first physical node.
 * \param[in] j the y index of the node, counted from the first physical node.
 * \param[in] k the index of the node in f.
 * \param[in] total_lambda the total solid fraction of the node.
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes.
 * \param[in] bctype the type of boundary conditions.
 * \param[out] fx_body the x component of the body force density.
 * \param[out] fy_body the y component of the body force density. */
inline void lbrmt_2d::body_force(int i,int j,int k,double total_lambda,double fx_fluid,double fy_fluid,int bctype,
    double &fx_body,double &fy_body) {
    double fx_solid=0.,fy_solid=0.;
    double fx_fluid_mask=0.,fy_fluid_mask=0.;
    // Loop over each object in mmap for one node
    for(int q=0;q<f[k].counter_mmap;q++) {
        ref_map &rmap=f[k].mmap[q];
        if(rmap.phi<epsilon) {
            double x=ax+i+0.5;
            double y=ay+j+0.5;                    
            // Apply extra accelerations to the object (e.g. anchor force, gravity)
            double accx=0.,accy=0.;
            object *o=of_list[rmap.id]->obj;
            o->accel(x,y,rmap.X,rmap.Y,rmap.phi,accx,accy);
            fx_solid+=rmap.lambda*accx;
            fy_solid+=rmap.lambda*accy;
            // Mask out fluid force
            fx_fluid_mask+=rmap.lambda*fx_fluid;
            fy_fluid_mask+=rmap.lambda*fy_fluid;

            // Solid–wall repulsion, only in the fully no-slip box
            if(bctype==3) {
                double force_scale=50.0*of_list[rmap.id]->G; // wall repulsive force
                // Strength of the wall force function, w:support range;
                const double w=epsilon<=2.?5.:2.*epsilon;
                const double winv=1/w,k_rep=force_scale*winv;
                double phiv=rmap.phi/epsilon;
                // Left and right walls
                if(x<=ax+w) {
                    fx_solid+=k_rep*delta_func_wall((x-ax)*winv)
                            *(phiv>-1.?(phiv>1.?0:0.5*(1-phiv*1.)):1);
                } else if(x>=bx-w) {
                    fx_solid-=k_rep*delta_func_wall((bx-x)*winv)
                            *(phiv>-1.?(phiv>1.?0:0.5*(1-phiv*1.)):1);
                }
                // Bottom and top walls
                if(y<=ay+w) {
                    fy_solid+=k_rep*delta_func_wall((y-ay)*winv)
                            *(phiv>-1.?(phiv>1.?0:0.5*(1-phiv*1.)):1);
                } else if(y>=by-w) {
                    fy_solid-=k_rep*delta_func_wall((by-y)*winv)
                            *(phiv>-1.?(phiv>1.?0:0.5*(1-phiv*1.)):1);
                }
            }
        }
    }

    // If the solid fraction is greater than 1, then scale the force down by this fraction
    if(total_lambda>1.) {
        fx_solid/=total_lambda;
        fy_solid/=total_lambda;
        fx_fluid_mask/=total_lambda;
        fy_fluid_mask/=total_lambda;
    }
    fx_body=fx_fluid-fx_fluid_mask+fx_solid;
    fy_body=fy_fluid-fy_fluid_mask+fy_solid;
}

/** Compute contact force.
 * \param[in] phi the level set value.
 * \return the contact force. */
inline double lbrmt_2d::contact_force(double phi) {
    return phi>=epsilon?0.:0.5*(1.-phi/epsilon);
}

/** Return the ref_map object index in the mmap that matches the object ID.
 * \param[in] i the x index.
 * \param[in] j the y index.
 * \param[in] k the index of the f array.
 * \param[in] id the object ID.
 * \return the ref_map object index in the mmap. */
inline int lbrmt_2d::match_id(int i,int j,int k,int id) {
    for(int q=0;q<f[k].counter_mmap;q++) {
        if(f[k].mmap[q].id==id) return q;
    }
    return nobjs;
}

/** Return the ref_map object index in the mmap that matches the object ID for fbase.
 * \param[in] k the index of the fbase array.
 * \param[in] id the object ID.
 * \return the ref_map object index in the mmap. */
inline int lbrmt_2d::match_base_id(int k,int id) {
    for(int q=0;q<fbase[k].counter_mmap;q++) {
        if(fbase[k].mmap[q].id==id) return q;
    }
    // TODO: better way to detect not matching
    return nobjs;
}

/** Append a ref_map object to the mmap list of a node, doubling the list length when it is full.
 * The ref_map objects are copied by assignment, since the class is not trivially copyable.
 * \param[in] k the index of the node in the fbase array.
 * \param[in] rmap the ref_map object to append.
 * \return the index of the new ref_map object in the mmap list. */
inline int lbrmt_2d::push_ref_map(int k,const ref_map &rmap) {
    lattice &node=fbase[k];
    if(node.counter_mmap==node.max_mmap) {
        // Allocate more memory by doubling max_mmap
        int nmax_mmap=node.max_mmap>0?node.max_mmap<<1:4;
        ref_map* nmmap=new ref_map[nmax_mmap];
        // Copy the existing ref_map objects to the new array
        for(int q=0;q<node.counter_mmap;q++) nmmap[q]=node.mmap[q];
        delete [] node.mmap;
        node.mmap=nmmap;
        node.max_mmap=nmax_mmap;
    }
    node.mmap[node.counter_mmap]=rmap;
    return node.counter_mmap++;
}

/** A smoothed Heaviside function with a transition region.
 * \param[in] phi the level set value.
 * \return the smoothed Heaviside value. */
inline double lbrmt_2d::heaviside(double phi) {
    if(phi>=epsilon) return 0.;       // Fluid
    else if(phi<=-epsilon) return 1.; // Solid
    else {
        // 2020 JFM Heaviside function
        double xx=phi/epsilon;
        return 1.-0.5*(1.+xx+1./M_PI*sin(M_PI*xx));
    }
}

/** A smoothed delta function with a transition region.
 * \param[in] phi the level set value.
 * \return the smoothed delta value. */
inline double lbrmt_2d::delta(double phi) {
    if(phi>epsilon) return 0.;       // Fluid
    else if(phi<-epsilon) return 0.; // Solid
    else {
        // 2020 JFM delta function
        double xx=phi/epsilon;
        return 0.5*(1.+cos(M_PI*xx));
    }
}

/** Count total number of ref_map objects. */
void lbrmt_2d::diag_count_ref_map() {
    int count_ref_map=0;
    int count_max_mmap=0;
#pragma omp parallel for reduction(+:count_ref_map,count_max_mmap)
    for(int j=0;j<ny;j++) {
        for(int i=0;i<nx;i++) {
            int k=j*nxb+i;
            // Check max mmap length
            int f_max_mmap=f[k].max_mmap;
            count_max_mmap+=f_max_mmap;
            // Check number of ref_map objects
            int f_counter_mmap=f[k].counter_mmap;
            if(f_counter_mmap>0)
            count_ref_map+=f_counter_mmap;
            
        }
    }
    if(int(time)%1000==0) printf("time = %g, total ref_map = %d, max mmap = %d\n",time,count_ref_map,count_max_mmap);
}

/** Compute the total density of the simulation domain. */
void lbrmt_2d::diag_total_rho() {
    double total_rho=0.;
#pragma omp parallel for reduction(+:total_rho)
    for(int j=0;j<ny;j++) {
        for(int i=0;i<nx;i++) {
            int k=j*nxb+i;
            total_rho+=f[k].rho;
        }
    }
    if(int(time)%100==0) printf("time = %g, total density = %.16f, average density = %.16f\n",time,total_rho,total_rho/nx/ny);
}
/************************************ Checkpoints ************************************/

/** The node fields a checkpoint holds, in its order. */
static double lattice::* const checkpoint_fields[24]={
    &lattice::rho,&lattice::ux,&lattice::uy,
    &lattice::f0,&lattice::f1,&lattice::f2,&lattice::f3,&lattice::f4,&lattice::f5,&lattice::f6,&lattice::f7,&lattice::f8,
    &lattice::feq0,&lattice::feq1,&lattice::feq2,&lattice::feq3,&lattice::feq4,&lattice::feq5,&lattice::feq6,&lattice::feq7,&lattice::feq8,
    &lattice::Fx,&lattice::Fy,&lattice::total_lambda};
/** The names of the node fields in a checkpoint. */
static const char *checkpoint_field_names[24]={"rho","ux","uy","f0","f1","f2","f3","f4","f5","f6","f7","f8",
    "feq0","feq1","feq2","feq3","feq4","feq5","feq6","feq7","feq8","Fx","Fy","tlambda"};
/** The number of node fields in a checkpoint. */
static const int checkpoint_field_count=24;
/** The number of arrays in a checkpoint: the node fields, the list lengths and the nine entry arrays. */
static const int checkpoint_array_count=checkpoint_field_count+10;
/** The magic of a checkpoint file. */
static const char checkpoint_magic[8]={'L','B','R','M','T','C','K','P'};

/** The start of a vector's storage, or NULL when it is empty.
 * \param[in] v the vector.
 * \return the pointer. */
template<class T>
static const void* vector_start(const std::vector<T> &v) {
    return v.empty()?NULL:static_cast<const void*>(&v[0]);
}

/** Find an array of a container file by name; the run stops if it is missing.
 * \param[in] arrays the arrays.
 * \param[in] name the name.
 * \return the array. */
static const frame_array& find_array(const std::vector<frame_array> &arrays,const char *name) {
    for(size_t q=0;q<arrays.size();q++) if(strncmp(arrays[q].name,name,8)==0) return arrays[q];
    fprintf(stderr,"Error: the checkpoint has no array %s\n",name);
    exit(1);
}

/** Assemble the file name of a frame's checkpoint in outbuf.
 * \param[in] fr the frame number.
 * \param[in] temporary whether to add the .tmp suffix of a file being written. */
void lbrmt_2d::checkpoint_name(int fr,bool temporary) {
    sprintf(outbuf,"%s/ck_%04d.bin%s",outdir,fr,temporary?".tmp":"");
}

/** Write the checkpoint of a frame and drop the oldest ones beyond checkpoint_keep.
 * \param[in] fr the frame number. */
void lbrmt_2d::write_checkpoint(int fr) {
    checkpoint_name(fr,true);
    std::string temporary(outbuf);
    write_checkpoint_file(temporary.c_str(),fr);
    checkpoint_name(fr,false);
    if(rename(temporary.c_str(),outbuf)!=0) {
        fprintf(stderr,"Error renaming the checkpoint \"%s\"\n",temporary.c_str());
        exit(1);
    }
    checkpoint_frames.push_back(fr);
    while(checkpoint_keep>0&&(int)checkpoint_frames.size()>checkpoint_keep) {
        checkpoint_name(checkpoint_frames.front(),false);
        remove(outbuf);
        checkpoint_frames.erase(checkpoint_frames.begin());
    }
}

/** Write the state to a checkpoint file.
 * \param[in] filename the file to write.
 * \param[in] fr the frame number. */
void lbrmt_2d::write_checkpoint_file(const char *filename,int fr) {
    const int nfield=checkpoint_field_count;
    long n=(long)nxb*nyb;
    // The lists' lengths and their entries
    std::vector<int> nmmap(n),ecc,eid;
    std::vector<double> ex,ey,ecx,ecy,ephi,edet,elam;
    long nentries=0;
    for(long k=0;k<n;k++) {
        nmmap[k]=fbase[k].counter_mmap;
        nentries+=nmmap[k];
    }
    ex.reserve(nentries);ey.reserve(nentries);ecx.reserve(nentries);ecy.reserve(nentries);
    ephi.reserve(nentries);edet.reserve(nentries);elam.reserve(nentries);ecc.reserve(nentries);eid.reserve(nentries);
    for(long k=0;k<n;k++) {
        for(int q=0;q<fbase[k].counter_mmap;q++) {
            const ref_map &r=fbase[k].mmap[q];
            ex.push_back(r.X);ey.push_back(r.Y);ecx.push_back(r.cX);ecy.push_back(r.cY);
            ephi.push_back(r.phi);edet.push_back(r.detF);elam.push_back(r.lambda);
            ecc.push_back(r.cc);eid.push_back(r.id);
        }
    }
    // Pack the arrays in parallel, each node field gathered into the thread's own buffer
    const int narrays=checkpoint_array_count;
    std::vector<frame_array> arrays(narrays);
#pragma omp parallel for schedule(dynamic)
    for(int a=0;a<narrays;a++) {
        if(a<nfield) {
            std::vector<double> v(n);
            for(long k=0;k<n;k++) v[k]=fbase[k].*checkpoint_fields[a];
            pack_frame_array(arrays[a],checkpoint_field_names[a],"<f8",&v[0],n,8);
        } else switch(a-nfield) {
            case 0: pack_frame_array(arrays[a],"nmmap","<i4",&nmmap[0],n,4);break;
            case 1: pack_frame_array(arrays[a],"X","<f8",vector_start(ex),nentries,8);break;
            case 2: pack_frame_array(arrays[a],"Y","<f8",vector_start(ey),nentries,8);break;
            case 3: pack_frame_array(arrays[a],"cX","<f8",vector_start(ecx),nentries,8);break;
            case 4: pack_frame_array(arrays[a],"cY","<f8",vector_start(ecy),nentries,8);break;
            case 5: pack_frame_array(arrays[a],"phi","<f8",vector_start(ephi),nentries,8);break;
            case 6: pack_frame_array(arrays[a],"detF","<f8",vector_start(edet),nentries,8);break;
            case 7: pack_frame_array(arrays[a],"lambda","<f8",vector_start(elam),nentries,8);break;
            case 8: pack_frame_array(arrays[a],"cc","<i4",vector_start(ecc),nentries,4);break;
            case 9: pack_frame_array(arrays[a],"id","<i4",vector_start(eid),nentries,4);break;
        }
    }
    int header[7]={1,1,fr,nxb,nyb,nobjs,(int)nentries};
    write_array_file(filename,checkpoint_magic,header,time,arrays);
}

/** Read the state from a checkpoint file and return its frame number.
 * \param[in] filename the file to read.
 * \return the frame number of the checkpoint. */
int lbrmt_2d::read_checkpoint_file(const char *filename) {
    const int nfield=checkpoint_field_count;
    int header[8];
    std::vector<frame_array> arrays;
    read_array_file(filename,checkpoint_magic,header,time,arrays);
    if(header[0]!=1||header[1]!=1||header[3]!=nxb||header[4]!=nyb||header[5]!=nobjs) {
        fprintf(stderr,"Error: the checkpoint \"%s\" (version %d, %dx%d nodes, %d objects) does not match "
            "this run (%dx%d nodes, %d objects)\n",filename,header[0],header[3],header[4],header[5],nxb,nyb,nobjs);
        exit(1);
    }
    if((int)arrays.size()!=checkpoint_array_count) {
        fprintf(stderr,"Error: the checkpoint \"%s\" holds %d arrays, not the %d of this solver's state\n",
            filename,(int)arrays.size(),checkpoint_array_count);
        exit(1);
    }
    int fr=header[2];
    long n=(long)nxb*nyb,nentries=header[6];
    // Node fields
    std::vector<double> v(n);
    for(int a=0;a<nfield;a++) {
        unpack_frame_array(find_array(arrays,checkpoint_field_names[a]),&v[0],n,8);
        for(long k=0;k<n;k++) fbase[k].*checkpoint_fields[a]=v[k];
    }
    // The lists, rebuilt in the order they were written
    std::vector<int> nmmap(n),ecc(nentries),eid(nentries);
    std::vector<double> ex(nentries),ey(nentries),ecx(nentries),ecy(nentries),ephi(nentries),edet(nentries),elam(nentries);
    unpack_frame_array(find_array(arrays,"nmmap"),&nmmap[0],n,4);
    if(nentries>0) {
        unpack_frame_array(find_array(arrays,"X"),&ex[0],nentries,8);
        unpack_frame_array(find_array(arrays,"Y"),&ey[0],nentries,8);
        unpack_frame_array(find_array(arrays,"cX"),&ecx[0],nentries,8);
        unpack_frame_array(find_array(arrays,"cY"),&ecy[0],nentries,8);
        unpack_frame_array(find_array(arrays,"phi"),&ephi[0],nentries,8);
        unpack_frame_array(find_array(arrays,"detF"),&edet[0],nentries,8);
        unpack_frame_array(find_array(arrays,"lambda"),&elam[0],nentries,8);
        unpack_frame_array(find_array(arrays,"cc"),&ecc[0],nentries,4);
        unpack_frame_array(find_array(arrays,"id"),&eid[0],nentries,4);
    }
    long e=0;
    for(long k=0;k<n;k++) {
        lattice &node=fbase[k];
        node.counter_mmap=0;
        for(int q=0;q<nmmap[k];q++,e++) {
            if(e>=nentries) {
                fprintf(stderr,"Error: the checkpoint \"%s\" lists more entries than it holds\n",filename);
                exit(1);
            }
            ref_map r(ex[e],ey[e],ephi[e],eid[e]);
            r.cX=ecx[e];r.cY=ecy[e];r.cc=ecc[e];r.detF=edet[e];r.lambda=elam[e];
            push_ref_map(k,r);
        }
    }
    // Resume at the step after the checkpoint
    resume_frame=fr;
    resume_step=int(time+0.5);
    extrap_count=INT_MAX;
    fold_fluid_count=0;
    checkpoint_frames.clear();
    checkpoint_frames.push_back(fr);
    return fr;
}

/** Read the checkpoint of a frame from <outdir>/ck_NNNN.bin.
 * \param[in] fr the frame number. */
void lbrmt_2d::read_checkpoint(int fr) {
    checkpoint_name(fr,false);
    std::string filename(outbuf);
    read_checkpoint_file(filename.c_str());
}

/** Find the newest checkpoint in the output directory.
 * \param[in] nout the number of output intervals, the largest frame number possible.
 * \return the frame number of the newest ck_NNNN.bin, or -1 if there is none. */
int lbrmt_2d::latest_checkpoint(int nout) {
    for(int fr=nout;fr>=0;fr--) {
        checkpoint_name(fr,false);
        FILE *fp=fopen(outbuf,"rb");
        if(fp!=NULL) {
            fclose(fp);
            return fr;
        }
    }
    return -1;
}
