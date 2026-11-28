// Regression and timing hook, force-included (g++ -include) into an unmodified driver sim_*.cc.
//
// It renames lbrmt_2d::solve to regress_solve in this translation unit only, and defines
// regress_solve as solve()'s steps without frame output, timed per phase with omp_get_wtime(). A
// tree that defines LBRMT_STEP_TIMED times its own phases in step(), so the hook calls step();
// for older trees it repeats their phase sequence (keep it in step with them). At the end it writes a full-precision
// binary dump of the state, so that two builds can be compared value by value with compare_dump.
//
// Environment:
//   REGRESS_STEPS       number of steps (overrides niters from the cfg; anything the driver
//                       derives from niters, such as the rotor period, keeps the cfg value)
//   REGRESS_DUMP        path of the binary dump to write (none if unset)
//   REGRESS_KEEP_ORDER  if 1, write each node's ref_maps in list order instead of sorted by id,
//                       so that the comparison also checks the order the lists were built in
//   REGRESS_CKPT_WRITE  <path>:<step>, write a checkpoint at that step (trees with LBRMT_CHECKPOINT)
//   REGRESS_CKPT_READ   <path>, resume from that checkpoint (trees with LBRMT_CHECKPOINT)
//
// Dump layout: int nxb, nyb, nobjs; double time; then for each of the nxb*nyb nodes in memory
// order 16 doubles (rho, ux, uy, f0..f8, Fx, Fy, ss, total_lambda), an int count, and count
// ref_maps of 2 ints (id, cc) and 5 doubles (X, Y, phi, detF, lambda).
#ifndef REGRESS_HOOK_HH
#define REGRESS_HOOK_HH

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include "omp.h"

#define solve regress_solve
#include "lbrmt_2d.hh"

/** One ref_map of a node, as written to the dump. */
struct regress_entry {
    /** The object id. */
    int id;
    /** The extrapolation layer (0 inside the solid). */
    int cc;
    /** The reference map, x component. */
    double X;
    /** The reference map, y component. */
    double Y;
    /** The level set value. */
    double phi;
    /** The Jacobian determinant of the deformation gradient. */
    double detF;
    /** The solid fraction. */
    double lambda;
    /** Order entries by object id.
     * \param[in] o the entry to compare with.
     * \return true if this entry's id is smaller. */
    bool operator<(const regress_entry &o) const {return id<o.id;}
};

/** Run the solver's phase sequence for a number of steps, print the time spent in each phase,
 * and write the final state to the dump named by REGRESS_DUMP.
 * \param[in] niters the number of iterations, unless REGRESS_STEPS is set.
 * \param[in] nout the number of output frames (unused: no frames are written).
 * \param[in] bctype the type of boundary conditions.
 * \param[in] fx_fluid the x component of external force density on the fluid nodes.
 * \param[in] fy_fluid the y component of external force density on the fluid nodes. */
inline void lbrmt_2d::regress_solve(int niters,int nout,int bctype,double fx_fluid,double fy_fluid) {
    const char *steps_env=getenv("REGRESS_STEPS");
    if(steps_env!=NULL) niters=atoi(steps_env);
    const char *order_env=getenv("REGRESS_KEEP_ORDER");
    bool keep_order=order_env!=NULL&&strcmp(order_env,"1")==0;
    (void) nout;
    // Resume from a checkpoint, and write one at a step, in trees that have them
    int t0=0;
#ifdef LBRMT_CHECKPOINT
    int ckpt_step=-1;
    std::string ckpt_path;
    const char *ckpt_read=getenv("REGRESS_CKPT_READ"),*ckpt_write=getenv("REGRESS_CKPT_WRITE");
    if(ckpt_read!=NULL) {
        read_checkpoint_file(ckpt_read);
        t0=resume_step;
    }
    if(ckpt_write!=NULL) {
        const char *colon=strrchr(ckpt_write,':');
        if(colon==NULL) {fprintf(stderr,"REGRESS_CKPT_WRITE must be <path>:<step>\n");exit(1);}
        ckpt_path.assign(ckpt_write,colon-ckpt_write);
        ckpt_step=atoi(colon+1);
    }
#endif

#ifdef LBRMT_STEP_TIMED
    // The tree's step() times its own phases, in the order of step_phase_name()
    const int nphases=n_step_phases;
    const char *names[n_step_phases];
    for(int p=0;p<nphases;p++) names[p]=step_phase_name(p);
    double phase_time[n_step_phases];
    for(int p=0;p<nphases;p++) phase_time[p]=0.;
    double wall0=omp_get_wtime();
    for(int t=t0+1;t<niters+1;t++) {
        step(bctype,fx_fluid,fy_fluid,phase_time);
        time+=1.0;
#ifdef LBRMT_CHECKPOINT
        if(t==ckpt_step) write_checkpoint_file(ckpt_path.c_str(),0);
#endif
    }
#else
    // The phases of lbrmt_2d::solve, in its order
    const int nphases=12;
    const char *names[nphases]={"remap","extrap","total_solid_fraction","compute_stress",
        "force_density","equilibrium","force","collide","bc","stream","hydro","obstacle"};
    double phase_time[nphases];
    for(int p=0;p<nphases;p++) phase_time[p]=0.;
    // Trees that define LBRMT_REMAP_AT_STEP_END (fix 2 of the flux correction, before step()
    // timed itself) update the reference map after stream(); older trees update it first
#ifdef LBRMT_REMAP_AT_STEP_END
    const bool remap_at_end=true;
#else
    const bool remap_at_end=false;
#endif
    double ta,tb,wall0=omp_get_wtime();
    for(int t=t0+1;t<niters+1;t++) {
#define REGRESS_TIMED(idx,call) ta=omp_get_wtime();call;tb=omp_get_wtime();phase_time[idx]+=tb-ta;
        if(!remap_at_end) {
            REGRESS_TIMED(0,remap())
            REGRESS_TIMED(1,extrap())
            REGRESS_TIMED(2,total_solid_fraction())
        }
        REGRESS_TIMED(3,compute_stress())
        REGRESS_TIMED(4,force_density(fx_fluid,fy_fluid,bctype))
        REGRESS_TIMED(5,equilibrium())
        REGRESS_TIMED(6,force())
        REGRESS_TIMED(7,collide())
        REGRESS_TIMED(8,bc(bctype))
        REGRESS_TIMED(9,stream())
        if(remap_at_end) {
            REGRESS_TIMED(0,remap())
            REGRESS_TIMED(1,extrap())
            REGRESS_TIMED(2,total_solid_fraction())
        }
        REGRESS_TIMED(10,hydro())
        REGRESS_TIMED(11,obstacle())
#undef REGRESS_TIMED
        time+=1.0;
    }
#endif
    double wall=omp_get_wtime()-wall0;
    printf("REGRESS steps %d threads %d wall %.6f ms/step %.4f\n",niters,omp_get_max_threads(),
           wall,niters>0?1e3*wall/niters:0.);
    for(int p=0;p<nphases;p++)
        printf("REGRESS phase %-22s %10.4f ms/step %6.2f%%\n",names[p],
               niters>0?1e3*phase_time[p]/niters:0.,wall>0?100.*phase_time[p]/wall:0.);

    // Write the dump
    const char *dump_path=getenv("REGRESS_DUMP");
    if(dump_path==NULL) return;
    FILE *fd=fopen(dump_path,"wb");
    if(fd==NULL) {fprintf(stderr,"REGRESS cannot open dump %s\n",dump_path);exit(1);}
    int header[3]={nxb,nyb,nobjs};
    fwrite(header,sizeof(int),3,fd);
    fwrite(&time,sizeof(double),1,fd);
    std::vector<regress_entry> entries;
    for(int k=0;k<nxb*nyb;k++) {
        lattice &n=fbase[k];
        double v[16]={n.rho,n.ux,n.uy,n.f0,n.f1,n.f2,n.f3,n.f4,n.f5,n.f6,n.f7,n.f8,
                      n.Fx,n.Fy,n.ss,n.total_lambda};
        fwrite(v,sizeof(double),16,fd);
        entries.clear();
        for(int q=0;q<n.counter_mmap;q++) {
            ref_map &r=n.mmap[q];
            regress_entry e;
            e.id=r.id;e.cc=r.cc;e.X=r.X;e.Y=r.Y;e.phi=r.phi;e.detF=r.detF;e.lambda=r.lambda;
            entries.push_back(e);
        }
        // A stable sort, so that a list holding an id twice (which breaks an invariant) still
        // gives the same dump for the same list
        if(!keep_order) std::stable_sort(entries.begin(),entries.end());
        int count=entries.size();
        fwrite(&count,sizeof(int),1,fd);
        for(int q=0;q<count;q++) {
            int iv[2]={entries[q].id,entries[q].cc};
            double dv[5]={entries[q].X,entries[q].Y,entries[q].phi,entries[q].detF,entries[q].lambda};
            fwrite(iv,sizeof(int),2,fd);
            fwrite(dv,sizeof(double),5,fd);
        }
    }
    if(fclose(fd)!=0) {fprintf(stderr,"REGRESS cannot write dump %s\n",dump_path);exit(1);}
    printf("REGRESS dump written to %s%s\n",dump_path,keep_order?" (list order kept)":"");
}

#endif
