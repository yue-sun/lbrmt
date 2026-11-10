#ifndef LBRMT_2D_HH
#define LBRMT_2D_HH

#include <vector>

#include "file.hh"
#include "lattice.hh"
#include "obj_field.hh"
#include "object.hh"

/** Defined because step() times its own phases, so the regression hook can call step() itself. */
#define LBRMT_STEP_TIMED
/** Defined because the regression hook tests the checkpoint. */
#define LBRMT_CHECKPOINT

class lbrmt_2d {
    public:
        /******************************* Physical parameters *********************************/
        /** Fluid density. */
        const double rho_f;
        /** Reynolds number. */
        const double Re;
        /** Relaxation time. */
        const double tau;
        /** Kinematic viscosity. */
        const double nu;
        /** Blur zone half-width. */
        const double epsilon;

        /*************************** Simulation domain dimensions ****************************/
        /** Number of grid points in the x direction, and that padded with buffer nodes. */
        const int nx,nxb;
        /** Number of grid points in the y direction, and that padded with buffer nodes. */
        const int ny,nyb;
        /** Lower and upper bound of simulation domain in the x direction. */
        const double ax,bx;
        /** Lower and upper bound of simulation domain in the y direction. */
        const double ay,by;

        /*********************************** Miscellaneous ***********************************/
        /** Boundary condition types. */
        int bctype;
        /** Initial fluid velocity. */
        double ux0,uy0;
        /** Number of all solid objects. */
        int nobjs;
        /** Simulation time. */
        double time;
        /** Frames between checkpoints (0: none); one is also written at the last frame. */
        int checkpoint_interval;
        /** Number of checkpoints kept (0: all). */
        int checkpoint_keep;
        /** Frame and step of the checkpoint the run resumed from (-1 and 0: a fresh start). */
        int resume_frame,resume_step;

        /********************************* Simulation arrays *********************************/
        /** A pointer to all nodes including the buffer nodes. */
        lattice *fbase;
        /** A pointer to only physically-defined nodes. */
        lattice *f;
        /** A pointer to a boolean array of rigid obstacles. */
        bool *obs;

        /** Instantitate class object. */
        lbrmt_2d(double rho_f_,double Re_,double tau_,double epsilon_,
            int nx_,int ny_,double ax_,double bx_,double ay_,double by_,
            int bctype_,int nobjs, char *outdir_,
            const char *obsfile_=NULL,double ux0=0.,double uy0=0.);
        /** Destroy class object. */
        ~lbrmt_2d();

        /****************************** Initialization routine *******************************/
        /** Add solid objects. */
        void add_object(object *o,mat_const *mc,int oid);
        /** Initialize reference map of solid nodes. */
        void init_remap();
        /** Initialize hydro variables of all nodes. */
        void init_hydro(double rho,double macro_ux,double macro_uy,double fx_fluid=0.,double fy_fluid=0.);
        /** Initialize populations of all nodes. */
        void init_pop();
        /** Initialization function called in the main routine. */
        void initialize(double rho_f,double macro_ux,double macro_uy,int bctype,double fx_fluid=0.,double fy_fluid=0.);

        /*********************************** Main routine ************************************/
        /** Copy the streamed populations into f, compute the hydro variables, hold obstacles at rest. */
        void hydro();
        /** Calculate updated reference map field. */
        void remap();
        /** Extrapolate the reference map values in the blur zone positive direction. */
        void extrap();
        /** Re-evaluate the level set and solid fraction of every ref_map from its reference map. */
        void relabel();
        /** Calculate the total solid fractions for all objects. */
        void total_solid_fraction();
        /** Calculate all stress for all solid nodes, including the edges on all four walls. */
        void compute_stress();
        /** Helper function to calculate penalized-incompressible solid stress tensor. */
        template<bool left>
        void solid_stress(int i,int j,int k,int id,ref_map &rmap_center,object *o,double G,double edge_total);
        /** Helper function to calculate collision stress based on contact forces between solid objects. */
        template<bool left>
        void collision_stress(int i,int j,int k,int id,int q,ref_map &rmap_center,object *o,double G);
        /** Calculate the equilibrium populations of the initial state. */
        void equilibrium();
        /** Relax every node in one pass: equilibrium, forcing term and collision. */
        void collide();
        /** Compute the external force density. */
        void force_density(double fx_fluid,double fy_fluid,int bctype);
        /** Set the boundary conditions. */
        void bc(int bctype);
        /** Move populations along D2Q9 directions, with halfway bounce-back at obstacles. */
        void stream();
        /** Number of phases in one time step (see step()). */
        static const int n_step_phases=9;
        /** The name of a phase of step(), in the order in which step() times them. */
        static const char* step_phase_name(int p);
        /** Advance the solution by one time step, optionally timing each phase. */
        void step(int bctype,double fx_fluid,double fy_fluid,double *phase_time=NULL);
        /** Main solve routine, writing nout+1 frames, frame f at step f*niters/nout rounded down. */
        void solve(int niters,int nout,int bctype,double fx_fluid=0.,double fy_fluid=0.);
        /** Main solve routine with per-phase wall-clock timing, writing the frames as solve() does. */
        void solve_time(int niters,int nout,int bctype,double fx_fluid=0.,double fy_fluid=0.);

        /**************************** Boundary conditions routine ****************************/
        /** Periodic channel boundary conditions for lbm variables. */
        void pbc_lbm();
        /** Open channel boundary conditions for lbm variables (not reachable: bctype 2 is rejected). */
        void obc_lbm();
        /** Fully no-slip box boundary conditions for lbm variables. */
        void fnbc_lbm();
        /** Fully periodic channel boundary conditions for lbm variables. */
        void fpbc_lbm();
        /** Lid-driven cavity boundary conditions for lbm variables. */
        void ldc_lbm();
        /** Taylor–Green vortex for lbm variables. */
        void taylor_green(double t,double x,double y,double scale,double &rho,double &ux,double &uy);
        
        /***************************** Post-processing routine *******************************/
        /** Set output directory. */
        void set_dir(char *outdir_);
        /** Write an output frame. */
        void output(int fr);
        /** Write the checkpoint of a frame and drop the oldest ones beyond checkpoint_keep. */
        void write_checkpoint(int fr);
        /** Write the state to a checkpoint file. */
        void write_checkpoint_file(const char *filename,int fr);
        /** Read the checkpoint of a frame. */
        void read_checkpoint(int fr);
        /** Read the state from a checkpoint file and return its frame number. */
        int read_checkpoint_file(const char *filename);
        /** The frame of the newest checkpoint in the output directory, or -1. */
        int latest_checkpoint(int nout);

        /******************************** Diagnostic routine *********************************/
        /** Count total number of ref_map objects. */
        void diag_count_ref_map();
        /** Compute the total density of the simulation domain. */
        void diag_total_rho();

    private:
        /** An array of pointers to obj_field classes, which contain the fields for each solid
         *  in the simulation. */
        obj_field **of_list;
        /** Output directory filename. */
        char *outdir;
        /** Buffer for assembling output filename. */
        char *outbuf;
        /** List of (k,id) pairs of the extrapolation layer being built. */
        std::vector<int> layer_list;
        /** Per-thread lists of (k,id) pairs for the layer being built. */
        std::vector<int> *thread_list;
        /** Offsets of the per-thread lists in layer_list, then its length. */
        int *thread_offset;
        /** Number of per-thread lists allocated. */
        int thread_list_count;
        /** Number of (k,id) pairs handled by the last extrap() call. */
        int extrap_count;
        /** Number of fluid entries whose map folded (det<=0) in remap() since the last frame. */
        int fold_fluid_count;
        /** Frames of this run's checkpoints that still exist. */
        std::vector<int> checkpoint_frames;
        /** Assemble a checkpoint's file name in outbuf. */
        void checkpoint_name(int fr,bool temporary);
        /** Copy constructor, not defined: a copy would free the owned arrays twice. */
        lbrmt_2d(const lbrmt_2d &other);
        /** Copy assignment, not defined, like the copy constructor. */
        lbrmt_2d& operator=(const lbrmt_2d &other);
        /** The step at which an output frame is written. */
        inline int frame_step(int fr,int niters,int nout);
        /** Add the wall time since the last lap to a phase's total, when timing. */
        inline void phase_lap(double *phase_time,int phase,double &t_last);
        /** Second-order ENO upwinding method. */
        inline double eno2(double v0,double v1,double v2,double v3);
        /** Test whether a node can still join an extrapolation layer for an object. */
        inline bool needs_layer(int k,int id);
        /** Add a node to an extrapolation layer for one object. */
        inline void build_layer(int k,int ll,int id);
        /** Add a node to the layer being built for an object, if it can join it. */
        inline void add_to_layer(int k,int ll,int id,std::vector<int> &l);
        /** Gather the per-thread lists into the layer list inside a parallel region. */
        inline void gather_layer(int t,int nt);
        /** Set the extrapolated reference map value of each layer in the blur zone positive direction. */
        inline void set_layer(int i,int j,int k,int id);
        /** Return the ref_map object of an object at a node if it is known data for extrapolating a layer. */
        inline const ref_map* known_node(int k,int id,int ll);
        /** Scan the window for solids for reference map values extrapolation. */
        inline void scan_solids(int id,int i,int j,int k,int ll,double x,double y,int w,double &nsolid,double &sx,double &sy,double &sxx,double &syy,double &sxy,
            double &sX,double &sY,double &sxX,double &syX,double &sxY,double &syY,double &xavg,double &yavg,double &Xavg,double &Yavg,
            double &ATA11,double &ATA12,double &ATA21,double &ATA22,double &detATA);
        /** Calculate the deviatoric part of an incompressible solid stress tensor. */
        inline void calc_fft(double X,double Y,double Xx,double Xy,double Yx,double Yy,double &J,double &BP11,double &BP12,double &BP21,double &BP22,object *o);
        /** Calculate the determinant of the deformation gradient tensor. */
        inline double calc_detF(double Xx,double Xy,double Yx,double Yy);
        /** Calculate the inverse of determinant of the deformation gradient tensor. */
        inline double calc_invdetF(double Xx,double Xy,double Yx,double Yy);
        /** The smoothed solid fraction of one object on the left or bottom edge of a node. */
        template<bool left>
        inline double edge_weight(int i,int j,int k,const ref_map &rmap_center);
        /** Test whether either endpoint of a node's left or bottom edge is in an object's blur zone. */
        template<bool left>
        inline bool edge_in_blur(int i,int j,int k,const ref_map &rmap_center);
        /** Calculate the target density difference of a node for the smooth flux correction (Eq. 12). */
        inline double target_density(int k);
        /** Compute the body force density on one node. */
        inline void body_force(int i,int j,int k,double total_lambda,double fx_fluid,double fy_fluid,int bctype,
            double &fx_body,double &fy_body);
        /** Compute contact force. */
        inline double contact_force(double phi);
        /** Return the ref_map object index in the mmap that matches the object ID. */
        inline int match_id(int i,int j,int k,int id);
        /** Return the ref_map object index in the mmap that matches the object ID for fbase. */
        inline int match_base_id(int k,int id);
        /** Append a ref_map object to the mmap list of a node, growing the list if it is full. */
        inline int push_ref_map(int k,const ref_map &rmap);
        /** A smoothed Heaviside function with a transition region. */
        inline double heaviside(double phi);
        /** A smoothed delta function with a transition region. */
        inline double delta(double phi);
        /** Wall boundary force. */
        inline double delta_func_wall(const double& x) {
            return (1.-x)/x;
        }
};

#endif