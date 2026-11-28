#include <cstdio>
#include <cstring>
#include <string>
#include <sys/types.h>
#include <sys/stat.h>
#include <time.h>

#include "convert_cfg.hh"
#include "convert_unit.hh"
#include "driver_flags.hh"
#include "lbrmt_2d.hh"
#include "omp.h"

int main(int argc,char **argv) {
    // Read the optional flags and check the number of command-line arguments
    bool pass_mach,resume;
    if(!parse_driver_flags(argc,argv,pass_mach,resume)) {
        fputs("Syntax: ./sim_fsi_mix [-m] [-r] <input_file>\n\n"
              "-m pass Mach number limit\n"
              "-r resume from the newest checkpoint of the output directory\n"
              "The input file should have a '.cfg' suffix\n",stderr);
        return 1;
    }

    // Read in the parameters from the input file
    char* infile=argv[argc-1];
    char* outdir=NULL;       // Output directory name
    int niters;              // Number of total simulation iterations
    int nout;                // Number of output frames after the initial one
    int nx;                  // Number of grid points in x direction
    int ny;                  // Number of grid points in y direction
    double epsilon;          // Blur zone half-width
    int bctype;              // Fluid boundary conditions
    double rho_f;            // Dimensionless fluid density
    double Re;               // Reynolds number
    double tau;              // LB relaxation time
    double nu_ph;            // Physical fluid kinematic viscosity
    double ux0;              // Initial fluid velocity in x direction
    double uy0;              // Initial fluid velocity in y direction
    double fx_fluid_ph;      // Physical fluid force density in x direction
    double Cx;               // Length scale (benchmark dimensionless to physical)
    int nobjs;               // Number of solid objects
    int ncheckpoint;         // Frames between checkpoints (0: none)
    int ncheckpoint_keep;    // Number of checkpoints kept (0: all)
    convert_cfg(infile,outdir,niters,nout,nx,ny,epsilon,bctype,
        rho_f,Re,tau,nu_ph,ux0,uy0,fx_fluid_ph,Cx,nobjs,ncheckpoint,ncheckpoint_keep);

    // Set up LB simulation parameters
    double dx=Cx/ny;                // Physical grid spacing
    double ratio=double(nx)/ny;     // Domain aspect ratio
    double L=ny;                    // Characteristic length scale
    double c=sqrt(1./3);            // LB speed of sound
    double cs2=1./3;                // LB speed of sound squared
    double nu=cs2*(tau-0.5);        // LB kinematic viscosity
    double dt=nu/nu_ph*dx*dx;       // Physical time spacing in fluid
    double umax_ph=Re*nu_ph/(L*dx); // Physical umax in fluid
    double umax=Re*nu/L;            // LB umax in fluid
    double Ma=umax/c;               // LB Mach number

    if(Ma>0.3&&!pass_mach) {
        printf("Error: Compressible Mach number %g is too large (Ma*>0.3).\n",Ma);
        return -1;
    }

    // Convert parameter units and calculate LBM values
    double fx_fluid=0.; // LB fluid force density in x direction
    double fy_fluid=0.; // LB fluid force density in y direction
    if(bctype==0) {
        // Arbitrary external force for Poiseuille flow
        double C_g=dx/dt/dt; // Conversion factor of force density
        fx_fluid+=convert_force(fx_fluid_ph,C_g);
        // Poiseuille flow with the given Reynolds number (i.e. umax)
        fx_fluid+=umax*8.*nu/L/L;
    }

    // Get bctype text string
    std::string bctext;
    switch(bctype) {
        case 0: bctext="periodic channel";break;
        case 3: bctext="fully no-slip box";break;
        case 4: bctext="fully periodic box";break;
        case 7: bctext="lid-driven cavity";break;
        case 8: bctext="Taylor–Green vortex";break;
    }

    // Print simulation parameters
    printf("Input file: %s\n"
           "Output directory: %s\n"
           "==========================================================================\n"
           "Parameters                              Variables      Values\n"
           "==========================================================================\n"
           "total simulation iterations             niters:        %d\n"
           "number of output frames                 nout:          %d\n"
           "number of grid points in x              nx:            %d\n"
           "number of grid points in y              ny:            %d\n"
           "blur zone half-width                    epsilon:       %g\n"
           "fluid boundary conditions               bctype:        %s\n"
           "dimensionless fluid density             rho_f:         %g\n"
           "initial fluid velocity in x             ux0:           %g\n"
           "initial fluid velocity in y             uy0:           %g\n"
           "==========================================================================\n"
           "Reynolds number                         Re:            %g\n"
           "LB relaxation time                      tau:           %g\n"
           "physical fluid kinematic viscosity      nu_ph:         %g\n"
           "LB fluid kinematic viscosity            nu:            %g\n"
           "physical grid spacing                   dx:            %g\n"
           "physical time spacing in fluid          dt:            %g\n"
           "physical umax in fluid                  umax_ph:       %g\n"
           "LB umax in fluid                        umax:          %g\n"
           "LB Mach number                          Ma:            %g\n"
           "LB fluid force density in x             fx_fluid:      %g\n"
           "LB fluid force density in y             fy_fluid:      %g\n"
           "==========================================================================\n"
           "number of solid objects                 nobjs:         %d\n"
           "==========================================================================\n",
           infile,outdir,niters,nout,nx,ny,epsilon,bctext.c_str(),
           rho_f,ux0,uy0,Re,tau,nu_ph,nu,dx,dt,umax_ph,umax,Ma,fx_fluid,fy_fluid,
           nobjs);
    
    // Set up solid geometry and physical properties
    std::vector<object*> objs;
    std::vector<mat_const*> mc;
    if(nobjs>0) {
        // Read in the parameters from the input file for solid objects
        int obj_type; // Solid geometry type
        double rho_s; // Dimensionless solid density
        double G_dim; // Dimensionless solid shear modulus
        double cx;    // Dimensionless center of solid object in x direction
        double cy;    // Dimensionless center of solid object in y direction
        double cr;    // Dimensionless size of solid object
        double drive_period; // Actuation period of a driven solid in LB steps (NaN if not set)
        convert_solid_cfg(infile,obj_type,rho_s,G_dim,cx,cy,cr,drive_period);
        // No solid built here is driven, so an actuation period would have no effect
        if(drive_period==drive_period) {
            fputs("Error: drive_period is only used by driven solids (sim_fsi obj_type 4, 5 and 6, and sim_rotate), which sim_mix does not build\n",stderr);
            exit(1);
        }

        double C_rho=1000.0;          // Conversion factor of density
        double C_G=C_rho*dx*dx/dt/dt; // Conversion factor of small-strain shear modulus
        double C_g=dx/dt/dt;          // Conversion factor of force density
        double G_ph=G_dim*C_rho;      // Physical solid shear modulus
        double grav=convert_set_force(rho_f,rho_s,C_g);
        bool set_velocity=false;

        object *os=NULL;
        mat_const *one_mc;
        // Create object based on solid type and get obj_type text string
        std::string objtext;
        // Only two layouts are built: 100 circles, or 22*11+44*6=506 ellipses requested as nobjs 500
        if(!((nobjs==100&&obj_type==0)||(nobjs==500&&obj_type==7))) {
            fprintf(stderr,"Error: sim_mix builds nobjs 100 with obj_type 0 (circles) or nobjs 500 with obj_type 7\n"
                           "(506 ellipses), not nobjs %d with obj_type %d\n",nobjs,obj_type);
            exit(1);
        }

        // Small mixing example objects = 100
        if(nobjs==100) {
            // Top levels: heavier solids
            for(int i=-5;i<5;i++) {
                for(int j=0;j<5;j++) {
                    rho_s=1.25;
                    grav=convert_set_force(rho_f,rho_s,C_g);
                    int sx=nx/nx,sy=ny/ny;
                    switch(obj_type) {
                        case 0: os=new obj_circle(cx*nx+(i+0.5)*(2*cr*fmin(nx,ny)+5.)*sx,cy*ny+(j+0.5)*2*(cr*fmin(nx,ny)+2.5)*sy,cr*fmin(nx,ny),grav);
                                objtext="circle";
                                break;
                    }
                    objs.push_back(os);
                    // Assign material constants
                    one_mc=new mat_const(convert_G(G_ph,C_G),rho_s,set_velocity);
                    mc.push_back(one_mc);
                }
            }
            // Bottom levels: lighter solids
            for(int i=-5;i<5;i++) {
                for(int j=-5;j<0;j++) {
                    rho_s=0.83;
                    grav=convert_set_force(rho_f,rho_s,C_g);
                    int sx=nx/nx,sy=ny/ny;
                    switch(obj_type) {
                        case 0: os=new obj_circle(cx*nx+(i+0.5)*(2*cr*fmin(nx,ny)+5.)*sx,cy*ny+(j+0.5)*2*(cr*fmin(nx,ny)+2.5)*sy,cr*fmin(nx,ny),grav);
                                objtext="circle";
                                break;
                    }
                    objs.push_back(os);
                    // Assign material constants
                    one_mc=new mat_const(convert_G(G_ph,C_G),rho_s,set_velocity);
                    mc.push_back(one_mc);
                }
            }
        }
        // Big mixing example objects = 1000
        else if(nobjs==500) {
            // Top levels: heavier solids
            for(int i=-11;i<11;i++) {
                for(int j=0;j<11;j++) {
                    rho_s=1.25;
                    grav=convert_set_force(rho_f,rho_s,C_g);
                    int sx=nx/nx,sy=ny/ny;
                    switch(obj_type) {
                        case 7: os=new obj_ellipse(cx*nx+(i+0.5)*(2.5*cr*nx)*sx,cy*ny+(j+0.5)*2*(1.25*cr*ny)*sy,cr*fmin(nx,ny),0.25,1.,grav);
                                objtext="ellipse";
                                break;
                    }
                    objs.push_back(os);
                    // Assign material constants
                    one_mc=new mat_const(convert_G(G_ph,C_G),rho_s,set_velocity);
                    mc.push_back(one_mc);
                }
            }
            nobjs=22*11;
            // Bottom levels: lighter solids
            for(int i=-22;i<22;i++) {
                for(int j=-6;j<0;j++) {
                    rho_s=0.83;
                    grav=convert_set_force(rho_f,rho_s,C_g);
                    int sx=nx/nx,sy=ny/ny;
                    switch(obj_type) {
                        case 7: os=new obj_ellipse(cx*nx+(i+0.5)*(1.25*cr*nx)*sx,cy*ny+(j+0.5)*2*(2.25*cr*ny)*sy,cr*fmin(nx,ny),1.,0.25,grav);
                                objtext="ellipse";
                                break;
                    }
                    objs.push_back(os);
                    // Assign material constants
                    one_mc=new mat_const(convert_G(G_ph,C_G),rho_s,set_velocity);
                    mc.push_back(one_mc);
                }
            }
            nobjs+=44*6;
        }

        // Print simulation parameters for solid objects
        printf("solid geometry type                     obj_type:      %s\n"
               "number of solid objects created         nobjs:         %d\n"
               "dimensionless solid density             rho_s          1.25 upper, 0.83 lower\n"
               "dimensionless solid shear modulus       G_dim:         %g\n"
               "length scale of solid object            cr:            %g\n"
               "==========================================================================\n",
               objtext.c_str(),nobjs,G_dim,cr);
    }

    // Create the solver
    lbrmt_2d fsi(rho_f,Re,tau,epsilon,nx,ny,0.,ratio*L,0.,L,bctype,nobjs,outdir);
    // Add solid objects
    for(int k=0;k<nobjs;k++) fsi.add_object(objs[k],mc[k],k);
    // Initialize
    fsi.initialize(rho_f,ux0,uy0,bctype,fx_fluid,fy_fluid);
    // Checkpoints every ncheckpoint frames, and with -r the resume from the newest one
    fsi.checkpoint_interval=ncheckpoint;
    fsi.checkpoint_keep=ncheckpoint_keep;
    if(resume) {
        int fr=fsi.latest_checkpoint(nout);
        if(fr<0) {
            fprintf(stderr,"No checkpoint ck_NNNN.bin in %s to resume from\n",outdir);
            return 1;
        }
        fsi.read_checkpoint(fr);
        printf("Resuming from checkpoint %d at step %d\n",fr,fsi.resume_step);
    }
    // Start measuring time
    printf("Start simulation:\n");
    struct timespec wall_begin,wall_end;
    clock_gettime(CLOCK_MONOTONIC,&wall_begin);                       // Begin wall time
    clock_t cpu_begin=clock();                                        // Begin CPU clock tick
    // Run simulaton
    fsi.solve(niters,nout,bctype,fx_fluid,fy_fluid);
    // Run simulaton with timing
    // fsi.solve_time(niters,nout,bctype,fx_fluid,fy_fluid);
    // Stop measuring time and calculate the elapsed time
    clock_gettime(CLOCK_MONOTONIC,&wall_end);                         // End wall time
    clock_t cpu_end=clock();                                          // End CPU clock tick
    long seconds=wall_end.tv_sec-wall_begin.tv_sec;
    long nanoseconds=wall_end.tv_nsec-wall_begin.tv_nsec;
    double wall_time=seconds+nanoseconds*1e-9;                        // Wall time
    double cpu_time=double(cpu_end-cpu_begin)/double(CLOCKS_PER_SEC); // CPU time
    // Number of threads that the parallel regions use
    int num_threads=omp_get_max_threads();
           
    printf("End simulation successfully!\n"
           "==========================================================================\n"
           "Number of threads: %d\n"
           "Wall time: %g\n"
           "CPU time: %g\n",
           num_threads,wall_time,cpu_time);

    // Free dynamically allocated objects
    for(int k=0;k<nobjs;k++) {
        delete objs[k];
        delete mc[k];
    }
    delete [] outdir;
}