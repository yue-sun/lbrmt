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
        fputs("Syntax: ./sim_lbrmt_2d_solid [-m] [-r] <input_file>\n\n"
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
        // Default actuation periods: flapper 80000 steps, smooth rotor niters, seven-point rotor 50000
        bool driven=obj_type==4||obj_type==5||obj_type==6;
        if(driven) {
            if(drive_period!=drive_period) drive_period=obj_type==4?80000.:(obj_type==5?niters:50000.);
        } else if(drive_period==drive_period) {
            fprintf(stderr,"Error: drive_period is only used by driven solids (obj_type 4 flapper, 5 smooth rotor, "
                    "6 seven-point rotor), not obj_type %d\n",obj_type);
            exit(1);
        }
        // The flapper and the rotors are placed at (cx,cy), so only one fits
        if((obj_type==4||obj_type==5||obj_type==6)&&nobjs>1) {
            fprintf(stderr,"Error: obj_type %d places one solid at (cx,cy), so nobjs must be 1, not %d\n",obj_type,nobjs);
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
        // Place the objects on a sqnobjs x sqnobjs grid, stopping once nobjs have been created
        int sqnobjs=int(ceil(sqrt(nobjs)));
        for(int j=0;j<sqnobjs&&int(objs.size())<nobjs;j++) {
            for(int i=0;i<sqnobjs&&int(objs.size())<nobjs;i++) {
                switch(obj_type) {
                    case 0: os=new obj_circle(cx*nx+(i-sqnobjs/2)*2.5*cr*nx,cy*ny+(j-sqnobjs/2)*2.5*cr*ny,cr*nx,grav);
                            objtext="circle";
                            break;
                    case 1: os=new obj_square(cx*nx+(i-sqnobjs/2)*2.5*cr*nx,cy*ny+(j-sqnobjs/2)*2.5*cr*ny,cr*nx,grav);
                            objtext="square";
                            break;
                    case 4: os=new obj_flapper(cx*nx,cy*ny,0.1*cr*nx,cr*nx,0.06*cr*nx,0.6*cr*nx,0.,2.1,drive_period);
                            objtext="flapper";
                            break;
                    case 5: os=new obj_smooth_rotor(cx*nx,cy*ny,cr*nx,3.5*cr*nx,cr*nx,0.5*cr*nx,M_PI,M_PI,2*M_PI/drive_period);
                            objtext="smooth rotor";
                            break;
                    case 6: os=new obj_seven_point(cx*nx,cy*ny,70.,10.,0.,0.5*M_PI,2*M_PI/drive_period);
                            objtext="7-point rotor";
                            break;
                    case 7: os=new obj_ellipse(cx*nx+(i-sqnobjs/2)*2.5*cr*nx,cy*ny+(j-sqnobjs/2)*2.5*cr*ny,cr*nx,1.,1.5,grav);
                            objtext="ellipse";
                            break;
                    default: fprintf(stderr,"Error: obj_type %d is not supported by sim_fsi\n",obj_type);
                             exit(1);
                }
                objs.push_back(os);
                // Assign material constants
                one_mc=new mat_const(convert_G(G_ph,C_G),rho_s,set_velocity);
                mc.push_back(one_mc);
            }
        }

        // Print simulation parameters for solid objects
        printf("solid geometry type                     obj_type:      %s\n"
               "dimensionless solid density             rho_s          %g\n"
               "dimensionless solid shear modulus       G_dim:         %g\n"
               "x position of solid center              cx:            %g\n"
               "y position of solid center              cy:            %g\n"
               "length scale of solid object            cr:            %g\n"
               "==========================================================================\n",
               objtext.c_str(),rho_s,G_dim,cx,cy,cr);
        if(driven) printf("drive period in LB steps                drive_period:  %g\n"
                          "==========================================================================\n",
                          drive_period);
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
        delete mc[k];
        delete objs[k];
    }
    delete [] outdir;
}