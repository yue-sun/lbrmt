/** This C++ code is adapted from Chris Rycroft VDropImpact sample code to
 * parse simulation config file into the solver.
 * https://github.com/chr1shr/vdropimpact/blob/master/fileinfo.cc
 * https://github.com/chr1shr/vdropimpact/blob/master/fileinfo.hh */

#include <climits>

#include "convert_cfg.hh"
#include "file.hh"

/** Load .cfg file and convert input texts into simulation parameters.
 * \param[in] infile input .cfg file.
 * \param[in,out] outdir output directory name.
 * \param[in,out] niters number of total simulation iterations.
 * \param[in,out] nout number of output frames after the initial one.
 * \param[in,out] nx number of grid points in x direction.
 * \param[in,out] ny number of grid points in y direction.
 * \param[in,out] epsilon blur zone half-width.
 * \param[in,out] bctype fluid boundary conditions (0, 3, 4, 7 or 8).
 * \param[in,out] rho_f dimensionless fluid density.
 * \param[in,out] Re Reynolds number.
 * \param[in,out] tau LB relaxation time.
 * \param[in,out] nu_ph physical fluid kinematic viscosity.
 * \param[in,out] ux0 initial fluid velocity in x direction.
 * \param[in,out] uy0 initial fluid velocity in y direction.
 * \param[in,out] fx_fluid_ph physical fluid force density in x direction (used by bctype 0 only).
 * \param[in,out] Cx length scale.
 * \param[in,out] nobjs number of solid objects.
 * \param[in,out] ncheckpoint frames between checkpoints (optional, 0: none).
 * \param[in,out] ncheckpoint_keep number of checkpoints kept (optional, default 2; 0: all). */
void convert_cfg(const char* infile,char* &outdir,
    int &niters,int &nout,int &nx,int &ny,double &epsilon,int &bctype,
    double &rho_f,double &Re,double &tau,double &nu_ph,
    double &ux0,double &uy0,double &fx_fluid_ph,
    double &Cx,int &nobjs,int &ncheckpoint,int &ncheckpoint_keep) {
    // Check that the input filename ends in '.cfg'
    int l=strlen(infile),ln=1;
    if(l<4) fatal_error("Filename is too short",1);
    const char* ip=infile+l-4;
    if(*ip!='.'||ip[1]!='c'||ip[2]!='f'||ip[3]!='g')
        fatal_error("Filename must end in '.cfg'",1);

    // Assemble output filename by replacing '.cfg' with '.out'
    outdir=new char[l+1];
    memcpy(outdir,infile,l-3);
    char *fp=outdir+l-3;
    *fp='o';fp[1]='u';fp[2]='t';fp[3]=0;

    // Mark every parameter as not set
    niters=nout=nx=ny=bctype=nobjs=-1;
    ncheckpoint=0;ncheckpoint_keep=2;
    epsilon=rho_f=Re=tau=nu_ph=ux0=uy0=fx_fluid_ph=Cx=std::numeric_limits<double>::quiet_NaN();

    // Open the input file and read
    FILE *f=safe_fopen(infile,"r");
    char *buf=new char[cfg_buf_size],*bp;
    while(!feof(f)) {
        if(fgets(buf,cfg_buf_size,f)==NULL) break;

        // Locate comments and remove by replacing comment character
        // with a null character
        bp=buf;
        while((*bp)!=0) {
            if(*bp=='#') {*bp=0;break;}
            bp++;
        }

        // Separate entries in the file by tabs, spaces and line endings; if no entries are
        // available then skip this line
        bp=strtok(buf,cfg_delimiters);
        if(bp==NULL) {ln++;continue;}

        // Look for a known keyword, and read in any extra values
        if(se(bp,"niters")) niters=final_int(ln);
        else if(se(bp,"nout")) nout=final_int(ln);
        else if(se(bp,"nx")) {
            nx=final_int(ln);
            if(nx<=0) fatal_error("Grid dimensions nx must be positive",1);
        } else if(se(bp,"ny")) {
            ny=final_int(ln);
            if(ny<=0) fatal_error("Grid dimensions ny must be positive",1);
        } else if(se(bp,"epsilon")) epsilon=final_double(ln);
        else if(se(bp,"bctype")) bctype=final_int(ln);
        else if(se(bp,"rho_f")) rho_f=final_double(ln);
        else if(se(bp,"Re")) Re=final_double(ln);
        else if(se(bp,"tau")) tau=final_double(ln);
        else if(se(bp,"nu_ph")) nu_ph=final_double(ln);
        else if(se(bp,"ux0")) ux0=final_double(ln);
        else if(se(bp,"uy0")) uy0=final_double(ln);
        else if(se(bp,"fx_fluid_ph")) fx_fluid_ph=final_double(ln);
        else if(se(bp,"Cx")) Cx=final_double(ln);
        else if(se(bp,"nobjs")) nobjs=final_int(ln);
        else if(se(bp,"ncheckpoint")) ncheckpoint=final_int(ln);
        else if(se(bp,"ncheckpoint_keep")) ncheckpoint_keep=final_int(ln);
        ln++;
    }
    delete [] buf;
    fclose(f);

    // Check that all parameters have been specified
    check_invalid(niters,"niters");
    check_invalid(nout,"nout");
    if(ncheckpoint<0) fatal_error("ncheckpoint must not be negative",1);
    if(ncheckpoint_keep<0) fatal_error("ncheckpoint_keep must not be negative",1);
    if(nx==-1) fatal_error("Grid dimensions nx not set",1);
    if(ny==-1) fatal_error("Grid dimensions ny not set",1);
    check_invalid(epsilon,"epsilon");
    check_invalid(bctype,"bctype");
    check_invalid(rho_f,"rho_f");
    check_invalid(Re,"Re");
    check_invalid(tau,"tau");
    check_invalid(nu_ph,"nu_ph");
    check_set(ux0,"ux0");
    check_set(uy0,"uy0");
    check_set(fx_fluid_ph,"fx_fluid_ph");
    check_invalid(Cx,"Cx");
    check_invalid(nobjs,"nobjs");
    // Only these boundary conditions are supported, see lbrmt_2d::bc(); bctype 2 is not
    if(bctype!=0&&bctype!=3&&bctype!=4&&bctype!=7&&bctype!=8) {
        fprintf(stderr,"Value of bctype %d is not supported: use 0, 3, 4, 7 or 8\n",bctype);
        exit(1);
    }
    // The Taylor–Green vortex scales its velocity by ny/40
    if(bctype==8&&ny<40) {
        fprintf(stderr,"bctype 8 (Taylor–Green vortex) needs ny of at least 40, not %d\n",ny);
        exit(1);
    }
    // The solver writes nout+1 frames, frame f at step f*niters/nout
    if(nout<1) fatal_error("nout must be at least 1",1);
    if(niters<nout) fatal_error("niters must be at least nout",1);
}

/** Load .cfg file and convert input texts into simulation parameters
 * for solid objects.
 * \param[in] infile input .cfg file.
 * \param[in,out] obj_type solid object type.
 * \param[in,out] rho_s dimensionless solid density.
 * \param[in,out] G_dim dimensionless solid shear modulus.
 * \param[in,out] cx dimensionless center of solid object in x direction.
 * \param[in,out] cy dimensionless center of solid object in y direction.
 * \param[in,out] cr dimensionless size of solid object.
 * \param[in,out] drive_period the actuation period in LB steps of a driven solid (NaN if absent). */
void convert_solid_cfg(const char* infile,int &obj_type,double &rho_s,
    double &G_dim,double &cx,double &cy,double &cr,double &drive_period) {
    // Check that the input filename ends in '.cfg'
    int l=strlen(infile),ln=1;
    if(l<4) fatal_error("Filename is too short",1);
    const char* ip=infile+l-4;
    if(*ip!='.'||ip[1]!='c'||ip[2]!='f'||ip[3]!='g')
        fatal_error("Filename must end in '.cfg'",1);
    
    // Mark every parameter as not set
    obj_type=-1;
    rho_s=G_dim=cx=cy=cr=drive_period=std::numeric_limits<double>::quiet_NaN();

    // Open the input file and read
    FILE *f=safe_fopen(infile,"r");
    char *buf=new char[cfg_buf_size],*bp;
    while(!feof(f)) {
        if(fgets(buf,cfg_buf_size,f)==NULL) break;

        // Locate comments and remove by replacing comment character
        // with a null character
        bp=buf;
        while((*bp)!=0) {
            if(*bp=='#') {*bp=0;break;}
            bp++;
        }

        // Separate entries in the file by tabs, spaces and line endings; if no entries are
        // available then skip this line
        bp=strtok(buf,cfg_delimiters);
        if(bp==NULL) {ln++;continue;}

        // Look for a known keyword, and read in any extra values
        if(se(bp,"obj_type")) obj_type=final_int(ln);
        else if(se(bp,"rho_s")) rho_s=final_double(ln);
        else if(se(bp,"G_dim")) G_dim=final_double(ln);
        else if(se(bp,"cx")) cx=final_double(ln);
        else if(se(bp,"cy")) cy=final_double(ln);
        else if(se(bp,"cr")) cr=final_double(ln);
        else if(se(bp,"drive_period")) {
            drive_period=final_double(ln);
            if(!(drive_period>0)) fatal_error("drive_period must be positive",1);
        }
        ln++;
    }
    delete [] buf;
    fclose(f);

    // Check that all parameters have been specified
    check_invalid(obj_type,"obj_type");
    check_invalid(rho_s,"rho_s");
    check_invalid(G_dim,"G_dim");
    check_invalid(cx,"cx");
    check_invalid(cy,"cy");
    check_invalid(cr,"cr");
}

/** Find the next token in a string and interpret it as a double precision 
 * floating point number. If none is availble or it is not finite, it gives an error message.
 * \param[in] ln the current line number. */
inline double next_double(int ln) {
    char *tok=next_token(ln),*end;
    double temp=strtod(tok,&end);
    if(*end!=0||!(temp-temp==0.)) {
        fprintf(stderr,"Invalid number \"%s\" at input line %d\n",tok,ln);
        exit(1);
    }
    return temp;
}

/** Find the next token in a string, interpret it as a double precision 
 * floating point number, and checks that there are no subsequent values.
 * \param[in] ln the current line number. */
inline double final_double(int ln) {
    double temp=next_double(ln);
    check_no_more(ln);
    return temp;
}

/** Find the next token in a string, interpret it as an integer, and check
 * that there are no subsequent values.
 * \param[in] ln the current line number. */
inline int final_int(int ln) {
    // Read as a double, so that e.g. 1e5 is accepted
    double temp=next_double(ln);
    if(temp!=floor(temp)||fabs(temp)>INT_MAX) {
        fprintf(stderr,"Value at input line %d is not an integer\n",ln);
        exit(1);
    }
    check_no_more(ln);
    return int(temp);
}

/** Test to see if two strings are equal.
 * \param[in] p1 a pointer to the first string.
 * \param[in] p2 a pointer to the second string.
 * \return True if they are equal, false otherwise. */
inline bool se(const char *p1,const char *p2) {
    return strcmp(p1,p2)==0;
}

/** Find the next token in a string, and if none is availble, raise error.
 * \param[in] ln the current line number. */
char* next_token(int ln) {
    char *temp=strtok(NULL,cfg_delimiters);
    if(temp==NULL) {
        fprintf(stderr,"Not enough arguments at input line %d\n",ln);
        exit(1);
    }
    return temp;
}

/** Check that there are no subsequent values.
 * \param[in] ln the current line number. */
void check_no_more(int ln) {
    if(strtok(NULL,cfg_delimiters)!=NULL) {
        fprintf(stderr,"Too many arguments at input line %d\n",ln);
        exit(1);
    }
}

/** Check that a parameter has been set and is not negative.
 * \param[in] val the value to check (-1 or NaN when not set).
 * \param[in] p the name of the value. */
void check_invalid(double val,const char *p) {
    if(!(val>=0)) {
        fprintf(stderr,"Value of %s either invalid or not set\n",p);
        exit(1);
    }
}

/** Check that a parameter that may be negative has been set.
 * \param[in] val the value to check (NaN when not set).
 * \param[in] p the name of the value. */
void check_set(double val,const char *p) {
    if(val!=val) {
        fprintf(stderr,"Value of %s not set\n",p);
        exit(1);
    }
}

/** Generate a random double between two doubles.
 * \param[in] a,b two doubles.
 * \param[out] rand the random double between a and b. */
double rand_ab(double a,double b) {
    double random=((double) rand())/(double) RAND_MAX;
    double diff=b-a;
    double rand=a+random*diff;
    return rand;
}