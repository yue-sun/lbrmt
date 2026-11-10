#ifndef DRIVER_FLAGS_HH
#define DRIVER_FLAGS_HH
#include <cstring>

/** Read the driver's optional flags, -m and -r, which come before the input file.
 * \param[in] argc the number of command-line arguments.
 * \param[in] argv the command-line arguments.
 * \param[out] pass_mach whether -m was given.
 * \param[out] resume whether -r was given.
 * \return true if the command line holds each flag at most once and then one input file. */
inline bool parse_driver_flags(int argc,char **argv,bool &pass_mach,bool &resume) {
    pass_mach=false;
    resume=false;
    if(argc<2) return false;
    for(int a=1;a<argc-1;a++) {
        if(strcmp(argv[a],"-m")==0&&!pass_mach) pass_mach=true;
        else if(strcmp(argv[a],"-r")==0&&!resume) resume=true;
        else return false;
    }
    return argv[argc-1][0]!='-';
}

#endif
