// Compare two dumps written by regress_hook.hh, value by value.
//
// Usage: compare_dump [--max-layer N] [--ignore-layer-detF] a.bin b.bin
// Prints the number of values whose bits differ, the largest absolute difference per field, and
// a last line RESULT BITWISE-IDENTICAL, RESULT NUMERIC-DIFF or RESULT STRUCTURAL-MISMATCH (a
// different grid, time, ref_map count or object id, or an unreadable file). Exit status 0, 1
// or 2 respectively.
// Options:
//   --max-layer N        drop the ref_maps with layer index cc>N from both dumps before comparing;
//   --ignore-layer-detF  do not compare detF of ref_maps with cc>0.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <vector>

/** The names of the 16 per-node values in the dump. */
static const char *node_names[16]={"rho","ux","uy","f0","f1","f2","f3","f4","f5","f6","f7","f8",
    "Fx","Fy","ss","total_lambda"};
/** The names of the 5 per-ref_map values in the dump. */
static const char *entry_names[5]={"X","Y","phi","detF","lambda"};

/** Test whether a value is NaN without C++11's std::isnan.
 * \param[in] x the value to test.
 * \return true if x is NaN. */
static inline bool is_nan(double x) {
    return x!=x;
}

/** Report a structural mismatch and give its exit status.
 * \param[in] why what does not match.
 * \return the exit status 2. */
static int structural(const char *why) {
    printf("%s\nRESULT STRUCTURAL-MISMATCH\n",why);
    return 2;
}

/** Accumulates the comparison of one field over the whole dump. */
struct field_diff {
    /** The largest absolute difference. */
    double max_abs;
    /** The largest absolute value in the first dump. */
    double max_ref;
    /** Start with no difference recorded. */
    field_diff() : max_abs(0.), max_ref(0.) {}
    /** Compare one pair of values.
     * \param[in] a the value from the first dump.
     * \param[in] b the value from the second dump.
     * \param[in,out] bit_diffs the count of values whose bits differ.
     * \param[in,out] nans the count of NaN values. */
    void add(double a,double b,long &bit_diffs,long &nans) {
        if(memcmp(&a,&b,sizeof(double))!=0) bit_diffs++;
        if(is_nan(a)||is_nan(b)) nans++;
        double d=fabs(a-b);
        if(d>max_abs) max_abs=d;
        if(fabs(a)>max_ref) max_ref=fabs(a);
    }
};

/** One ref_map of a dump. */
struct dump_entry {
    /** The object ID and the layer index cc. */
    int iv[2];
    /** The values X, Y, phi, detF and lambda. */
    double dv[5];
};

/** Read the ref_maps of one node and keep those with cc<=max_layer.
 * \param[in] fp the dump, positioned at the node's first ref_map.
 * \param[in] count the number of ref_maps of the node.
 * \param[in] max_layer the largest layer index kept.
 * \param[out] kept the ref_maps kept, in dump order.
 * \return false if the dump is truncated, true otherwise. */
static bool read_entries(FILE *fp,int count,int max_layer,std::vector<dump_entry> &kept) {
    kept.clear();
    for(int q=0;q<count;q++) {
        dump_entry e;
        if(fread(e.iv,sizeof(int),2,fp)!=2||fread(e.dv,sizeof(double),5,fp)!=5) return false;
        if(e.iv[1]<=max_layer) kept.push_back(e);
    }
    return true;
}

/** Compare the two dumps named on the command line.
 * \param[in] argc the number of arguments.
 * \param[in] argv the options (see the top of this file) followed by the two dump paths.
 * \return 0 if bitwise identical, 1 if they differ only in values, 2 on a structural mismatch. */
int main(int argc,char **argv) {
    int max_layer=2147483647,arg=1;
    bool ignore_layer_detF=false;
    while(arg<argc&&strncmp(argv[arg],"--",2)==0) {
        if(strcmp(argv[arg],"--max-layer")==0&&arg+1<argc) {max_layer=atoi(argv[arg+1]);arg+=2;}
        else if(strcmp(argv[arg],"--ignore-layer-detF")==0) {ignore_layer_detF=true;arg++;}
        else break;
    }
    if(argc-arg!=2) {
        fprintf(stderr,"usage: compare_dump [--max-layer N] [--ignore-layer-detF] a.bin b.bin\n");
        return 2;
    }
    FILE *a=fopen(argv[arg],"rb"),*b=fopen(argv[arg+1],"rb");
    if(a==NULL||b==NULL) return structural("cannot open the inputs");
    int ha[3],hb[3];
    double ta,tb;
    if(fread(ha,sizeof(int),3,a)!=3||fread(hb,sizeof(int),3,b)!=3||
       fread(&ta,sizeof(double),1,a)!=1||fread(&tb,sizeof(double),1,b)!=1)
        return structural("truncated header");
    if(memcmp(ha,hb,sizeof ha)!=0||ta!=tb) return structural("header (grid, nobjs or time) mismatch");
    int n=ha[0]*ha[1];
    field_diff node_diff[16],entry_diff[5];
    long bit_diffs=0,cc_mismatch=0,count_mismatch=0,id_mismatch=0,entries=0,nans=0;
    std::vector<dump_entry> ea,eb;
    for(int k=0;k<n;k++) {
        double va[16],vb[16];
        if(fread(va,sizeof(double),16,a)!=16||fread(vb,sizeof(double),16,b)!=16)
            return structural("truncated node data");
        for(int p=0;p<16;p++) node_diff[p].add(va[p],vb[p],bit_diffs,nans);
        int ca,cb;
        if(fread(&ca,sizeof(int),1,a)!=1||fread(&cb,sizeof(int),1,b)!=1)
            return structural("truncated ref_map count");
        if(!read_entries(a,ca,max_layer,ea)||!read_entries(b,cb,max_layer,eb))
            return structural("truncated ref_map data");
        if(ea.size()!=eb.size()) count_mismatch++;
        int c=ea.size()<eb.size()?ea.size():eb.size();
        for(int q=0;q<c;q++) {
            entries++;
            if(ea[q].iv[0]!=eb[q].iv[0]) {id_mismatch++;continue;}
            if(ea[q].iv[1]!=eb[q].iv[1]) cc_mismatch++;
            for(int p=0;p<5;p++) {
                // detF is index 3; skip it for extrapolated entries when asked
                if(p==3&&ignore_layer_detF&&(ea[q].iv[1]>0||eb[q].iv[1]>0)) continue;
                entry_diff[p].add(ea[q].dv[p],eb[q].dv[p],bit_diffs,nans);
            }
        }
    }
    bool trailing=fgetc(a)!=EOF||fgetc(b)!=EOF;
    fclose(a);fclose(b);
    printf("nodes %d entries %ld | bit-diff values %ld | count-mismatch nodes %ld | id-mismatch %ld"
           " | cc-mismatch %ld | NaN %ld\n",n,entries,bit_diffs,count_mismatch,id_mismatch,cc_mismatch,nans);
    for(int p=0;p<16;p++) if(node_diff[p].max_abs>0)
        printf("  node %-13s max|diff| %.3e (max|a| %.3e)\n",node_names[p],node_diff[p].max_abs,node_diff[p].max_ref);
    for(int p=0;p<5;p++) if(entry_diff[p].max_abs>0)
        printf("  rmap %-13s max|diff| %.3e (max|a| %.3e)\n",entry_names[p],entry_diff[p].max_abs,entry_diff[p].max_ref);
    if(trailing) return structural("trailing data after the last node");
    if(count_mismatch>0||id_mismatch>0) return structural("ref_map lists differ in count or object id");
    if(bit_diffs==0&&cc_mismatch==0) {printf("RESULT BITWISE-IDENTICAL\n");return 0;}
    printf("RESULT NUMERIC-DIFF\n");
    return 1;
}
