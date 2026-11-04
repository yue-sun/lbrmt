// Compare two dumps written by regress_hook.hh, value by value.
//
// Usage: compare_dump a.bin b.bin
// Prints the number of values whose bits differ, the largest absolute difference per field, and
// a last line RESULT BITWISE-IDENTICAL, RESULT NUMERIC-DIFF or RESULT STRUCTURAL-MISMATCH (a
// different grid, time, ref_map count or object id, or an unreadable file). Exit status 0, 1
// or 2 respectively.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>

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

/** Compare the two dumps named on the command line.
 * \param[in] argc the number of arguments.
 * \param[in] argv the arguments: the two dump paths.
 * \return 0 if bitwise identical, 1 if they differ only in values, 2 on a structural mismatch. */
int main(int argc,char **argv) {
    if(argc!=3) {fprintf(stderr,"usage: compare_dump a.bin b.bin\n");return 2;}
    FILE *a=fopen(argv[1],"rb"),*b=fopen(argv[2],"rb");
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
    for(int k=0;k<n;k++) {
        double va[16],vb[16];
        if(fread(va,sizeof(double),16,a)!=16||fread(vb,sizeof(double),16,b)!=16)
            return structural("truncated node data");
        for(int p=0;p<16;p++) node_diff[p].add(va[p],vb[p],bit_diffs,nans);
        int ca,cb;
        if(fread(&ca,sizeof(int),1,a)!=1||fread(&cb,sizeof(int),1,b)!=1)
            return structural("truncated ref_map count");
        if(ca!=cb) count_mismatch++;
        int c=ca<cb?ca:cb;
        for(int q=0;q<ca||q<cb;q++) {
            int ia[2]={-9,-9},ib[2]={-9,-9};
            double da[5],db[5];
            if(q<ca&&(fread(ia,sizeof(int),2,a)!=2||fread(da,sizeof(double),5,a)!=5))
                return structural("truncated ref_map data");
            if(q<cb&&(fread(ib,sizeof(int),2,b)!=2||fread(db,sizeof(double),5,b)!=5))
                return structural("truncated ref_map data");
            if(q>=c) continue;
            entries++;
            if(ia[0]!=ib[0]) {id_mismatch++;continue;}
            if(ia[1]!=ib[1]) cc_mismatch++;
            for(int p=0;p<5;p++) entry_diff[p].add(da[p],db[p],bit_diffs,nans);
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
