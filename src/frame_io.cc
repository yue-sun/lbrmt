/** Binary output frames, compressed with zlib; utils/lbrmt_frame.py reads them. */

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <zlib.h>

#include "frame_io.hh"
#include "file.hh"

// The format stores 32-bit ints and floats, and 64-bit counts written as longs
typedef char frame_int_is_4_bytes[sizeof(int)==4?1:-1];
typedef char frame_float_is_4_bytes[sizeof(float)==4?1:-1];
typedef char frame_long_is_8_bytes[sizeof(long)==8?1:-1];

/** Copy a string of at most 8 characters into an 8-character field, padded with nulls.
 * \param[out] field the field.
 * \param[in] s the string. */
static void copy_padded(char *field,const char *s) {
    size_t l=strlen(s);
    memset(field,0,8);
    memcpy(field,s,l<8?l:8);
}

/** Shuffle the bytes of an array and compress them into a frame_array.
 * \param[out] a the array to fill.
 * \param[in] name the name of the array, at most 8 characters.
 * \param[in] dtype the NumPy type of the values, e.g. "<f4", at most 8 characters.
 * \param[in] values the values.
 * \param[in] count the number of values.
 * \param[in] item_size the size of one value in bytes. */
void pack_frame_array(frame_array &a,const char *name,const char *dtype,const void *values,long count,int item_size) {
    copy_padded(a.name,name);
    copy_padded(a.dtype,dtype);
    a.count=count;

    // Shuffle the bytes
    size_t n=(size_t)count*item_size;
    std::vector<unsigned char> shuffled(n+1);
    const unsigned char *in=static_cast<const unsigned char*>(values);
    for(long e=0;e<count;e++) {
        for(int b=0;b<item_size;b++) shuffled[(size_t)b*count+e]=in[(size_t)e*item_size+b];
    }

    // Compress them
    uLongf len=compressBound(n);
    a.data.resize(len);
    int status=compress2(&a.data[0],&len,&shuffled[0],n,1);
    if(status!=Z_OK) {
#pragma omp critical(lbrmt_abort)
        {
            fprintf(stderr,"Error: zlib could not compress the output array %s (status %d)\n",name,status);
            exit(1);
        }
    }
    a.data.resize(len);
}

/** Write a frame file: the header, then the arrays in order.
 * \param[in] filename the file to write.
 * \param[in] fr the frame number.
 * \param[in] (nx,ny) the grid size.
 * \param[in] nobjs the number of objects.
 * \param[in] nentries the number of ref_map entries in the frame.
 * \param[in] time the solver's time.
 * \param[in] arrays the arrays, from pack_frame_array(). */
void write_frame(const char *filename,int fr,int nx,int ny,int nobjs,int nentries,double time,
    const std::vector<frame_array> &arrays) {
    FILE *fp=safe_fopen(filename,"wb");
    const char magic[8]={'L','B','R','M','T','F','R','M'};
    int header[8]={1,1,fr,nx,ny,nobjs,nentries,(int)arrays.size()};
    fwrite(magic,1,8,fp);
    fwrite(header,sizeof(int),8,fp);
    fwrite(&time,sizeof(double),1,fp);
    for(size_t q=0;q<arrays.size();q++) {
        const frame_array &a=arrays[q];
        long sizes[2]={a.count,(long)a.data.size()};
        fwrite(a.name,1,8,fp);
        fwrite(a.dtype,1,8,fp);
        fwrite(sizes,sizeof(long),2,fp);
        fwrite(&a.data[0],1,a.data.size(),fp);
    }
    if(ferror(fp)||fclose(fp)!=0) {
        fprintf(stderr,"Error writing the output frame \"%s\"\n",filename);
        exit(1);
    }
}
