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

/** Write a file of the container format: the magic, the header, the time and the arrays.
 * \param[in] filename the file to write.
 * \param[in] magic the 8 characters that identify the file type.
 * \param[in] header the first seven header values.
 * \param[in] time the solver's time.
 * \param[in] arrays the arrays, from pack_frame_array(). */
void write_array_file(const char *filename,const char *magic,const int *header,double time,
    const std::vector<frame_array> &arrays) {
    FILE *fp=safe_fopen(filename,"wb");
    int head[8];
    for(int q=0;q<7;q++) head[q]=header[q];
    head[7]=(int)arrays.size();
    fwrite(magic,1,8,fp);
    fwrite(head,sizeof(int),8,fp);
    fwrite(&time,sizeof(double),1,fp);
    for(size_t q=0;q<arrays.size();q++) {
        const frame_array &a=arrays[q];
        long sizes[2]={a.count,(long)a.data.size()};
        fwrite(a.name,1,8,fp);
        fwrite(a.dtype,1,8,fp);
        fwrite(sizes,sizeof(long),2,fp);
        if(!a.data.empty()) fwrite(&a.data[0],1,a.data.size(),fp);
    }
    if(ferror(fp)||fclose(fp)!=0) {
        fprintf(stderr,"Error writing \"%s\"\n",filename);
        exit(1);
    }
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
    const char magic[8]={'L','B','R','M','T','F','R','M'};
    int header[7]={1,1,fr,nx,ny,nobjs,nentries};
    write_array_file(filename,magic,header,time,arrays);
}

/** Read a file of the container format written by write_array_file().
 * \param[in] filename the file to read.
 * \param[in] magic the 8 characters the file must start with.
 * \param[out] header the eight header values.
 * \param[out] time the solver's time.
 * \param[out] arrays the arrays, still compressed. */
void read_array_file(const char *filename,const char *magic,int *header,double &time,
    std::vector<frame_array> &arrays) {
    FILE *fp=safe_fopen(filename,"rb");
    char m[8];
    safe_fread(m,1,8,fp,"file magic");
    if(memcmp(m,magic,8)!=0) {
        fprintf(stderr,"Error: \"%s\" is not a %.8s file\n",filename,magic);
        exit(1);
    }
    safe_fread(header,sizeof(int),8,fp,"file header");
    safe_fread(&time,sizeof(double),1,fp,"time");
    if(header[7]<0) {
        fprintf(stderr,"Error: \"%s\" holds %d arrays\n",filename,header[7]);
        exit(1);
    }
    arrays.resize(header[7]);
    for(size_t q=0;q<arrays.size();q++) {
        frame_array &a=arrays[q];
        long sizes[2];
        safe_fread(a.name,1,8,fp,"array name");
        safe_fread(a.dtype,1,8,fp,"array type");
        safe_fread(sizes,sizeof(long),2,fp,"array sizes");
        a.count=sizes[0];
        a.data.resize(sizes[1]);
        if(sizes[1]>0) safe_fread(&a.data[0],1,sizes[1],fp,"array data");
    }
    fclose(fp);
}

/** Decompress an array and undo the byte shuffle of pack_frame_array().
 * \param[in] a the array.
 * \param[out] values the decoded values.
 * \param[in] count the number of values expected.
 * \param[in] item_size the size of one value in bytes. */
void unpack_frame_array(const frame_array &a,void *values,long count,int item_size) {
    if(a.count!=count) {
        fprintf(stderr,"Error: the array %.8s holds %ld values, %ld expected\n",a.name,a.count,count);
        exit(1);
    }
    if(count==0) return;
    size_t n=(size_t)count*item_size;
    std::vector<unsigned char> shuffled(n);
    uLongf len=n;
    int status=uncompress(&shuffled[0],&len,&a.data[0],a.data.size());
    if(status!=Z_OK||len!=n) {
        fprintf(stderr,"Error: zlib could not decompress the array %.8s (status %d)\n",a.name,status);
        exit(1);
    }
    unsigned char *out=static_cast<unsigned char*>(values);
    for(long e=0;e<count;e++) {
        for(int b=0;b<item_size;b++) out[(size_t)e*item_size+b]=shuffled[(size_t)b*count+e];
    }
}
