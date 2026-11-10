/** Binary output frames and checkpoints, compressed with zlib; utils/lbrmt_frame.py reads them. */

#ifndef FRAME_IO_HH
#define FRAME_IO_HH

#include <vector>

/** One array of an output frame, ready to be written by write_frame(). */
struct frame_array {
    /** The name of the array, null-padded. */
    char name[8];
    /** The NumPy type of the values (e.g. "<f4"), null-padded. */
    char dtype[8];
    /** The number of values. */
    long count;
    /** The zlib stream of the values with their bytes shuffled. */
    std::vector<unsigned char> data;
};

/** Shuffle the bytes of an array and compress them into a frame_array. */
void pack_frame_array(frame_array &a,const char *name,const char *dtype,const void *values,long count,int item_size);

/** Write a frame file: the header, then the arrays in order. */
void write_frame(const char *filename,int fr,int nx,int ny,int nobjs,int nentries,double time,
    const std::vector<frame_array> &arrays);

/** Write a file of the container format with the given magic and header. */
void write_array_file(const char *filename,const char *magic,const int *header,double time,
    const std::vector<frame_array> &arrays);

/** Read a file of the container format: its header, time and arrays, still compressed. */
void read_array_file(const char *filename,const char *magic,int *header,double &time,
    std::vector<frame_array> &arrays);

/** Decompress an array and undo the byte shuffle into values. */
void unpack_frame_array(const frame_array &a,void *values,long count,int item_size);

#endif
