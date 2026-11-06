/* Exact PQS hashing and interval mapping; no NumPy C-API dependency.
 * BLAKE2b follows RFC 7693, with digest_size=8 (not a truncated 64-byte
 * digest): https://datatracker.ietf.org/doc/html/rfc7693.
 * Keep seeds, UTF-8 scope encoding, molecule identity and pool split intact. */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include "_input.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static const uint64_t iv[8]={
    UINT64_C(0x6a09e667f3bcc908),UINT64_C(0xbb67ae8584caa73b),
    UINT64_C(0x3c6ef372fe94f82b),UINT64_C(0xa54ff53a5f1d36f1),
    UINT64_C(0x510e527fade682d1),UINT64_C(0x9b05688c2b3e6c1f),
    UINT64_C(0x1f83d9abfb41bd6b),UINT64_C(0x5be0cd19137e2179)};
static const uint8_t schedule[10][16]={
    {0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15},
    {14,10,4,8,9,15,13,6,1,12,0,2,11,7,5,3},
    {11,8,12,0,5,2,15,13,10,14,3,6,7,1,9,4},
    {7,9,3,1,13,12,11,14,2,6,5,10,4,0,15,8},
    {9,0,5,7,2,4,10,15,14,1,11,12,6,8,3,13},
    {2,12,6,10,0,11,8,3,4,13,7,5,15,14,1,9},
    {12,5,1,15,14,13,4,10,0,7,6,3,9,2,8,11},
    {13,11,7,14,12,1,3,9,5,0,15,4,8,6,2,10},
    {6,15,14,9,11,3,0,8,12,2,13,7,1,4,10,5},
    {10,2,8,4,7,6,1,5,15,11,9,14,3,12,13,0}};

static uint64_t rotate(uint64_t x,int n) { return (x>>n)|(x<<(64-n)); }
static uint64_t little64(const uint8_t *p)
{
    uint64_t x=0;
    for(int i=0;i<8;++i) x|=(uint64_t)p[i]<<(8*i);
    return x;
}

#define MIX(a,b,c,d,x,y) do { \
    v[a]+=v[b]+(x);v[d]=rotate(v[d]^v[a],32); \
    v[c]+=v[d];v[b]=rotate(v[b]^v[c],24); \
    v[a]+=v[b]+(y);v[d]=rotate(v[d]^v[a],16); \
    v[c]+=v[d];v[b]=rotate(v[b]^v[c],63); \
} while(0)

static void compress(uint64_t *h,const uint8_t *bytes,uint64_t consumed,int final)
{
    uint64_t v[16],m[16];
    for(int i=0;i<8;++i) {v[i]=h[i];v[i+8]=iv[i];}
    for(int i=0;i<16;++i) m[i]=little64(bytes+8*i);
    v[12]^=consumed;
    if(final) v[14]=~v[14];
    for(int r=0;r<12;++r) {
        const uint8_t *s=schedule[r%10];
        MIX(0,4,8,12,m[s[0]],m[s[1]]);MIX(1,5,9,13,m[s[2]],m[s[3]]);
        MIX(2,6,10,14,m[s[4]],m[s[5]]);MIX(3,7,11,15,m[s[6]],m[s[7]]);
        MIX(0,5,10,15,m[s[8]],m[s[9]]);MIX(1,6,11,12,m[s[10]],m[s[11]]);
        MIX(2,7,8,13,m[s[12]],m[s[13]]);MIX(3,4,9,14,m[s[14]],m[s[15]]);
    }
    for(int i=0;i<8;++i) h[i]^=v[i]^v[i+8];
}

static uint64_t digest(const uint8_t *prefix,size_t np,const uint8_t *value,size_t nv)
{
    uint64_t h[8];memcpy(h,iv,sizeof(h));h[0]^=UINT64_C(0x01010008);
    size_t total=np+nv,done=0;
    do {
        uint8_t bytes[128]={0};
        size_t size=total-done<128?total-done:128;
        size_t first=done<np?(np-done<size?np-done:size):0;
        if(first) memcpy(bytes,prefix+done,first);
        if(size>first) memcpy(bytes+first,value+(done+first-np),size-first);
        done+=size;
        compress(h,bytes,done,done==total);
    } while(done<total);
    return h[0];
}

static int64_t hash_strings(const uint8_t *bytes,const int64_t *offsets,const uint8_t *keep,
    int64_t n,const uint8_t *prefix,int64_t np,uint64_t *out)
{
    for(int64_t i=0;i<n;++i) {
        if(!keep[i]) {out[i]=0;continue;}
        int64_t length=offsets[i+1]-offsets[i];
        if(length==0) return i+1;
        const uint8_t *s=bytes+offsets[i];
        if((length==1 && (*s=='.'||*s=='*')) ||
           (length==3 && memcmp(s,"nan",3)==0)) return i+1;
        out[i]=digest(prefix,(size_t)np,s,(size_t)length);
    }
    return 0;
}

typedef struct {
    int64_t low,high,start,end,offset,length;
    int32_t orientation,sign,group,node;
} Segment;

static int map_points(const int32_t *codes,const int64_t *positions,const uint8_t *keep,
    int64_t n,int64_t dictionaries,const int64_t *ranges,const Segment *segments,int32_t *groups,
    int32_t *nodes,double *points)
{
    for(int64_t i=0;i<n;++i) {
        groups[i]=-1;nodes[i]=-1;points[i]=0.;
        if(!keep[i] || codes[i]<0) continue;
        if(codes[i]>=dictionaries) return -1;
        int64_t lo=ranges[2*codes[i]],end=ranges[2*codes[i]+1],hi=end;
        int64_t position=positions[i];
        while(lo<hi) {
            int64_t mid=lo+(hi-lo)/2;
            if(segments[mid].high<position) lo=mid+1;else hi=mid;
        }
        if(lo==end || position<=segments[lo].low) continue;
        const Segment *s=segments+lo;
        groups[i]=s->group;
        if(s->group<0) continue;
        nodes[i]=s->node;
        double point=(double)position-.5;
        double local=(double)s->offset+(s->orientation>0?point-s->start:s->end-point);
        points[i]=s->sign>0?local:s->length-local;
    }
    return 0;
}

static void partition_ids(const uint64_t *values,int64_t n,int bits,uint64_t *out,int64_t *offsets)
{
    int buckets=1<<bits;
    int64_t counts[256]={0},next[256];
    for(int64_t i=0;i<n;++i) ++counts[values[i]>>(64-bits)];
    offsets[0]=0;
    for(int b=0;b<buckets;++b) {offsets[b+1]=offsets[b]+counts[b];next[b]=offsets[b];}
    for(int64_t i=0;i<n;++i) out[next[values[i]>>(64-bits)]++]=values[i];
}

static int radix_count(uint64_t *values,int64_t n,uint64_t *summary)
{
    uint64_t *scratch=malloc((n?n:1)*sizeof(uint64_t));
    if(!scratch) return -1;
    uint64_t *a=values,*b=scratch;
    for(int shift=0;shift<64;shift+=8) {
        int64_t counts[256]={0},next[256];
        for(int64_t i=0;i<n;++i) ++counts[(a[i]>>shift)&255];
        next[0]=0;for(int k=1;k<256;++k) next[k]=next[k-1]+counts[k-1];
        for(int64_t i=0;i<n;++i) b[next[(a[i]>>shift)&255]++]=a[i];
        uint64_t *tmp=a;a=b;b=tmp;
    }
    free(scratch);
    memset(summary,0,7*sizeof(uint64_t));
    summary[1]=UINT64_MAX;
    for(int64_t i=0;i<n;) {
        int64_t j=i+1;while(j<n && values[j]==values[i]) ++j;
        uint64_t count=(uint64_t)(j-i);
        ++summary[0];if(count<summary[1]) summary[1]=count;
        if(count>summary[2]) summary[2]=count;
        ++summary[3+(values[i]&3)];i=j;
    }
    return 0;
}

static int input_buffer(PyObject *object, Py_buffer *view, const char *formats,
                        Py_ssize_t itemsize, Py_ssize_t size, int writable)
{
    int flags = PyBUF_FORMAT | PyBUF_C_CONTIGUOUS;
    if (writable) flags |= PyBUF_WRITABLE;
    if (PyObject_GetBuffer(object, view, flags) < 0) return -1;
    if (view->ndim != 1 || view->itemsize != itemsize ||
        !view->format || strlen(view->format) != 1 ||
        !strchr(formats, view->format[0]) ||
        (uintptr_t)view->buf % itemsize != 0 ||
        (size >= 0 && view->len / itemsize != size)) {
        PyErr_SetString(PyExc_ValueError,
            "Inversion input requires aligned 1D native buffers of matching type and length.");
        return -1;
    }
    return 0;
}

static void release_inputs(Py_buffer *buffers, int n)
{
    for (int i = 0; i < n; ++i)
        if (buffers[i].obj) PyBuffer_Release(&buffers[i]);
}

PyObject *inversion_hash_strings(PyObject *self, PyObject *args)
{
    PyObject *objects[5];
    Py_buffer buffers[5] = {{0}};
    if (!PyArg_ParseTuple(args, "OOOOO", &objects[0], &objects[1], &objects[2],
                          &objects[3], &objects[4])) return NULL;
    if (input_buffer(objects[0], &buffers[0], "B", 1, -1, 0) < 0 ||
        input_buffer(objects[2], &buffers[2], "B", 1, -1, 0) < 0) goto error;
    Py_ssize_t n = buffers[2].len;
    if (n == PY_SSIZE_T_MAX) {
        PyErr_SetString(PyExc_ValueError, "Inversion input string count is too large.");
        goto error;
    }
    if (input_buffer(objects[1], &buffers[1], "lq", 8, n + 1, 0) < 0 ||
        input_buffer(objects[3], &buffers[3], "B", 1, -1, 0) < 0 ||
        input_buffer(objects[4], &buffers[4], "LQ", 8, n, 1) < 0) goto error;
    const int64_t *offsets = buffers[1].buf;
    for (Py_ssize_t i = 0; i <= n; ++i) {
        if (offsets[i] < 0 || offsets[i] > buffers[0].len ||
            (i && offsets[i] < offsets[i - 1])) {
            PyErr_SetString(PyExc_ValueError, "Inversion input string offsets are out of bounds.");
            goto error;
        }
    }
    int64_t invalid;
    Py_BEGIN_ALLOW_THREADS
    invalid = hash_strings(buffers[0].buf, offsets, buffers[2].buf, n,
                           buffers[3].buf, buffers[3].len, buffers[4].buf);
    Py_END_ALLOW_THREADS
    if (invalid) {
        PyErr_SetString(PyExc_ValueError,
            "Inversion refinement requires nonempty, stable molecule/read IDs.");
        goto error;
    }
    release_inputs(buffers, 5);
    Py_RETURN_NONE;
error:
    release_inputs(buffers, 5);
    return NULL;
}

PyObject *inversion_map_points(PyObject *self, PyObject *args)
{
    PyObject *objects[8];
    Py_buffer buffers[8] = {{0}};
    if (!PyArg_ParseTuple(args, "OOOOOOOO", &objects[0], &objects[1], &objects[2],
                         &objects[3], &objects[4], &objects[5], &objects[6], &objects[7])) return NULL;
    if (input_buffer(objects[2], &buffers[2], "B", 1, -1, 0) < 0) goto error;
    Py_ssize_t n = buffers[2].len;
    if (input_buffer(objects[0], &buffers[0], "il", 4, n, 0) < 0 ||
        input_buffer(objects[1], &buffers[1], "lq", 8, n, 0) < 0 ||
        input_buffer(objects[3], &buffers[3], "lq", 8, -1, 0) < 0 ||
        input_buffer(objects[4], &buffers[4], "B", 1, -1, 0) < 0 ||
        input_buffer(objects[5], &buffers[5], "il", 4, n, 1) < 0 ||
        input_buffer(objects[6], &buffers[6], "il", 4, n, 1) < 0 ||
        input_buffer(objects[7], &buffers[7], "d", 8, n, 1) < 0) goto error;
    _Static_assert(sizeof(Segment) == 64, "Unexpected inversion segment layout");
    if (buffers[3].len % 16 || buffers[4].len % sizeof(Segment) ||
        (uintptr_t)buffers[4].buf % _Alignof(Segment)) {
        PyErr_SetString(PyExc_ValueError, "Invalid inversion input interval buffers.");
        goto error;
    }
    const int64_t *ranges = buffers[3].buf;
    Py_ssize_t dictionaries = buffers[3].len / 16;
    Py_ssize_t segments = buffers[4].len / sizeof(Segment);
    for (Py_ssize_t i = 0; i < dictionaries; ++i) {
        if (ranges[2*i] < 0 || ranges[2*i+1] < ranges[2*i] || ranges[2*i+1] > segments) {
            PyErr_SetString(PyExc_ValueError, "Inversion input interval range is out of bounds.");
            goto error;
        }
    }
    int invalid;
    Py_BEGIN_ALLOW_THREADS
    invalid = map_points(buffers[0].buf, buffers[1].buf, buffers[2].buf, n, dictionaries,
                         ranges, buffers[4].buf, buffers[5].buf, buffers[6].buf, buffers[7].buf);
    Py_END_ALLOW_THREADS
    if (invalid) {
        PyErr_SetString(PyExc_ValueError, "Inversion input chromosome code is out of bounds.");
        goto error;
    }
    release_inputs(buffers, 8);
    Py_RETURN_NONE;
error:
    release_inputs(buffers, 8);
    return NULL;
}

PyObject *inversion_partition_ids(PyObject *self, PyObject *args)
{
    PyObject *objects[3];
    Py_buffer buffers[3] = {{0}};
    int bits;
    if (!PyArg_ParseTuple(args, "OiOO", &objects[0], &bits, &objects[1], &objects[2])) return NULL;
    if (bits < 1 || bits > 8) {
        PyErr_SetString(PyExc_ValueError, "Inversion input bucket bits must be between 1 and 8.");
        return NULL;
    }
    if (input_buffer(objects[0], &buffers[0], "LQ", 8, -1, 0) < 0) goto error;
    Py_ssize_t n = buffers[0].len / 8;
    if (input_buffer(objects[1], &buffers[1], "LQ", 8, n, 1) < 0 ||
        input_buffer(objects[2], &buffers[2], "lq", 8, (1 << bits) + 1, 1) < 0) goto error;
    Py_BEGIN_ALLOW_THREADS
    partition_ids(buffers[0].buf, n, bits, buffers[1].buf, buffers[2].buf);
    Py_END_ALLOW_THREADS
    release_inputs(buffers, 3);
    Py_RETURN_NONE;
error:
    release_inputs(buffers, 3);
    return NULL;
}

PyObject *inversion_radix_count(PyObject *self, PyObject *args)
{
    PyObject *values, *summary;
    Py_buffer buffers[2] = {{0}};
    if (!PyArg_ParseTuple(args, "OO", &values, &summary)) return NULL;
    if (input_buffer(values, &buffers[0], "LQ", 8, -1, 1) < 0 ||
        input_buffer(summary, &buffers[1], "LQ", 8, 7, 1) < 0) goto error;
    int failed;
    Py_BEGIN_ALLOW_THREADS
    failed = radix_count(buffers[0].buf, buffers[0].len / 8, buffers[1].buf);
    Py_END_ALLOW_THREADS
    if (failed) {
        PyErr_NoMemory();
        goto error;
    }
    release_inputs(buffers, 2);
    Py_RETURN_NONE;
error:
    release_inputs(buffers, 2);
    return NULL;
}
