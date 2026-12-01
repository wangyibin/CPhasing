#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <limits.h>
#include <string.h>
#include "_scan.h"

/* Conservative full-scan bounds. Final scores use the ordered score kernel. */
#include <math.h>
#include <stdint.h>
#include <float.h>

static double rect(const double *p, int s, int a, int b, int c, int d)
{ return p[b*s+d]-p[a*s+d]-p[b*s+c]+p[a*s+c]; }

static double rect_error(const double *p, int s, int a, int b, int c, int d,
                         double gamma)
{ return gamma*(fabs(p[b*s+d])+fabs(p[a*s+d])+fabs(p[b*s+c])+fabs(p[a*s+c])); }

static int next_block(int start, int end, int block)
{ int next=(start/block+1)*block; return next<end ? next : end; }

static int index_at(double distance, double step, int nf)
{
    double x=distance/step;
    if (x<=0.) return 0;
    if (x>=nf-1.) return nf-1;
    return (int)x;
}

/* The same unit segments recur in the block-8 scan and block-2 refinement.
 * These moments depend only on the parent layout, not on the reversal. */
#define CACHED_BLOCK 8
typedef struct {
    double mass, lower_center, upper_center;
} BiasSegment;

static BiasSegment bias_segment(const double *bias, const double *bias_pos, double gamma,
                               int start, int end)
{
    double mass=bias[end]-bias[start], moment=bias_pos[end]-bias_pos[start];
    double emass=gamma*(fabs(bias[end])+fabs(bias[start]));
    double emoment=gamma*(fabs(bias_pos[end])+fabs(bias_pos[start]));
    BiasSegment result={0.,0.,0.};
    if (mass>emass) {
        result.mass=mass-emass;
        result.lower_center=(moment-emoment)/(mass+emass);
        result.upper_center=(moment+emoment)/result.mass;
    }
    return result;
}

static BiasSegment segment_for(const BiasSegment *cache, const double *bias,
                               const double *bias_pos, double gamma, int start, int end)
{
    return cache ? cache[start*CACHED_BLOCK + (end-start-1)]
                 : bias_segment(bias,bias_pos,gamma,start,end);
}

static double cross_bound(const double *counts, const double *moment,
                          const double *bias, const double *bias_pos,
                          const double *low, const double *high,
                          const double *f, const double *logf, int nf,
                          double step, int n, int a, int b, int c, int d,
                          double reflection, int side, int block,
                          double gamma_cell, double gamma_bias, const BiasSegment *segments)
{
    double sum=0.;
    for (int i=a;i<b;) {
        int ie=next_block(i,b,block);
        BiasSegment x=segment_for(segments,bias,bias_pos,gamma_bias,i,ie);
        for (int j=c;j<d;) {
            int je=next_block(j,d,block);
            double count=rect(counts,n+1,i,ie,j,je);
            double ec=rect_error(counts,n+1,i,ie,j,je,gamma_cell);
            double near,far;
            if (side<0) {
                near=reflection-high[ie-1]-high[je-1];
                far=reflection-low[i]-low[j];
            } else {
                near=low[i]+low[j]-reflection;
                far=high[ie-1]+high[je-1]-reflection;
            }
            int imin=index_at(near,step,nf), imax=index_at(far,step,nf);
            /* Convex logf is below its chord; the nonpositive slope and
             * floor(d/step)>=d/step-1 retain an upper bound for the table. */
            double observed=count*logf[imin]+ec*fabs(logf[imin]);
            if (imax>imin && count+ec>0.) {
                double z=rect(moment,n+1,i,ie,j,je);
                double ez=rect_error(moment,n+1,i,ie,j,je,gamma_cell);
                double slope=(logf[imax]-logf[imin])/(imax-imin);
                double direction=side<0 ? 1. : -1.;
                double ac=logf[imin]+slope*(direction*reflection/step-(imin+1));
                double az=-direction*slope/step;
                double chord=ac*count+az*z+fabs(ac)*ec+fabs(az)*ez;
                chord+=16*DBL_EPSILON*(fabs(ac*count)+fabs(az*z)+1.);
                if (chord<observed) observed=chord;
            }
            /* Linear interpolation of convex f[k] at k*step is <= the
             * original step function. Jensen bounds expected contacts.
             * Exposure factors into bin biases; bound their weighted mean. */
            double expected=0.;
            BiasSegment y=segment_for(segments,bias,bias_pos,gamma_bias,j,je);
            if (x.mass>0. && y.mass>0.) {
                double mean;
                if (side<0)
                    mean=reflection-x.lower_center-y.lower_center;
                else
                    mean=x.upper_center+y.upper_center-reflection;
                mean+=16*DBL_EPSILON*(fabs(reflection)+high[ie-1]+high[je-1]+1.);
                int ix=index_at(mean,step,nf);
                double value=f[ix];
                if (ix<nf-1 && mean>0.) {
                    double fraction=mean/step-ix;
                    value+=(f[ix+1]-f[ix])*fraction;
                }
                expected=x.mass*y.mass*(1.-4*DBL_EPSILON)*value;
                expected-=16*DBL_EPSILON*(fabs(expected)+1.);
            }
            sum+=observed-expected;
            j=je;
        }
        i=ie;
    }
    return sum;
}

static void reversal_bounds(const double *counts, const double *old, const double *moment,
                     const double *bias, const double *bias_pos,
                     const double *low, const double *high,
                     const double *starts, const double *ends,
                     const double *f, const double *logf, int nf, double step,
                     int n, const int32_t *aa, const int32_t *bb, int size,
                     int block, double baseline, double margin,
                     double gamma_cell, double gamma_bias, const BiasSegment *segments, double *out)
{
    for (int k=0;k<size;++k) {
        int a=aa[k],b=bb[k]+1;
        double reflection=starts[a]+ends[b-1];
        double before=rect(old,n+1,0,a,a,b)+rect(old,n+1,a,b,b,n);
        double after=cross_bound(counts,moment,bias,bias_pos,low,high,f,logf,nf,
                       step,n,0,a,a,b,reflection,-1,block,gamma_cell,gamma_bias,segments)
                    +cross_bound(counts,moment,bias,bias_pos,low,high,f,logf,nf,
                       step,n,a,b,b,n,reflection,1,block,gamma_cell,gamma_bias,segments);
        out[k]=baseline-before+after+margin;
    }
}

/* Batched endpoint-graph scores with NumPy's ordered pairwise summation.
 * Python validates this kernel against the installed NumPy before enabling it. */
#include <stdint.h>
#include <stdlib.h>

static double pairwise(const double *a, int n)
{
    if (n<8) {
        double value=-0.;
        for (int i=0;i<n;++i) value+=a[i];
        return value;
    }
    if (n<=128) {
        double r0=a[0],r1=a[1],r2=a[2],r3=a[3];
        double r4=a[4],r5=a[5],r6=a[6],r7=a[7];
        int i=8;
        for (;i<n-7;i+=8) {
            r0+=a[i];r1+=a[i+1];r2+=a[i+2];r3+=a[i+3];
            r4+=a[i+4];r5+=a[i+5];r6+=a[i+6];r7+=a[i+7];
        }
        double value=((r0+r1)+(r2+r3))+((r4+r5)+(r6+r7));
        for (;i<n;++i) value+=a[i];
        return value;
    }
    int left=n/2;left-=left%8;
    return pairwise(a,left)+pairwise(a+left,n-left);
}

static void ordered_sums(const double *values,int rows,int cols,double *out)
{
    for (int i=0;i<rows;++i) out[i]=pairwise(values+i*cols,cols);
}

static int graph_reversals(const int32_t *right,const int32_t *left,const double *graph,
                    int n,const int32_t *aa,const int32_t *bb,int size,double *out)
{
    double *values=malloc((n>1?n-1:1)*sizeof(double));
    if (!values) return -1;
    int stride=2*n;
    for (int k=0;k<size;++k) {
        int a=aa[k],b=bb[k];
        for (int e=0;e<n-1;++e) {
            if (e==a-1) values[e]=graph[right[e]*stride+right[b]];
            else if (e==b) values[e]=graph[left[a]*stride+left[b+1]];
            else if (e>=a && e<b) {
                int j=a+b-e-1;
                values[e]=graph[left[j+1]*stride+right[j]];
            } else values[e]=graph[right[e]*stride+left[e+1]];
        }
        out[k]=pairwise(values,n-1);
    }
    free(values);
    return 0;
}

/* All buffers are checked before entering the arithmetic kernels. Keeping
 * prefix buffers in a capsule avoids rescanning O(n^2) values on refinement. */
#define BOUNDS_NAME "cphasing.inversion.bounds"

typedef struct {
    Py_buffer arrays[11];
    Py_buffer crossing[4];  /* unit offsets, bin positions, counts, exposure */
    BiasSegment *segments;
    int n, nf;
    double step, baseline, margin, gamma_cell, gamma_bias;
} BoundsContext;

static void release_arrays(Py_buffer *views, int count)
{
    for (int i=0;i<count;++i)
        if (views[i].obj)
            PyBuffer_Release(&views[i]);
}

static int scan_array(PyObject *object, Py_buffer *view, int integers,
                      Py_ssize_t size, int writable)
{
    int flags=PyBUF_FORMAT | PyBUF_C_CONTIGUOUS;
    if (writable) flags |= PyBUF_WRITABLE;
    if (PyObject_GetBuffer(object,view,flags)<0)
        return -1;
    Py_ssize_t itemsize=integers ? sizeof(int32_t) : sizeof(double);
    if (view->ndim!=1 || view->itemsize!=itemsize ||
        strcmp(view->format,integers ? "i" : "d")!=0 ||
        (uintptr_t)view->buf % itemsize!=0 ||
        (size>=0 && view->len/itemsize!=size)) {
        PyErr_SetString(PyExc_ValueError,
            "Inversion scan requires aligned 1D native buffers of matching type and length.");
        return -1;
    }
    return 0;
}

static int scan_intervals(const Py_buffer *aa, const Py_buffer *bb, int n)
{
    Py_ssize_t size=aa->len/sizeof(int32_t);
    if (size>INT_MAX) {
        PyErr_SetString(PyExc_ValueError,"Too many inversion scan intervals.");
        return -1;
    }
    const int32_t *a=aa->buf, *b=bb->buf;
    for (Py_ssize_t k=0;k<size;++k) {
        if (a[k]<0 || a[k]>b[k] || b[k]>=n) {
            PyErr_SetString(PyExc_ValueError,"Inversion scan interval is out of bounds.");
            return -1;
        }
    }
    return 0;
}

static int separate_output(const Py_buffer *output, const Py_buffer *inputs, int count)
{
    uintptr_t start=(uintptr_t)output->buf, end=start+output->len;
    for (int i=0;i<count;++i) {
        uintptr_t first=(uintptr_t)inputs[i].buf, last=first+inputs[i].len;
        if (output->len && inputs[i].len && start<last && first<end) {
            PyErr_SetString(PyExc_ValueError,"Inversion scan output must not overlap input buffers.");
            return -1;
        }
    }
    return 0;
}

static void free_bounds(BoundsContext *context)
{
    PyMem_Free(context->segments);
    release_arrays(context->crossing,4);
    release_arrays(context->arrays,11);
    PyMem_Free(context);
}

static void destroy_bounds(PyObject *capsule)
{
    BoundsContext *context=PyCapsule_GetPointer(capsule,BOUNDS_NAME);
    if (context) free_bounds(context);
}

PyObject *inversion_prepare_bounds(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *objects[11];
    int n;
    double step,baseline,margin,gamma_cell,gamma_bias;
    if (!PyArg_ParseTuple(args,"OOOOOOOOOOOdidddd",
        &objects[0],&objects[1],&objects[2],&objects[3],&objects[4],
        &objects[5],&objects[6],&objects[7],&objects[8],&objects[9],&objects[10],
        &step,&n,&baseline,&margin,&gamma_cell,&gamma_bias))
        return NULL;
    /* Kernels index the flattened matrices with int arithmetic. */
    if (n<1 || n>16384 || !isfinite(step) || step<=0. ||
        !isfinite(baseline) || !isfinite(margin) || margin<0. ||
        !isfinite(gamma_cell) || gamma_cell<0. || gamma_cell>=1. ||
        !isfinite(gamma_bias) || gamma_bias<0. || gamma_bias>=1.) {
        PyErr_SetString(PyExc_ValueError,"Invalid inversion bound dimensions or coefficients.");
        return NULL;
    }
    BoundsContext *context=PyMem_Calloc(1,sizeof(BoundsContext));
    if (!context) return PyErr_NoMemory();
    context->n=n;context->step=step;context->baseline=baseline;
    context->margin=margin;context->gamma_cell=gamma_cell;context->gamma_bias=gamma_bias;
    for (int i=0;i<11;++i) {
        Py_ssize_t size=(i<3 ? (Py_ssize_t)(n+1)*(n+1) : i<5 ? n+1 :
                         i<9 ? n : i==9 ? -1 : context->nf);
        if (scan_array(objects[i],&context->arrays[i],0,size,0)<0)
            goto error;
        Py_ssize_t length=context->arrays[i].len/sizeof(double);
        if (i==9) {
            if (length<2 || length>INT_MAX) {
                PyErr_SetString(PyExc_ValueError,"Inversion bounds require a finite distance table of length >= 2.");
                goto error;
            }
            context->nf=(int)length;
        }
        const double *values=context->arrays[i].buf;
        for (Py_ssize_t k=0;k<length;++k) {
            if (!isfinite(values[k])) {
                PyErr_SetString(PyExc_ValueError,"Inversion bound buffers must be finite.");
                goto error;
            }
        }
    }
    if (n<=512) {
        context->segments=PyMem_New(BiasSegment,n*CACHED_BLOCK);
        if (context->segments) {
            for (int i=0;i<n;++i) {
                for (int length=1;length<=CACHED_BLOCK && i+length<=n;++length)
                    context->segments[i*CACHED_BLOCK+length-1]=bias_segment(
                        context->arrays[3].buf,context->arrays[4].buf,gamma_bias,i,i+length);
            }
        }
    }
    PyObject *capsule=PyCapsule_New(context,BOUNDS_NAME,destroy_bounds);
    if (!capsule) goto error;
    return capsule;
error:
    free_bounds(context);
    return NULL;
}

static void run_bounds(BoundsContext *c, const int32_t *a, const int32_t *b, int size,
                       int block, double *out)
{
    reversal_bounds(c->arrays[0].buf,c->arrays[1].buf,c->arrays[2].buf,
        c->arrays[3].buf,c->arrays[4].buf,c->arrays[5].buf,c->arrays[6].buf,
        c->arrays[7].buf,c->arrays[8].buf,c->arrays[9].buf,c->arrays[10].buf,
        c->nf,c->step,c->n,a,b,size,block,c->baseline,c->margin,c->gamma_cell,c->gamma_bias,
        block<=CACHED_BLOCK ? c->segments : NULL,out);
}

PyObject *inversion_fine_bound(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *capsule;
    int a,b;
    if (!PyArg_ParseTuple(args,"Oii",&capsule,&a,&b))
        return NULL;
    BoundsContext *c=PyCapsule_GetPointer(capsule,BOUNDS_NAME);
    if (!c) return NULL;
    if (a<0 || a>b || b>=c->n) {
        PyErr_SetString(PyExc_ValueError,"Inversion scan interval is out of bounds.");
        return NULL;
    }
    int32_t lo=a,hi=b;
    double out;
    run_bounds(c,&lo,&hi,1,2,&out);
    return PyFloat_FromDouble(isfinite(out) ? out : INFINITY);
}

PyObject *inversion_prepare_crossings(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *capsule, *objects[4];
    Py_buffer grid[4] = {{0}};
    if (!PyArg_ParseTuple(args, "OOOOO", &capsule, &objects[0], &objects[1], &objects[2], &objects[3]))
        return NULL;
    BoundsContext *c = PyCapsule_GetPointer(capsule, BOUNDS_NAME);
    if (!c) return NULL;
    if (c->crossing[0].obj) {
        PyErr_SetString(PyExc_ValueError, "Inversion crossing tables have already been prepared.");
        return NULL;
    }
    if (scan_array(objects[0], &grid[0], 1, c->n+1, 0) < 0 ||
        scan_array(objects[1], &grid[1], 0, -1, 0) < 0)
        goto error;
    Py_ssize_t bins = grid[1].len / sizeof(double);
    if (bins < 1 || bins > 16384) {
        PyErr_SetString(PyExc_ValueError, "Invalid inversion crossing table dimensions.");
        goto error;
    }
    if (scan_array(objects[2], &grid[2], 0, bins*bins, 0) < 0 ||
        scan_array(objects[3], &grid[3], 0, bins*bins, 0) < 0)
        goto error;
    const int32_t *offset = grid[0].buf;
    if (offset[0] != 0 || offset[c->n] != bins) {
        PyErr_SetString(PyExc_ValueError, "Inversion crossing offsets must span the bin table.");
        goto error;
    }
    for (int i = 0; i < c->n; ++i)
        if (offset[i+1] < offset[i]) {
            PyErr_SetString(PyExc_ValueError, "Inversion crossing offsets must be monotone.");
            goto error;
        }
    for (int i = 1; i < 4; ++i) {
        const double *values = grid[i].buf;
        for (Py_ssize_t j = 0; j < grid[i].len / (Py_ssize_t)sizeof(double); ++j)
            if (!isfinite(values[j]) || values[j] < 0.) {
                PyErr_SetString(PyExc_ValueError, "Inversion crossing buffers must be finite and nonnegative.");
                goto error;
            }
    }
    memcpy(c->crossing, grid, sizeof(grid));
    Py_RETURN_NONE;
error:
    release_arrays(grid, 4);
    return NULL;
}

/* Only pairs with one bin inside the reversal change distance. Parent positions
 * lie on the checked half-base grid, so reflection preserves the distance index
 * even when alignment globally reverses the candidate. */
static double crossing_sum(const BoundsContext *c, int bins, int row_start, int row_end,
                           int col_start, int col_end, double reflection)
{
    const double *p = c->crossing[1].buf;
    const double *counts = c->crossing[2].buf, *exposure = c->crossing[3].buf;
    const double *f = c->arrays[9].buf, *logf = c->arrays[10].buf;
    double sum = 0.;
    for (int i = row_start; i < row_end; ++i) {
        double reflected = reflection - p[i];
        Py_ssize_t row = (Py_ssize_t)i * bins;
        for (int j = col_start; j < col_end; ++j) {
            double index = fabs(reflected - p[j]) / c->step;
            int ix = index < c->nf ? (int)index : c->nf-1;
            sum += counts[row+j] * logf[ix] - exposure[row+j] * f[ix];
        }
    }
    return sum;
}

PyObject *inversion_crossing_bound(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *capsule;
    int a, b;
    if (!PyArg_ParseTuple(args, "Oii", &capsule, &a, &b)) return NULL;
    BoundsContext *c = PyCapsule_GetPointer(capsule, BOUNDS_NAME);
    if (!c) return NULL;
    if (!c->crossing[0].obj || a < 0 || a > b || b >= c->n) {
        PyErr_SetString(PyExc_ValueError, "Unprepared crossing table or inversion interval out of bounds.");
        return NULL;
    }
    const int32_t *offset = c->crossing[0].buf;
    const double *old = c->arrays[1].buf, *starts = c->arrays[7].buf, *ends = c->arrays[8].buf;
    double reflection = starts[a] + ends[b];
    int lo = offset[a], hi = offset[b+1], bins = (int)(c->crossing[1].len / sizeof(double));
    if (lo < 0 || hi < lo || hi > bins) {
        PyErr_SetString(PyExc_ValueError, "Inversion crossing offsets are out of bounds.");
        return NULL;
    }
    double before = rect(old,c->n+1,0,a,a,b+1) + rect(old,c->n+1,a,b+1,b+1,c->n);
    double after = crossing_sum(c,bins,0,lo,lo,hi,reflection)
                 + crossing_sum(c,bins,lo,hi,hi,bins,reflection);
    /* The existing margin covers the reference reduction and prefix subtraction.
     * Allow it again for summing the crossing contributions in bin order. */
    double upper = (c->baseline - before) + after + 2.*c->margin;
    return PyFloat_FromDouble(isfinite(upper) ? upper : INFINITY);
}

PyObject *inversion_reversal_bounds(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *capsule,*objects[3];
    Py_buffer arrays[3]={{0}};
    int block;
    if (!PyArg_ParseTuple(args,"OOOiO",&capsule,&objects[0],&objects[1],&block,&objects[2]))
        return NULL;
    BoundsContext *c=PyCapsule_GetPointer(capsule,BOUNDS_NAME);
    if (!c) return NULL;
    if (block<1) {
        PyErr_SetString(PyExc_ValueError,"Inversion bound block size must be positive.");
        return NULL;
    }
    if (scan_array(objects[0],&arrays[0],1,-1,0)<0) goto error;
    Py_ssize_t size=arrays[0].len/sizeof(int32_t);
    if (scan_array(objects[1],&arrays[1],1,size,0)<0 ||
        scan_array(objects[2],&arrays[2],0,size,1)<0 ||
        scan_intervals(&arrays[0],&arrays[1],c->n)<0 ||
        separate_output(&arrays[2],arrays,2)<0 ||
        separate_output(&arrays[2],c->arrays,11)<0 ||
        separate_output(&arrays[2],c->crossing,4)<0)
        goto error;
    run_bounds(c,arrays[0].buf,arrays[1].buf,(int)size,block,arrays[2].buf);
    release_arrays(arrays,3);
    Py_RETURN_NONE;
error:
    release_arrays(arrays,3);
    return NULL;
}

PyObject *inversion_ordered_sums(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *objects[2];
    Py_buffer arrays[2]={{0}};
    int rows,cols;
    if (!PyArg_ParseTuple(args,"OiiO",&objects[0],&rows,&cols,&objects[1]))
        return NULL;
    if (rows<0 || cols<0 || (cols && rows>INT_MAX/cols)) {
        PyErr_SetString(PyExc_ValueError,"Invalid inversion sum dimensions.");
        return NULL;
    }
    if (scan_array(objects[0],&arrays[0],0,(Py_ssize_t)rows*cols,0)<0 ||
        scan_array(objects[1],&arrays[1],0,rows,1)<0 ||
        separate_output(&arrays[1],arrays,1)<0)
        goto error;
    ordered_sums(arrays[0].buf,rows,cols,arrays[1].buf);
    release_arrays(arrays,2);
    Py_RETURN_NONE;
error:
    release_arrays(arrays,2);
    return NULL;
}

PyObject *inversion_graph_reversals(PyObject *self, PyObject *args)
{
    (void)self;
    PyObject *objects[6];
    Py_buffer arrays[6]={{0}};
    if (!PyArg_ParseTuple(args,"OOOOOO",&objects[0],&objects[1],&objects[2],
                          &objects[3],&objects[4],&objects[5]))
        return NULL;
    if (scan_array(objects[0],&arrays[0],1,-1,0)<0) goto error;
    Py_ssize_t n=arrays[0].len/sizeof(int32_t);
    if (n>16384) {
        PyErr_SetString(PyExc_ValueError,"Inversion graph is too large.");
        goto error;
    }
    if (scan_array(objects[1],&arrays[1],1,n,0)<0 ||
        scan_array(objects[2],&arrays[2],0,4*n*n,0)<0 ||
        scan_array(objects[3],&arrays[3],1,-1,0)<0)
        goto error;
    Py_ssize_t size=arrays[3].len/sizeof(int32_t);
    if (scan_array(objects[4],&arrays[4],1,size,0)<0 ||
        scan_array(objects[5],&arrays[5],0,size,1)<0 ||
        scan_intervals(&arrays[3],&arrays[4],(int)n)<0 ||
        separate_output(&arrays[5],arrays,5)<0)
        goto error;
    for (int i=0;i<2;++i) {
        const int32_t *endpoints=arrays[i].buf;
        for (Py_ssize_t k=0;k<n;++k) {
            if (endpoints[k]<0 || endpoints[k]>=2*n) {
                PyErr_SetString(PyExc_ValueError,"Inversion graph endpoint is out of bounds.");
                goto error;
            }
        }
    }
    if (graph_reversals(arrays[0].buf,arrays[1].buf,arrays[2].buf,(int)n,
                        arrays[3].buf,arrays[4].buf,(int)size,arrays[5].buf)<0) {
        PyErr_NoMemory();
        goto error;
    }
    release_arrays(arrays,6);
    Py_RETURN_NONE;
error:
    release_arrays(arrays,6);
    return NULL;
}
