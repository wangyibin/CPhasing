/* Exact ordered inversion scoring, without a NumPy C-API dependency. */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "_scan.h"
#include "_input.h"

#define CONTEXT_NAME "cphasing.inversion.score"

typedef struct {
    Py_buffer arrays[8];
    Py_ssize_t size, nf, units, positions;
    Py_ssize_t rows, width, *row_ends, *run_ends;
    double step;
} ScoreContext;

/* Production rows have a fixed left bin and the same sequence of right
 * owners with progressively shorter prefixes omitted. Check this once so
 * arbitrary cell tables can still use the general scorer. */
static void prepare_rows(ScoreContext *context)
{
    if (context->size < 1024)
        return;
    const int32_t *ca = context->arrays[0].buf;
    const int32_t *owner_a = context->arrays[2].buf, *owner_b = context->arrays[3].buf;
    Py_ssize_t rows = 0, width = 0;
    for (Py_ssize_t start = 0; start < context->size;) {
        Py_ssize_t end = start + 1;
        while (end < context->size && ca[end] == ca[start] && owner_a[end] == owner_a[start])
            ++end;
        if (end < context->size && ca[end] <= ca[start])
            return;
        Py_ssize_t length = end - start;
        if (rows == 0)
            width = length;
        else if (length > width || memcmp(owner_b + start, owner_b + width - length,
                                           length * sizeof(*owner_b)) != 0)
            return;
        ++rows;
        start = end;
    }
    context->row_ends = PyMem_New(Py_ssize_t, rows);
    context->run_ends = PyMem_New(Py_ssize_t, width);
    if (!context->row_ends || !context->run_ends)
        return;
    context->width = width;
    for (Py_ssize_t k = 1; k <= context->size; ++k)
        if (k == context->size || ca[k] != ca[k-1])
            context->row_ends[context->rows++] = k;
}

static int get_array(PyObject *object, Py_buffer *view, const char *format,
                     Py_ssize_t itemsize, Py_ssize_t size)
{
    if (PyObject_GetBuffer(object, view, PyBUF_FORMAT | PyBUF_C_CONTIGUOUS) < 0)
        return -1;
    if (view->ndim != 1 || view->itemsize != itemsize ||
        strcmp(view->format, format) != 0 ||
        (uintptr_t)view->buf % itemsize != 0 ||
        (size >= 0 && view->len / itemsize != size)) {
        PyErr_SetString(PyExc_ValueError,
                        "Inversion score requires aligned 1D native buffers of matching type and length.");
        return -1;
    }
    return 0;
}

static void free_context(ScoreContext *context)
{
    PyMem_Free(context->row_ends);
    PyMem_Free(context->run_ends);
    for (int i = 0; i < 8; ++i)
        if (context->arrays[i].obj)
            PyBuffer_Release(&context->arrays[i]);
    PyMem_Free(context);
}

static void destroy_context(PyObject *capsule)
{
    ScoreContext *context = PyCapsule_GetPointer(capsule, CONTEXT_NAME);
    if (context)
        free_context(context);
}

static PyObject *prepare(PyObject *self, PyObject *args)
{
    PyObject *objects[8];
    Py_ssize_t units, positions;
    double step;
    if (!PyArg_ParseTuple(args, "OOOOOOOOdnn", &objects[0], &objects[1],
                          &objects[2], &objects[3], &objects[4], &objects[5],
                          &objects[6], &objects[7], &step, &units, &positions))
        return NULL;
    if (!isfinite(step) || step <= 0 || units < 0 || positions < 0) {
        PyErr_SetString(PyExc_ValueError, "Invalid inversion score dimensions or distance step.");
        return NULL;
    }
    ScoreContext *context = PyMem_Calloc(1, sizeof(ScoreContext));
    if (!context)
        return PyErr_NoMemory();
    context->step = step;
    context->units = units;
    context->positions = positions;
    for (int i = 0; i < 8; ++i) {
        Py_ssize_t size = i == 0 || i == 6 ? -1 : (i < 6 ? context->size : context->nf);
        if (get_array(objects[i], &context->arrays[i], i < 4 ? "i" : "d",
                      i < 4 ? sizeof(int32_t) : sizeof(double), size) < 0)
            goto error;
        if (i == 0)
            context->size = context->arrays[i].len / sizeof(int32_t);
        if (i == 6)
            context->nf = context->arrays[i].len / sizeof(double);
    }
    if (context->nf == 0) {
        PyErr_SetString(PyExc_ValueError, "Inversion score requires a nonempty decay curve.");
        goto error;
    }
    for (int i = 0; i < 4; ++i) {
        const int32_t *indices = context->arrays[i].buf;
        Py_ssize_t limit = i < 2 ? positions : units;
        for (Py_ssize_t k = 0; k < context->size; ++k) {
            if (indices[k] < 0 || indices[k] >= limit) {
                PyErr_SetString(PyExc_ValueError, "Inversion score cell index is out of bounds.");
                goto error;
            }
        }
    }
    prepare_rows(context);
    PyObject *capsule = PyCapsule_New(context, CONTEXT_NAME, destroy_context);
    if (!capsule)
        goto error;
    return capsule;
error:
    free_context(context);
    return NULL;
}

static inline double changed_value(double pa, double pb, double count, double exposure,
                                   const double *f, const double *logf,
                                   double step, Py_ssize_t nf)
{
    double distance = fabs(pa - pb) / step;
    Py_ssize_t ix = distance >= nf ? nf - 1 : (Py_ssize_t)distance;
    return count * logf[ix] - exposure * f[ix];
}

static double score_rows(ScoreContext *context, const uint8_t *inside, const double *old_values,
                         const double *p, Py_ssize_t *changed)
{
    const int32_t *ca = context->arrays[0].buf, *cb = context->arrays[1].buf;
    const int32_t *owner_a = context->arrays[2].buf, *owner_b = context->arrays[3].buf;
    const double *counts = context->arrays[4].buf, *exposure = context->arrays[5].buf;
    const double *f = context->arrays[6].buf, *logf = context->arrays[7].buf;
    const Py_ssize_t width = context->width;
    Py_ssize_t *run_ends = context->run_ends;
    /* Each column run is wholly inside or wholly outside the reversal. */
    run_ends[width-1] = width;
    for (Py_ssize_t col = width-1; col > 0; --col)
        run_ends[col-1] = (inside[owner_b[col-1]] == inside[owner_b[col]]) ? run_ends[col] : col;

    double total = old_values[0];
    if (inside[owner_a[0]] != inside[owner_b[0]]) {
        total = changed_value(p[ca[0]], p[cb[0]], counts[0], exposure[0],
                              f, logf, context->step, context->nf);
        ++*changed;
    }
    Py_ssize_t start = 0;
    for (Py_ssize_t row = 0; row < context->rows; ++row) {
        Py_ssize_t end = context->row_ends[row];
        uint8_t left = inside[owner_a[start]];
        double pa = p[ca[start]];
        for (Py_ssize_t k = start == 0 ? 1 : start; k < end;) {
            Py_ssize_t col = width - (end - k);
            Py_ssize_t stop = end - (width - run_ends[col]);
            if (left == inside[owner_b[col]]) {
                for (; k < stop; ++k)
                    total += old_values[k];
            } else {
                *changed += stop - k;
                for (; k < stop; ++k)
                    total += changed_value(pa, p[cb[k]], counts[k], exposure[k],
                                           f, logf, context->step, context->nf);
            }
        }
        start = end;
    }
    return total;
}

static PyObject *score(PyObject *self, PyObject *args)
{
    PyObject *capsule, *objects[3];
    Py_buffer buffers[3] = {{0}};
    if (!PyArg_ParseTuple(args, "OOOO", &capsule, &objects[0], &objects[1], &objects[2]))
        return NULL;
    ScoreContext *context = PyCapsule_GetPointer(capsule, CONTEXT_NAME);
    if (!context)
        return NULL;
    if (get_array(objects[0], &buffers[0], "B", sizeof(uint8_t), context->units) < 0 ||
        get_array(objects[1], &buffers[1], "d", sizeof(double), context->size) < 0 ||
        get_array(objects[2], &buffers[2], "d", sizeof(double), context->positions) < 0)
        goto error;
    const int32_t *ca = context->arrays[0].buf, *cb = context->arrays[1].buf;
    const int32_t *owner_a = context->arrays[2].buf, *owner_b = context->arrays[3].buf;
    const double *counts = context->arrays[4].buf, *exposure = context->arrays[5].buf;
    const double *f = context->arrays[6].buf, *logf = context->arrays[7].buf;
    const uint8_t *inside = buffers[0].buf;
    const double *old_values = buffers[1].buf, *p = buffers[2].buf;
    /* Check only the small position vector before entering the cell loop. */
    for (Py_ssize_t k = 0; k < context->positions; ++k) {
        if (!isfinite(p[k])) {
            PyErr_SetString(PyExc_ValueError, "Inversion score positions must be finite.");
            goto error;
        }
    }
    double total = 0.0;
    Py_ssize_t changed = 0;
    if (context->rows) {
        total = score_rows(context, inside, old_values, p, &changed);
    } else for (Py_ssize_t k = 0; k < context->size; ++k) {
        double value = old_values[k];
        if (inside[owner_a[k]] != inside[owner_b[k]]) {
            value = changed_value(p[ca[k]], p[cb[k]], counts[k], exposure[k],
                                  f, logf, context->step, context->nf);
            ++changed;
        }
        /* Match NumPy cumsum, including the sign of the first value. */
        if (k == 0)
            total = value;
        else
            total += value;
    }
    for (int i = 0; i < 3; ++i)
        PyBuffer_Release(&buffers[i]);
    return Py_BuildValue("dn", total, changed);
error:
    for (int i = 0; i < 3; ++i)
        if (buffers[i].obj)
            PyBuffer_Release(&buffers[i]);
    return NULL;
}

static PyMethodDef methods[] = {
    {"prepare", prepare, METH_VARARGS, "Retain and validate constant model buffers."},
    {"score", score, METH_VARARGS, "Recompute crossing cells and reduce in reference order."},
    {"prepare_bounds", inversion_prepare_bounds, METH_VARARGS, "Retain checked full-scan bound buffers."},
    {"reversal_bounds", inversion_reversal_bounds, METH_VARARGS, "Compute conservative interval score bounds."},
    {"fine_bound", inversion_fine_bound, METH_VARARGS, "Refine a single interval score bound."},
    {"prepare_crossings", inversion_prepare_crossings, METH_VARARGS, "Attach bin tables in parent layout order."},
    {"crossing_bound", inversion_crossing_bound, METH_VARARGS, "Bound a reversal using its crossing bin pairs."},
    {"ordered_sums", inversion_ordered_sums, METH_VARARGS, "Probe compatibility with NumPy's pairwise sum."},
    {"graph_reversals", inversion_graph_reversals, METH_VARARGS, "Score reversal endpoint graphs in reference order."},
    {"input_hash_strings", inversion_hash_strings, METH_VARARGS, "Hash Arrow strings with exact BLAKE2b-64 molecule IDs."},
    {"input_map_points", inversion_map_points, METH_VARARGS, "Map contact endpoints through checked interval buffers."},
    {"input_partition_ids", inversion_partition_ids, METH_VARARGS, "Partition molecule IDs by their high bits."},
    {"input_radix_count", inversion_radix_count, METH_VARARGS, "Sort a molecule bucket and count exact multiplicities."},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_native", "Exact inversion score kernel.", -1, methods
};

PyMODINIT_FUNC PyInit__native(void)
{
    return PyModule_Create(&module);
}
