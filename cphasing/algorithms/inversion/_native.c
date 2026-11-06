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
    double step;
} ScoreContext;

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
    PyObject *capsule = PyCapsule_New(context, CONTEXT_NAME, destroy_context);
    if (!capsule)
        goto error;
    return capsule;
error:
    free_context(context);
    return NULL;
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
    for (Py_ssize_t k = 0; k < context->size; ++k) {
        double value = old_values[k];
        if (inside[owner_a[k]] != inside[owner_b[k]]) {
            double distance = fabs(p[ca[k]] - p[cb[k]]) / context->step;
            Py_ssize_t ix = distance >= context->nf ? context->nf - 1 : (Py_ssize_t)distance;
            value = counts[k] * logf[ix] - exposure[k] * f[ix];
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
