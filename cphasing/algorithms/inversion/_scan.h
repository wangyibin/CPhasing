#ifndef CPHASING_INVERSION_SCAN_H
#define CPHASING_INVERSION_SCAN_H
#include <Python.h>

PyObject *inversion_prepare_bounds(PyObject *self, PyObject *args);
PyObject *inversion_reversal_bounds(PyObject *self, PyObject *args);
PyObject *inversion_fine_bound(PyObject *self, PyObject *args);
PyObject *inversion_prepare_crossings(PyObject *self, PyObject *args);
PyObject *inversion_crossing_bound(PyObject *self, PyObject *args);
PyObject *inversion_ordered_sums(PyObject *self, PyObject *args);
PyObject *inversion_graph_reversals(PyObject *self, PyObject *args);
#endif
