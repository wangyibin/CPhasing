#ifndef CPHASING_INVERSION_INPUT_H
#define CPHASING_INVERSION_INPUT_H
#include <Python.h>

PyObject *inversion_hash_strings(PyObject *self, PyObject *args);
PyObject *inversion_map_points(PyObject *self, PyObject *args);
PyObject *inversion_partition_ids(PyObject *self, PyObject *args);
PyObject *inversion_radix_count(PyObject *self, PyObject *args);
#endif
