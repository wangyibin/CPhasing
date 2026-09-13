#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
Helpers for interpreting identity from PAF alignment records.
"""

import math


def _optional_float(fields, prefix):
    """Return a finite PAF optional-tag value, or ``None`` when unavailable."""
    for field in fields[12:]:
        if not field.startswith(prefix):
            continue
        try:
            value = float(field[len(prefix):])
        except ValueError:
            continue
        if math.isfinite(value) and 0.0 <= value <= 1.0:
            return value
    return None


def paf_identity(fields):
    """Return the best available identity estimate for one PAF record.

    wfmash emits ``id:f:`` as an explicit identity.  Minigraph without
    base-level alignment emits ``dv:f:`` (sequence divergence), for which
    ``1 - dv`` is the appropriate approximate identity.  Standard PAF files
    without either tag fall back to the mandatory match/block-length fields.
    """
    identity = _optional_float(fields, "id:f:")
    if identity is not None:
        return identity

    divergence = _optional_float(fields, "dv:f:")
    if divergence is not None:
        return 1.0 - divergence

    try:
        matches = int(fields[9])
        block_length = int(fields[10])
    except (IndexError, ValueError):
        return None
    if block_length <= 0:
        return None
    return matches / block_length


def read_paf_identities(path):
    """Read one identity estimate for every non-comment PAF record in ``path``."""
    identities = []
    with open(path) as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 12:
                continue
            identities.append(paf_identity(fields))
    return identities
