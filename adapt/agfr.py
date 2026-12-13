# Author: Michel Sanner, PhD. Copyright (c) 2026.
"""Where the AGFR code ADapt drives lives, decided in one place.

ADapt's computation is AGFR's: runAGFR, its option parser, recFromPDB's
PDBProfiler, ADprep and the PDBQT writer. Until adfr 0.0.25 all of it was
inside the ADFR package. From adfr 0.0.26 (the Sanner lab's Python 3.10+
index) it is the AGFR package, which does not depend on ADFR, and the old
module names are gone, not forwarded.

ADapt runs against both. A sanlab_adapt wheel requires sanlab_agfr; a
checkout started with bin/adapt in the ADCP 1.1 distribution's adcpsuite env
(Python 3.7, ADFR 0.0.24) has AGFR inside ADFR. Every other module takes
these modules from here, so nothing else needs to know which it is.

Imports stay lazy, as they were: env.check() must be able to report a missing
AGFR rather than fail importing it, and env must set ADS_ROOT before any of
this code looks for reduce.
"""
import importlib
import importlib.util
import os

# AGFR's module -> where it was inside ADFR (adfr 0.0.25 and earlier)
_INSIDE_ADFR = {
    'runAGFR': 'ADFR.utils.runAGFR',
    'optParser': 'ADFR.utils.optParser',
    'recFromPDB': 'ADFR.recFromPDB',
    'ADprep': 'ADFR.utils.ADprep',
    'pdbqt': 'ADFR',                    # PDBQT_FMT, PDBQTlinesForAtoms
    'tests.defaultkw': 'ADFR.tests.defaultkw',
}


def split():
    """True where AGFR is its own package (adfr 0.0.26 and later). Where both
    are installed -- agfr 0.0.26 beside an adfr that still carries its own
    copy -- AGFR's is the one used."""
    return importlib.util.find_spec('AGFR') is not None


def module(name):
    """AGFR's module `name` (a key of _INSIDE_ADFR), wherever it lives."""
    return importlib.import_module('AGFR.' + name if split() else _INSIDE_ADFR[name])


def package():
    """(name, folder) of the package AGFR's code is in: ('agfr', .../AGFR), or
    ('adfr', .../ADFR) where AGFR is inside ADFR."""
    name = 'AGFR' if split() else 'ADFR'
    m = importlib.import_module(name)
    return name.lower(), os.path.dirname(os.path.abspath(m.__file__))
