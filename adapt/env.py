# Author: Michel Sanner, PhD. Copyright (c) 2026.
"""The AGFR installation this tool drives, and what it records about it.

The computation is AGFR's own (the AGFRgui code paths): the AGFR package from
adfr 0.0.26 on, or the copy inside ADFR in the ADCP distribution's Python (the
`adcpsuite` env, Python 3.7); see agfr.py. This module must be imported before
any AGFR module is used, because AGFR finds `reduce` through $ADS_ROOT
(MakeGrids.py:findBinary), which the agfr/agfrgui launcher scripts export and a
bare `python` does not.
"""
import glob
import hashlib
import os
import subprocess
import sys

# the launcher scripts compute ADS_ROOT as <bin>/.. of the interpreter
ADS_ROOT = os.path.realpath(os.path.join(os.path.dirname(sys.executable), '..'))
os.environ.setdefault('ADS_ROOT', ADS_ROOT)
os.environ.setdefault('PYTHONNOUSERSITE', 'disable')

# the source files whose md5 identifies the computation that ran: AGFR's, in
# the AGFR package (adfr 0.0.26 and later) or inside ADFR (before), and MolKit2's
_TRACKED = ('utils/runAGFR.py', 'recFromPDB.py', 'utils/ADprep.py',
            'GUI/pdbAnalyser.py', '__init__.py')
_TRACKED_AGFR = ('runAGFR.py', 'recFromPDB.py', 'ADprep.py', 'pdbqt.py', '__init__.py')
_TRACKED_MOLKIT2 = ('openBabelInterface.py', 'AARotamer.py', 'molecule.py')


def _md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def check():
    """Names of what is missing for the PDB panel to work; empty when ready."""
    from . import agfr
    missing = []
    try:
        recFromPDB = agfr.module('recFromPDB')
        pdbqt = agfr.module('pdbqt')
    except ImportError:
        missing.append('AGFR (pip install sanlab_agfr, or run with the adcpsuite python)')
    else:
        name, pkg = agfr.package()
        if not (hasattr(recFromPDB.PDBProfiler, 'chooseAltloc')
                and hasattr(recFromPDB.PDBProfiler, 'completeSidechain')
                and hasattr(recFromPDB, 'ccdIonCharge')):
            missing.append('ADFR 0.0.24 or later (this one, %s, predates the fixes '
                           'ADapt relies on)' % _dist(pkg, name))
        elif '%6.3f %-2s' not in getattr(pdbqt, 'PDBQT_FMT', ''):
            # up to 0.0.23 the charge was %5.2f in columns 71-75, after the segment name
            missing.append('ADFR 0.0.24 or later (this one, %s, writes PDBQT charges '
                           'that Vina cannot read)' % _dist(pkg, name))
    reduce_bin = os.path.join(os.environ['ADS_ROOT'], 'bin', 'reduce')
    if not os.access(reduce_bin, os.X_OK):
        missing.append('reduce (%s)' % reduce_bin)
    if not os.path.isfile(reduce_bin + '_wwPDB_het_dict.txt'):
        missing.append('reduce het dictionary (%s_wwPDB_het_dict.txt)' % reduce_bin)
    return missing


def _git(path, *args):
    """Output of `git -C path args`, or None (not a checkout, no git)."""
    try:
        out = subprocess.run(['git', '--no-optional-locks', '-C', path] + list(args),
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                             universal_newlines=True)
    except OSError:
        return None
    return out.stdout.strip() if out.returncode == 0 else None


def _records(dist_info, path):
    """Whether the RECORD of `dist_info` lists `path` (it installed that file)."""
    try:
        with open(os.path.join(dist_info, 'RECORD')) as fh:
            return any(line.split(',', 1)[0] == path for line in fh)
    except OSError:
        return False


def _dist(pkg, name):
    """The installed distribution of package folder `pkg` ('adfr-0.0.24', or
    'sanlab_adfr-0.0.25.post1' from the Sanner lab's Python 3.10+ index), or,
    for a source checkout used in development (ADAPT_DEV_PATH), its git
    revision ('adfr-v0.0.22-3-g1a2b3c4-dirty (source)').

    The 3.10+ wheels are named sanlab_<name> (sanlab_adfr still imports ADFR).
    Looking only for <name>-*.dist-info recorded None for every one of them, so
    a session no longer said which ADFR wrote its receptor. When several are
    present, the one whose RECORD lists this package's __init__.py is the one
    that installed these files."""
    site = os.path.dirname(pkg)
    dist = sorted(glob.glob(os.path.join(site, name + '-*.dist-info')) +
                  glob.glob(os.path.join(site, 'sanlab_' + name + '-*.dist-info')))
    owner = [d for d in dist
             if _records(d, os.path.basename(pkg) + '/__init__.py')]
    if owner or dist:
        return os.path.basename((owner or dist)[-1])[:-len('.dist-info')]
    rev = _git(os.path.realpath(pkg), 'describe', '--tags', '--always', '--dirty')
    return '%s-%s (source)' % (name, rev) if rev else None


def _sums(pkg, files):
    return {f: _md5(os.path.join(pkg, f)) for f in files
            if os.path.isfile(os.path.join(pkg, f))}


def _snapshot_commit():
    """The commit `git archive` stamped into adapt/_build.py, or None in a git
    checkout (where the placeholders are not expanded)."""
    from . import _build
    c = getattr(_build, 'COMMIT', '')
    return None if not c or c.startswith('$Format') else c


def provenance():
    """What produced a file: interpreter, AGFR and MolKit2 versions, and the
    md5 of their sources that do the work, so any output can be tied to its
    code.

    AGFR's code is recorded under the package it was in, and the other three
    keys are None. agfr_* None: AGFR was inside ADFR (adfr 0.0.25 and earlier,
    the adcpsuite 3.7 env) and adfr_* says which. adfr_* None: AGFR was its own
    package (adfr 0.0.26 and later) and ADapt ran no ADFR code -- whether an
    ADFR was installed beside it is not recorded, because nothing of it ran.
    A record made before ADapt 0.1.3 has no agfr_* keys: AGFR was inside ADFR.
    """
    import MolKit2
    from . import agfr as _agfr
    name, pkg = _agfr.package()
    adfr = pkg if name == 'adfr' else None
    agfr = pkg if name == 'agfr' else None
    mk2 = os.path.dirname(os.path.abspath(MolKit2.__file__))
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    # git only speaks for ADapt when ADapt's folder is the top of a checkout:
    # a snapshot unpacked inside some other repository must not report that
    # repository's commit
    top = _git(here, 'rev-parse', '--show-toplevel')
    checkout = top is not None and os.path.realpath(top) == os.path.realpath(here)
    status = _git(here, 'status', '--porcelain') if checkout else None
    commit = _git(here, 'rev-parse', 'HEAD') if checkout else None
    snapshot = None if commit else _snapshot_commit()
    return {
        'python': sys.version.split()[0],
        'executable': sys.executable,
        'ADS_ROOT': os.environ.get('ADS_ROOT'),
        'adfr_package': adfr,
        'adfr_dist': _dist(adfr, 'adfr') if adfr else None,
        'adfr_md5': _sums(adfr, _TRACKED) if adfr else None,
        'agfr_package': agfr,
        'agfr_dist': _dist(agfr, 'agfr') if agfr else None,
        'agfr_md5': _sums(agfr, _TRACKED_AGFR) if agfr else None,
        'molkit2_package': mk2,
        'molkit2_dist': _dist(mk2, 'molkit2'),
        'molkit2_md5': _sums(mk2, _TRACKED_MOLKIT2),
        'adapt_commit': commit or snapshot,
        # a snapshot (git archive) cannot say whether it was edited after unpacking
        'adapt_source': 'git' if commit else ('snapshot' if snapshot else None),
        'adapt_dirty': None if status is None else status != '',
    }
