# Author: Michel Sanner, PhD. Copyright (c) 2026.
"""What the checkboxes, altloc radios, charges and menus do to the atoms."""
import os

from common import (CHECKED, LIG, PARTIAL, REC, UNCHECKED, check, find, origins,
                    read, session, set_state)


def _flags(sel):
    return (bool(sel.getFlags('receptor').any()), bool(sel.getFlags('receptor').all()),
            bool(sel.getFlags('ligand').any()), bool(sel.getFlags('ligand').all()))


def test_receptor_and_ligand_are_exclusive():
    s = session('1a3r.pdb', 'excl')
    t = s.tree()
    res = find(t, kind='residue', parent='protein')[5]
    cat = res.parent
    check(res.check_state(REC) == CHECKED and cat.check_state(REC) == CHECKED)
    s.click(res.id, 'lig')
    check(res.check_state(LIG) == CHECKED and res.check_state(REC) == UNCHECKED)
    check(_flags(res.sel) == (False, False, True, True), _flags(res.sel))
    check(cat.check_state(REC) == PARTIAL and cat.check_state(LIG) == PARTIAL)
    s.click(res.id, 'rec')
    check(res.check_state(REC) == CHECKED and res.check_state(LIG) == UNCHECKED)
    check(_flags(res.sel) == (True, True, False, False), _flags(res.sel))
    check(cat.check_state(REC) == CHECKED)


def test_category_click_applies_to_every_residue():
    s = session('1a3r.pdb', 'cat')
    cat = find(s.tree(), label='protein', kind='category')[0]
    s.click(cat.id, 'rec')
    check(cat.check_state(REC) == UNCHECKED)
    check(all(c.check_state(REC) == UNCHECKED for c in cat.children))
    check(cat.sel.select('receptor') is None)
    check(s.buttons()['receptor'])      # the other chains are still receptor
    s.click(cat.id, 'rec')
    check(all(c.check_state(REC) == CHECKED for c in cat.children))
    check(bool(cat.sel.getFlags('receptor').all()))


def test_partial_category_click_checks_all():
    s = session('1a3r.pdb', 'partial')
    cat = find(s.tree(), label='protein', kind='category')[0]
    s.click(cat.children[0].id, 'rec')
    check(cat.check_state(REC) == PARTIAL)
    s.click(cat.id, 'rec')          # Qt: partial -> checked
    check(cat.check_state(REC) == CHECKED)
    check(bool(cat.sel.getFlags('receptor').all()))


def test_altloc_choice_moves_the_flags_and_follows_tabs():
    s = session('6ggd.pdb', 'alt')
    t = s.tree()
    ser = find(t, key='A:SER:166:_')[0]
    B = ser.sel.select('altloc B')
    A = ser.sel.select('altloc A')
    check(bool(B.getFlags('receptor').all()) and not A.getFlags('receptor').any())
    # _altlocsRes lists the letters in an order that varies between runs
    # (set iteration); the default is the most populated one, B (0.58)
    check(ser.altloc['alts'][ser.altloc['current']] == 'B', ser.altloc)
    iA = ser.altloc['alts'].index('A')
    s.altloc(ser.id, iA)                                  # choose A
    check(bool(A.getFlags('receptor').all()) and not B.getFlags('receptor').any())
    check(s.profile._altlocsRes['A:SER:166:_'][0] == iA)
    s.switch('ASU')                                       # same residue, other tab
    ser2 = find(s.tree(), key='A:SER:166:_')[0]
    check(ser2.altloc['current'] == iA, ser2.altloc)
    A2, B2 = ser2.sel.select('altloc A'), ser2.sel.select('altloc B')
    check(bool(A2.getFlags('receptor').all()) and not B2.getFlags('receptor').any())
    d = s.save('receptor')
    path = os.path.join(s.folder, 'save_%03d_rec' % d['save'], d['files'][0]['name'])
    check(b'REMARK 850 AGFR altlocs A:SER:166:_ @A (0.42)' in read(path))


def test_edited_manual_charge_is_written():
    s = session('6ggd.pdb', 'charge')
    zn = [n for n in find(s.tree(), parent='manual charges') if n.key.startswith('A:ZN')][0]
    set_state(s, zn, REC, CHECKED)
    s.charge(zn.id, 1.5)
    d = s.save('receptor')
    path = os.path.join(s.folder, 'save_%03d_rec' % d['save'], d['files'][0]['name'])
    lines = [l for l in read(path).decode().splitlines()
             if l.startswith(('ATOM', 'HETATM')) and l[17:20] == ' ZN' and l[21] == 'A']
    check(len(lines) == 1, lines)
    check(float(lines[0][70:76]) == 1.5, lines[0])
    check(s.saves[-1]['charges'] == {zn.key: 1.5}, s.saves[-1]['charges'])


def test_sidechain_as_is_is_not_completed():
    s = session('6ggd.pdb', 'asis')
    lys = find(s.tree(), key='A:LYS:120:_')[0]
    s.sidechain(lys.id, 'asis')
    check('use as is missing:' in lys.label, lys.label)
    d = s.save('receptor')
    text = read(os.path.join(s.folder, 'save_%03d_rec' % d['save'], d['files'][0]['name'])).decode()
    check('side chain completed A:LYS:120:_' not in text)
    check('side chain completed A:ARG:209:_' in text)
    names = set(l[12:16].strip() for l in text.splitlines()
                if l.startswith('ATOM') and l[21] == 'A' and l[22:26].strip() == '120')
    check('NZ' not in names and 'CB' in names, names)


def test_mutation_after_save_is_honoured():
    """AGFRgui did not invalidate the processed BM on a mutation."""
    s = session('1a3r.pdb', 'mut_after')
    s.save('receptor')
    n = find(s.tree(), key='L:LEU:27:C')[0]
    s.mutate(n.id, 'ALA')
    check(n.label == "LEU'27 -> ALA", n.label)
    d = s.save('receptor')
    text = read(os.path.join(s.folder, 'save_%03d_rec' % d['save'], d['files'][0]['name'])).decode()
    check('REMARK 850 AGFR mutation L:LEU:27:C -> ALA' in text)
    s.mutate(n.id, 'Base Res: LEU')
    check(n.label == "LEU'27C", n.label)
    check('L:LEU:27:C' not in s.profile._resToMutate)


def test_session_record():
    import json
    s = session('1a3r.pdb', 'record')
    n = find(s.tree(), kind='residue', parent='protein')[0]
    s.click(n.id, 'lig')
    s.save('receptor')
    rec = json.load(open(os.path.join(s.folder, 'session.json')))
    check(rec['input']['name'] == '1a3r.pdb' and len(rec['input']['md5']) == 32)
    env = rec['environment']
    check((env['molkit2_dist'] or '').startswith(('molkit2-', 'sanlab_molkit2-')), env)
    # AGFR's code is recorded under the package it was in, and only there. From
    # adfr 0.0.26 that is the AGFR package (sanlab_agfr-<v>) and ADFR ran nothing;
    # before, in the ADCP 1.1 suite (adfr-0.0.24) or sanlab_adfr 0.0.25, it was
    # inside ADFR.
    if env['agfr_package'] is not None:
        check((env['agfr_dist'] or '').startswith('sanlab_agfr-'), env)
        check(set(env['agfr_md5']) >= {'runAGFR.py', 'recFromPDB.py', 'pdbqt.py'},
              env['agfr_md5'])
        check(env['adfr_package'] is None and env['adfr_dist'] is None
              and env['adfr_md5'] is None, env)
    else:
        check((env['adfr_dist'] or '').startswith(('adfr-', 'sanlab_adfr-')), env)
        check(set(env['adfr_md5']) >= {'utils/runAGFR.py', 'recFromPDB.py'}, env)
        check(env['agfr_dist'] is None and env['agfr_md5'] is None, env)
    check([e['what'] for e in rec['events']] == ['check'], rec['events'])
    check(rec['saves'][0]['files'][0]['name'] == '1a3r_rec.pdbqt')


def test_receptor_records_its_biomolecule():
    """REMARK 850 AGFR biomolecule: the tab, its ASU chains, and the number of
    copies when the assembly is built by symmetry."""
    def header(s, tab):
        s.switch(tab)
        d = s.save('receptor')
        path = os.path.join(s.folder, 'save_%03d_rec' % d['save'], d['files'][0]['name'])
        return [l for l in read(path).decode().splitlines() if l.startswith('REMARK 850 AGFR')]
    s = session('6ggd.pdb', 'biomol_6ggd')
    for tab, want in (('ASU', 'ASU: chains A B'), ('Biomol 2', 'Biomol 2: chains B')):
        h = header(s, tab)
        check(h[1].startswith('REMARK 850 AGFR source') and
              h[2] == 'REMARK 850 AGFR biomolecule ' + want, (tab, h[:3]))
    s = session('1h6w.pdb', 'biomol_1h6w')
    h = header(s, 'Biomol 1')            # chains A and B, generated three times
    check(h[2] == 'REMARK 850 AGFR biomolecule Biomol 1: chains A B, 3 copies', h[:3])
    rec = s.saves[-1]
    check(rec['tab'] == 'Biomol 1', rec['tab'])


def test_ligand_records_its_biomolecule():
    """Every ligand file carries the same biomolecule line, after its own
    "REMARK 850 source" line: here two fragments (the EYB of each chain of the
    6GGD ASU), so two numbered files."""
    s = session('6ggd.pdb', 'biomol_lig')
    s.switch('ASU')
    for key in ('A:EYB:402:_', 'B:EYB:402:_'):
        set_state(s, find(s.tree(), key=key)[0], LIG, CHECKED)
    d = s.save('ligand')
    names = [f['name'] for f in d['files']]
    check(names == ['6ggd_lig_001.pdbqt', '6ggd_lig_002.pdbqt'], names)
    for name in names:
        lines = read(os.path.join(s.folder, 'save_%03d_lig' % d['save'], name)).decode().splitlines()
        i = [k for k, l in enumerate(lines) if 'biomolecule' in l]
        check(len(i) == 1 and lines[i[0]] == 'REMARK 850 AGFR biomolecule ASU: chains A B', (name, lines[:4]))
        check(lines[i[0] - 1].startswith('REMARK 850 source'), (name, lines[:4]))
        check(lines[i[0] + 1].startswith('REMARK 850 AGFR ligand from '), (name, lines[:5]))
    # each file names the EYB it was made from, its chain included
    found = sorted(o for name in names for o in
                   origins(read(os.path.join(s.folder, 'save_%03d_lig' % d['save'], name))))
    check(found == ['A:EYB:402:_', 'B:EYB:402:_'], found)


def test_modified_residue_menu():
    """The mutate menu of a modified residue starts with its parent residue
    (MODRES). It raised AttributeError: it read profile._modifiedRes, which
    nothing builds. Choosing the parent writes it; choosing the residue
    itself undoes that."""
    s = session('5fq2.pdb', 'modmenu')
    mlz = find(s.tree(), parent='modified', key='B:MLZ:505:_')[0]
    o = s.mutate_options(mlz.id)
    check(o['names'][0] == 'Base Res: LYS' and 'MLZ' not in o['names'], o['names'][:3])
    s.mutate(mlz.id, 'Base Res: LYS')
    check(' -> LYS' in mlz.label, mlz.label)
    check(s.mutate_options(mlz.id)['names'][:2] == ['MLZ', 'Base Res: LYS'], 'undo offered')
    d = s.save('receptor')
    rec = read(os.path.join(s.folder, 'save_%03d_rec' % d['save'], d['files'][0]['name']))
    b505 = [l for l in rec.decode().splitlines() if l.startswith(('ATOM', 'HETATM'))
            and l[21] == 'B' and l[22:26] == ' 505']
    check(b505 and all(l[17:20] == 'LYS' for l in b505), 'B 505 written as LYS')
    s.mutate(mlz.id, 'MLZ')
    check(mlz.label == "MLZ'505" and mlz.key not in s.profile._resToMutate, mlz.label)


def test_clicking_a_chain_focuses_on_that_chain():
    """A chain row is a bare Node: tree.build never gives it a `sel`, so
    focus_indices returned nothing, the viewer highlighted nothing and the
    camera never moved. Clicking a chain looked like a dead widget.

    The indices must be that chain's atoms and nobody else's -- a fallback
    that returned the whole structure would move the camera and still be
    wrong.
    """
    from adapt import flags

    s = session('1a3r.pdb', 'chainfocus')
    t = s.tree()
    chains = [r for r in t.roots if r.kind == 'chain']
    check(len(chains) > 1, 'need a multi-chain entry to tell chains apart')

    seen = set()
    for root in chains:
        got = s.focus(root.id)['indices']
        check(len(got) > 0, 'chain %s focuses on nothing' % root.label)
        chids = set(t._ag[i].getChid() for i in got)
        check(chids == {root.label}, (root.label, sorted(chids)))
        check(not (seen & set(got)), 'chains overlap')
        seen |= set(got)

    # A residue still focuses on itself, not on everything above it.
    res = find(t, kind='residue', parent='protein')[3]
    check(set(s.focus(res.id)['indices']) == set(flags.focus_indices(res)))
    check(len(s.focus(res.id)['indices']) < len(seen))


def test_dist_names_the_wheel_that_installed_the_package():
    """env._dist finds sanlab_<name> dist-infos (the 3.10+ wheels) as well as
    <name> ones (the ADCP 1.1 suite). When both are present, the one whose
    RECORD lists the package's __init__.py wins, whichever sorts last."""
    from adapt import env
    from common import outdir

    def site(name, dists):
        d = outdir(name)
        os.makedirs(os.path.join(d, 'ADFR'), exist_ok=True)
        open(os.path.join(d, 'ADFR', '__init__.py'), 'w').close()
        for dist, owns in dists:
            os.makedirs(os.path.join(d, dist), exist_ok=True)
            with open(os.path.join(d, dist, 'RECORD'), 'w') as fh:
                fh.write('ADFR/__init__.py,sha256=x,0\n' if owns else 'other/x.py,,\n')
        return os.path.join(d, 'ADFR')

    pkg = site('dist_py3', [('sanlab_adfr-0.0.25.post1.dist-info', True)])
    check(env._dist(pkg, 'adfr') == 'sanlab_adfr-0.0.25.post1', env._dist(pkg, 'adfr'))
    pkg = site('dist_py37', [('adfr-0.0.24.dist-info', True)])
    check(env._dist(pkg, 'adfr') == 'adfr-0.0.24', env._dist(pkg, 'adfr'))
    # a stale adfr-0.0.9 left behind sorts after sanlab_..., but did not install ADFR/
    pkg = site('dist_both', [('sanlab_adfr-0.0.25.post1.dist-info', True),
                             ('adfr-0.0.9.dist-info', False)])
    check(env._dist(pkg, 'adfr') == 'sanlab_adfr-0.0.25.post1', env._dist(pkg, 'adfr'))
    # adfrcc is another distribution, not a version of adfr (with no adfr
    # dist-info, _dist falls through to `git describe`, so only say what it is not)
    pkg = site('dist_cc', [('sanlab_adfrcc-0.0.2.dist-info', False)])
    check('adfrcc' not in (env._dist(pkg, 'adfr') or ''), env._dist(pkg, 'adfr'))
