#!/usr/bin/env python3
"""Geometric comparison of failed validation tests with their references.

For each failed test, the test is run again and every testT / testA call is
compared with its reference geometrically instead of index by index:
- nodes are paired with their nearest neighbour in the reference
  (tolerance: 1e-5 of the bounding box diagonal of the reference);
- elements (and NGON faces) are compared as sets of paired nodes;
- node and center fields are compared after this permutation.
This tells a mesh that is only numbered differently, or whose fields drift
by a few float roundings, from a mesh that is really different.

Usage, from $CASSIOPEE/Cassiopee with the environment of the build to judge
loaded (for instance ELSAPROD=<prod>_r4) and the references in Data_<prod>:
    python3 SinglePrecision_compare.py <session log of validCassiopee | file with one Module/test.py per line | Module/test.py ...> [-o report.md] [-j 4]
Output: a Markdown report (default r4compare_report.md), a CSV file and the
raw results (.json; --report <file.json> rebuilds the report from them).
Options: -j <n> tests run at the same time (default 4), --timeout <s> per test.
"""
import sys, os, json, subprocess, re, time

TAG = 'R4COMPARE '
GEOM_TOL = 1.e-5       # node pairing tolerance, relative to the bbox diagonal
FIELD_ATOL = 1.e-5     # field tolerances, as in KCore.test for r4
FIELD_RTOL = 1.e-5
DRIFT = 1.e-2          # below this relative field difference, the change is a drift

# Verdicts, from the most to the least benign
ORDER = ['SAME_MESH', 'SAME_MESH_RENUMBERED', 'SAME_MESH_FIELD_DRIFT',
         'SAME_MESH_FIELDS_DIFFER', 'DIFFERENT_CONNECTIVITY', 'DIFFERENT_NODES',
         'DIFFERENT_SIZE', 'DIFFERENT_ZONES', 'NOT_JUDGED', 'NO_COMPARISON',
         'ERROR', 'TIMEOUT']
MEANING = {
    'SAME_MESH': 'coordinates, connectivity and fields identical within tolerance: the DIFF of validCassiopee is elsewhere (boundary conditions, grid connectivity, other nodes) or below 1e-5 of the diagonal',
    'SAME_MESH_RENUMBERED': 'same nodes and elements, numbered differently; fields within tolerance after renumbering',
    'SAME_MESH_FIELD_DRIFT': 'same mesh (maybe renumbered); a field differs by less than 1e-2 (relative)',
    'SAME_MESH_FIELDS_DIFFER': 'same mesh (maybe renumbered); a field differs by more than 1e-2 (relative)',
    'DIFFERENT_CONNECTIVITY': 'same nodes, but some elements differ',
    'DIFFERENT_NODES': 'same number of nodes, but some nodes have no counterpart in the reference',
    'DIFFERENT_SIZE': 'different number of nodes or elements',
    'DIFFERENT_ZONES': 'different number of zones',
    'NOT_JUDGED': 'only object or file comparisons (testO, testF), or zones the script does not handle',
    'NO_COMPARISON': 'the test made no comparison with a reference (it failed before, see the error)',
    'ERROR': 'the comparison script failed',
    'TIMEOUT': 'the test did not finish in time'}

#==============================================================================
# Worker: runs one test with the comparison hooked into KCore.test
#==============================================================================
def worker(testFile):
    import numpy, runpy
    import KCore.test as test
    import Converter as C
    import Converter.PyTree as CP
    import Converter.Internal as I

    def refPath(number, reference, kind):
        if reference: return reference
        fileName = os.path.splitext(os.path.basename(sys.argv[0]))[0]
        dirName = os.path.dirname(sys.argv[0])
        if dirName == '': return '%s/%s.ref%d'%(test.DATA, fileName, number)
        return '%s/%s/%s.ref%d'%(dirName, test.DATA, fileName, number)

    def emit(d):
        print(TAG+json.dumps(d), flush=True)

    def coordPos(vars):
        for names in (['x','y','z'], ['CoordinateX','CoordinateY','CoordinateZ']):
            if all(n in vars for n in names): return [vars.index(n) for n in names]
        return None

    def ngonParse(cn):
        cn = numpy.asarray(cn).ravel()
        nf = int(cn[0]); sf = int(cn[1]); p = 2; faces = []
        for _ in range(nf):
            n = int(cn[p]); faces.append(cn[p+1:p+1+n]); p += n+1
        p = 2+sf; ne = int(cn[p]); p += 2; elts = []
        for _ in range(ne):
            n = int(cn[p]); elts.append(cn[p+1:p+1+n]); p += n+1
        return faces, elts

    def eltKeys(a, perm=None):
        """Elements as sorted tuples of (paired) node indices, in element order."""
        cn = a[2]; et = a[3]
        mp = (lambda v: v) if perm is None else (lambda v: perm[v])
        if et == 'NGON':
            faces, elts = ngonParse(cn)
            fk = [tuple(sorted(mp(numpy.asarray(f, dtype=numpy.int64)-1).tolist())) for f in faces]
            ek = [tuple(sorted(fk[int(j)-1] for j in e)) for e in elts]
            return ek, len(fk)
        cn = numpy.asarray(cn)
        if cn.ndim == 1: cn = cn.reshape(1, -1)
        ek = [tuple(sorted(mp(cn[:,e].astype(numpy.int64)-1).tolist())) for e in range(cn.shape[1])]
        return ek, None

    def nelts(a):
        if len(a) == 5: return max(a[2]-1,1)*max(a[3]-1,1)*max(a[4]-1,1)
        if a[3] == 'NGON': return len(ngonParse(a[2])[1])
        cn = numpy.asarray(a[2]); return cn.shape[1] if cn.ndim == 2 else 1

    def compareArrays(cur, ref, cen=None, cenRef=None):
        """Compare two arrays (and optional center arrays) geometrically."""
        r = {}
        if len(cur) < 4 or len(ref) < 4:
            r.update(verdict='NOT_JUDGED', note='zone without coordinates or fields'); return r
        vc = cur[0].split(','); vr = ref[0].split(',')
        fc = numpy.asarray(cur[1], dtype=numpy.float64); fr = numpy.asarray(ref[1], dtype=numpy.float64)
        structured = len(cur) == 5
        if structured != (len(ref) == 5): r.update(verdict='DIFFERENT_CONNECTIVITY', note='structured against unstructured'); return r
        if not structured and cur[3] != ref[3]: r.update(verdict='DIFFERENT_CONNECTIVITY', note='element types %s / %s'%(cur[3], ref[3])); return r
        r['npts'] = [fc.shape[1], fr.shape[1]]
        try: r['nelts'] = [nelts(cur), nelts(ref)]
        except Exception: r['nelts'] = None
        pc = coordPos(vc); pr = coordPos(vr)
        if pc is None or pr is None or fr.shape[1] == 0 or fc.shape[1] == 0:
            same = fc.shape == fr.shape
            if not same: r.update(verdict='DIFFERENT_SIZE'); return r
            d = numpy.abs(fc-fr)
            r['note'] = 'no coordinates, fields compared in order'
            if d.size == 0 or (d <= FIELD_ATOL+FIELD_RTOL*numpy.abs(fr)).all(): r['verdict'] = 'SAME_MESH'; return r
            k = numpy.unravel_index(int(d.argmax()), d.shape)
            rel = float(d[k]/max(abs(fr[k]), 1.))
            r.update(maxFieldDiff=float(d[k]), maxFieldRelDiff=rel, field=vc[k[0]] if k[0] < len(vc) else '?')
            r['verdict'] = 'SAME_MESH_FIELD_DRIFT' if rel < DRIFT else 'SAME_MESH_FIELDS_DIFFER'
            return r
        xc = fc[pc]; xr = fr[pr]
        diag = float(numpy.linalg.norm(xr.max(axis=1)-xr.min(axis=1))) or 1.
        tol = GEOM_TOL*diag
        def coordArray(x): return ['x,y,z', numpy.ascontiguousarray(x, dtype=I.E_NpyFloat), x.shape[1], 1, 1]
        hook = C.createHook(coordArray(xr), 'nodes')
        idx, dist = C.nearestNodes(hook, coordArray(xc)); C.freeHook(hook)
        idx = numpy.asarray(idx, dtype=numpy.int64)-1; dist = numpy.asarray(dist, dtype=numpy.float64)
        hook = C.createHook(coordArray(xc), 'nodes')
        idx2, dist2 = C.nearestNodes(hook, coordArray(xr)); C.freeHook(hook)
        dist2 = numpy.asarray(dist2, dtype=numpy.float64)
        r['curNodesPaired'] = round(float((dist <= tol).mean()), 4)
        r['refNodesPaired'] = round(float((dist2 <= tol).mean()), 4)
        r['maxNodeDist'] = float(max(dist.max(), dist2.max())/diag)
        if fc.shape[1] != fr.shape[1] or (r['nelts'] and r['nelts'][0] != r['nelts'][1]):
            r['verdict'] = 'DIFFERENT_SIZE'; return r
        # same order first (meshes with coincident nodes, as the seam of a
        # structured cylinder, cannot be paired one to one by the nearest node)
        if numpy.sqrt(((xc-xr)**2).sum(axis=0)).max() <= tol:
            idx = numpy.arange(xc.shape[1])
        elif not ((dist <= tol).all() and len(numpy.unique(idx)) == len(idx)):
            r['verdict'] = 'DIFFERENT_NODES'; return r
        perm = idx  # current node i is reference node perm[i]
        renumbered = not numpy.array_equal(perm, numpy.arange(len(perm)))
        eperm = None
        if structured:
            if cur[2:5] != ref[2:5]: r.update(verdict='DIFFERENT_CONNECTIVITY', note='dimensions %s / %s'%(cur[2:5], ref[2:5])); return r
        elif cur[3].endswith('*'):
            pass # array at centers: its connectivity refers to the nodes of another mesh
        else:
            if cur[3] != 'NGON' and numpy.asarray(cur[2]).size and int(numpy.asarray(cur[2]).max()) > len(perm):
                r.update(verdict='DIFFERENT_CONNECTIVITY', note='connectivity refers to %d nodes, the zone has %d'%(int(numpy.asarray(cur[2]).max()), len(perm))); return r
            kc, nfc = eltKeys(cur, perm); kr, nfr = eltKeys(ref)
            if sorted(kc) != sorted(kr):
                sc = set(kc); sr = set(kr)
                r.update(verdict='DIFFERENT_CONNECTIVITY', eltsOnlyInCurrent=len(sc-sr), eltsOnlyInReference=len(sr-sc)); return r
            pos = {}
            for e, k in enumerate(kr): pos.setdefault(k, []).append(e)
            eperm = numpy.array([pos[k].pop() for k in kc])
            if not numpy.array_equal(eperm, numpy.arange(len(eperm))): renumbered = True
        # fields after renumbering
        worst = (0., 0., None)
        def fieldDiff(names, a, b, perm):
            nonlocal worst
            for i, v in enumerate(names):
                if v in ('x','y','z','CoordinateX','CoordinateY','CoordinateZ'): continue
                if v not in b[0]: continue
                j = b[0].index(v)
                if len(a[1][i]) != len(b[1][j]) or (perm is not None and len(perm) != len(a[1][i])): continue
                ref_ = b[1][j]
                cur_ = a[1][i] if perm is None else numpy.empty_like(a[1][i])
                if perm is not None: cur_[perm] = a[1][i]
                d = numpy.abs(cur_-ref_)
                if d.size == 0: continue
                bad = d > FIELD_ATOL+FIELD_RTOL*numpy.abs(ref_)
                k = int(d.argmax()); rel = float(d[k]/max(abs(ref_[k]), 1.))
                if bad.any() and rel > worst[1]: worst = (float(d[k]), rel, v)
        fieldDiff(vc, [vc, fc], [vr, fr], perm)
        if cen is not None and cenRef is not None:
            ac = [cen[0].split(','), numpy.asarray(cen[1], dtype=numpy.float64)]
            ar = [cenRef[0].split(','), numpy.asarray(cenRef[1], dtype=numpy.float64)]
            if ac[1].shape[1] == ar[1].shape[1] and (eperm is None or len(eperm) == ac[1].shape[1]):
                fieldDiff(ac[0], ac, ar, eperm)
            else: r['note'] = 'center fields not compared (sizes)'
        coordShift = float(numpy.abs(xc-xr[:,perm]).max()) if xc.size else 0.
        r['coordShift'] = coordShift
        if worst[2] is not None:
            r.update(maxFieldDiff=worst[0], maxFieldRelDiff=worst[1], field=worst[2], renumbered=bool(renumbered))
            r['verdict'] = 'SAME_MESH_FIELD_DRIFT' if worst[1] < DRIFT else 'SAME_MESH_FIELDS_DIFFER'
        else:
            r['verdict'] = 'SAME_MESH_RENUMBERED' if renumbered else 'SAME_MESH'
        return r

    def zonesOfTree(t):
        out = []
        for z in I.getZones(t):
            try:
                a = CP.getAllFields(z, 'nodes', api=1)[0]
                c = None
                if I.getNodeFromName1(z, I.__FlowSolutionCenters__) is not None:
                    try: c = CP.getAllFields(z, 'centers', api=1)[0]
                    except Exception: c = None
                out.append((z[0], a, c))
            except Exception as e:
                out.append((z[0], None, None))
        return out

    def compareLists(cur, ref):
        res = []
        if len(cur) != len(ref):
            return [{'verdict': 'DIFFERENT_ZONES', 'nzones': [len(cur), len(ref)]}]
        for (nc, ac, cc), (nr, ar, cr) in zip(cur, ref):
            if ac is None or ar is None:
                res.append({'zone': nc, 'verdict': 'NOT_JUDGED', 'note': 'zone type not handled'}); continue
            try:
                d = compareArrays(ac, ar, cc, cr); d['zone'] = nc; res.append(d)
            except Exception as e:
                res.append({'zone': nc, 'verdict': 'ERROR', 'note': '%s: %s'%(type(e).__name__, str(e)[:100])})
        return res

    origT, origA, origO, origF = test.testT, test.testA, test.testO, test.testF
    def testT(t, number=1, reference=''):
        path = refPath(number, reference, 'T')
        exists = os.access(path, os.R_OK)
        try: ret = origT(t, number, reference)
        except Exception as e:
            print('%s in KCore.test.testT: %s'%(type(e).__name__, e), flush=True); ret = False
        if exists:
            try:
                t2, _ = I.node2PyTree(t)
                old = CP.convertFile2PyTree(path, 'bin_pickle' if not reference else 'bin_cgns')
                emit({'call': 'testT', 'number': number, 'zones': compareLists(zonesOfTree(t2), zonesOfTree(old))})
            except Exception as e:
                emit({'call': 'testT', 'number': number, 'zones': [{'verdict': 'ERROR', 'note': '%s: %s'%(type(e).__name__, str(e)[:100])}]})
        return ret
    def testA(arrays, number=1, reference=''):
        path = refPath(number, reference, 'A')
        exists = os.access(path, os.R_OK)
        try: ret = origA(arrays, number, reference)
        except Exception as e:
            print('%s in KCore.test.testA: %s'%(type(e).__name__, e), flush=True); ret = False
        if exists:
            try:
                a = arrays if isinstance(arrays[0], list) else [arrays]
                old = C.convertFile2Arrays(path, 'bin_pickle' if not reference else 'bin_cgns')
                emit({'call': 'testA', 'number': number,
                      'zones': compareLists([('array%d'%i, x, None) for i, x in enumerate(a)],
                                            [('array%d'%i, x, None) for i, x in enumerate(old)])})
            except Exception as e:
                emit({'call': 'testA', 'number': number, 'zones': [{'verdict': 'ERROR', 'note': '%s: %s'%(type(e).__name__, str(e)[:100])}]})
        return ret
    def testO(obj, number=1, reference=''):
        ret = origO(obj, number, reference)
        if ret is False: emit({'call': 'testO', 'number': number, 'zones': [{'verdict': 'NOT_JUDGED', 'note': 'object comparison'}]})
        return ret
    def testF(f, number=1, reference=''):
        ret = origF(f, number, reference)
        if ret is False: emit({'call': 'testF', 'number': number, 'zones': [{'verdict': 'NOT_JUDGED', 'note': 'byte-to-byte file comparison'}]})
        return ret
    test.testT, test.testA, test.testO, test.testF = testT, testA, testO, testF
    sys.argv = [testFile]
    runpy.run_path(testFile, run_name='__main__')

#==============================================================================
# Driver
#==============================================================================
def readTests(args):
    tests = []
    for a in args:
        if re.match(r'^\w+/\S+\.py$', a) and os.path.isfile(a.replace('/', '/test/', 1)):
            tests.append(a); continue
        for line in open(a):
            m = re.match(r'\s*(\w+)\s*:\s*(\S+\.py)\s*:.*(FAILED|TIMEOUT)\s*$', line)
            if m: tests.append(m.group(1)+'/'+m.group(2)); continue
            m = re.match(r'\s*(\w+)/(?:test/)?(\S+\.py)\b', line)
            if m: tests.append(m.group(1)+'/'+m.group(2))
    return list(dict.fromkeys(tests))

def nprocs(path):
    try:
        m = re.search(r'kpython\s+-n\s*(\d+)', open(path).read(3000))
        return int(m.group(1)) if m else 2
    except Exception: return 2

def runOne(t, timeout):
    mod, name = t.split('/', 1)
    d = os.path.join(mod, 'test')
    me = os.path.abspath(__file__)
    cmd = [sys.executable, me, '--worker', name]
    if re.search(r'_m\d*\.py$', name):
        cmd = ['mpirun', '-np', str(nprocs(os.path.join(d, name)))] + cmd
    try:
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=timeout)
        out = p.stdout + p.stderr
        calls = [json.loads(l[len(TAG):]) for l in out.splitlines() if l.startswith(TAG)]
        diffs = [l for l in out.splitlines() if l.startswith('DIFF')]
        err = [l for l in out.splitlines() if re.match(r'\w*(Error|Exception)\b', l)]
        return {'test': t, 'calls': calls, 'diff': diffs[:4], 'error': err[-1] if err else '', 'rc': p.returncode}
    except subprocess.TimeoutExpired:
        return {'test': t, 'calls': [], 'diff': [], 'error': 'timeout', 'rc': None, 'timeout': True}

def verdictOf(r):
    if r.get('timeout'): return 'TIMEOUT'
    vs = [z['verdict'] for c in r['calls'] for z in c['zones']]
    if not vs: return 'NO_COMPARISON'
    judged = [v for v in vs if v not in ('NOT_JUDGED', 'ERROR')]
    if not judged: return 'ERROR' if 'ERROR' in vs else 'NOT_JUDGED'
    return max(judged, key=ORDER.index)

def summary(r):
    """One line of details: the worst comparison of the test."""
    best = None
    for c in r['calls']:
        for z in c['zones']:
            if z['verdict'] == r['verdict'] and best is None: best = (c, z)
    for c in r['calls']:
        for z in c['zones']:
            if best is None: best = (c, z)
    if best is None: return r['error'] or (r['diff'][0] if r['diff'] else '')
    c, z = best; s = ['%s %d'%(c['call'], c['number'])]
    if 'zone' in z: s.append(str(z['zone']))
    if z.get('npts'): s.append('points %d / %d'%tuple(z['npts']))
    if z.get('nelts'): s.append('elements %d / %d'%tuple(z['nelts']))
    if 'nzones' in z: s.append('zones %d / %d'%tuple(z['nzones']))
    if 'refNodesPaired' in z and z['verdict'] in ('DIFFERENT_SIZE', 'DIFFERENT_NODES'):
        s.append('%.1f %% of the reference nodes paired'%(100*z['refNodesPaired']))
        s.append('farthest node at %.1e of the diagonal'%z['maxNodeDist'])
    if 'eltsOnlyInCurrent' in z: s.append('%d elements only in current, %d only in reference'%(z['eltsOnlyInCurrent'], z['eltsOnlyInReference']))
    if 'maxFieldRelDiff' in z: s.append('field %s: max diff %.2e (relative %.2e)'%(z['field'], z['maxFieldDiff'], z['maxFieldRelDiff']))
    if 'coordShift' in z and z['coordShift'] > 0: s.append('coordinates shift %.1e'%z['coordShift'])
    if z.get('note'): s.append(z['note'])
    return ', '.join(s)

def main():
    args = sys.argv[1:]
    out = 'r4compare_report.md'; jobs = 4; timeout = 900
    if '-o' in args: i = args.index('-o'); out = args[i+1]; del args[i:i+2]
    if '-j' in args: i = args.index('-j'); jobs = int(args[i+1]); del args[i:i+2]
    if '--timeout' in args: i = args.index('--timeout'); timeout = int(args[i+1]); del args[i:i+2]
    if '--report' in args: # rebuild the report from a .json of a previous run
        i = args.index('--report'); writeReport(json.load(open(args[i+1])), out); return
    tests = readTests(args)
    if not tests: print(__doc__); sys.exit(1)
    print('%d tests to compare'%len(tests), flush=True)
    from concurrent.futures import ThreadPoolExecutor
    t0 = time.time(); results = []
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        for r in ex.map(lambda t: runOne(t, timeout), tests):
            r['verdict'] = verdictOf(r); results.append(r)
            print('%-55s %s'%(r['test'], r['verdict']), flush=True)
    json.dump(results, open(os.path.splitext(out)[0]+'.json', 'w'), indent=1)
    writeReport(results, out, t0)

def writeReport(results, out, t0=None):
    import collections
    count = collections.Counter(r['verdict'] for r in results)
    prod = os.getenv('ELSAPROD', '?')
    L = ['# Geometric comparison of failed tests with their references\n',
         'Build `%s`, %d tests, %s.\n'%(prod, len(results), time.strftime('%d/%m/%Y')),
         'Nodes are paired with their nearest neighbour in the reference (tolerance 1e-5 of the bounding box diagonal); elements and NGON faces are compared as sets of paired nodes; fields are compared after renumbering (tolerance 1e-5 absolute + 1e-5 relative, as `KCore.test` in r4). Only coordinates, connectivity and fields are compared: other nodes (boundary conditions, grid connectivity, ...) appear only in the `DIFF` lines of `validCassiopee`.\n',
         '| Verdict | Tests | Meaning |', '|---|---|---|']
    for v in ORDER:
        if count[v]: L.append('| %s | %d | %s |'%(v, count[v], MEANING[v]))
    L.append('\n| Module | Test | Verdict | Worst comparison |\n|---|---|---|---|')
    for r in sorted(results, key=lambda r: (ORDER.index(r['verdict']), r['test'])):
        m, n = r['test'].split('/', 1)
        L.append('| %s | %s | %s | %s |'%(m, n, r['verdict'], summary(r).replace('|', '/')))
    open(out, 'w').write('\n'.join(L)+'\n')
    import csv
    with open(os.path.splitext(out)[0]+'.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['module', 'test', 'verdict', 'details', 'first DIFF line'])
        for r in results:
            m, n = r['test'].split('/', 1); w.writerow([m, n, r['verdict'], summary(r), r['diff'][0] if r['diff'] else ''])
    print('Report: %s%s'%(out, '' if t0 is None else ' (%.0f s)'%(time.time()-t0)))

if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == '--worker': worker(sys.argv[2])
    else: main()
