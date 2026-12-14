# - convertFile2Arrays (binary plot3d) -
# valid files in both byte orders and real widths, then invalid files
import struct, os
import numpy
import Converter as C
import KCore.test as test

LOCAL = test.getLocal()
dims = [(3,2,2), (2,2,1)]

def rec(e, payload):
    m = struct.pack(e+'i', len(payload))
    return m+payload+m
def ints(e, v): return struct.pack(e+'%di'%len(v), *v)
def reals(e, r, v): return struct.pack(e+'%d%s'%(len(v), r), *v)
def header(e, nv=None):
    d = [x for z in dims for x in (z if nv is None else z+(nv,))]
    return rec(e, ints(e, [len(dims)])) + rec(e, ints(e, d))
def xyz(z, n): return [0.25*i+z for i in range(n)]+[1.+0.5*i for i in range(n)]+[-2.+i-z for i in range(n)]
def gfile(e, r):
    b = header(e)
    for z, d in enumerate(dims): b += rec(e, reals(e, r, xyz(z, d[0]*d[1]*d[2])))
    return b
def qfile(e, r):
    b = header(e)
    for z, d in enumerate(dims):
        n = d[0]*d[1]*d[2]
        b += rec(e, reals(e, r, [0.5, 0., 1., 0.])) + rec(e, reals(e, r, [10.*k+z for k in range(5) for i in range(n)]))
    return b
def ffile(e, r):
    b = header(e, 2)
    for z, d in enumerate(dims):
        n = d[0]*d[1]*d[2]
        b += rec(e, reals(e, r, [100.*k+0.125*i+z for k in range(2) for i in range(n)]))
    return b

base = LOCAL+'/p3d'
def read(ext, data):
    open(base+ext, 'wb').write(data)
    return C.convertFile2Arrays(base+ext, 'bin_plot3d')

# Valid files: same arrays for both byte orders and real widths
ref = None
for e in ('<', '>'):
    for r in ('f', 'd'):
        a = read('.gbin', gfile(e, r)) + read('.qbin', qfile(e, r)) + read('.fbin', ffile(e, r))
        assert [x[0] for x in a] == ['x,y,z']*2+['ro,rou,rov,row,roE']*2+['var0,var1']*2
        if ref is None: ref = a
        for z in range(len(a)): numpy.testing.assert_allclose(a[z][1], ref[z][1], rtol=1.e-6)
test.testO([x[1] for x in ref], 1)

# Invalid files: convertFile2Arrays raises IOError
g = gfile('<', 'd'); q = qfile('<', 'd'); f = ffile('<', 'd')
invalid = [('.gbin', g[:-20]),                     # truncated coordinates
           ('.gbin', g[:-4]+struct.pack('<i', 7)),  # wrong end marker
           ('.qbin', q[:-12]),                     # truncated q file
           ('.fbin', f[:-12]),                     # truncated function file
           ('.fbin', f[:4]+b'\0\0\0\0'+f[8:])]     # invalid number of zones
for c, (ext, data) in enumerate(invalid):
    try:
        read(ext, data)
        raise AssertionError('invalid file %d was read without error'%c)
    except IOError: pass
