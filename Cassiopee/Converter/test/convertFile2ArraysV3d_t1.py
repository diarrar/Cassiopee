# - convertFile2Arrays (binary and formatted v3d) -
# variable names and number of variables that do not fit in the buffers of the readers
import struct
import Converter as C
import KCore.test as test

LOCAL = test.getLocal()

def rec(payload):
    m = struct.pack('<i', len(payload))
    return m+payload+m

def v3d(names, dims=(2,1,1)):
    n = dims[0]*dims[1]*dims[2]
    b = rec(struct.pack('<i', len(names)))
    for k, name in enumerate(names):
        b += rec(name.encode())
        if name in ('x', 'y', 'z'): b += rec(struct.pack('<4i', 1, *dims))
        else: b += rec(struct.pack('<5i', k+1, 1, *dims))
        b += rec(struct.pack('<%dd'%n, *[float(10*k+i) for i in range(n)]))
    return b

def fv3d(names):
    s = '%5d\n'%len(names)
    for k, n in enumerate(names):
        s += '%-20s6e.9\n'%n
        if n in ('x', 'y', 'z'): s += '%6d%6d%6d%6d\n'%(1, 2, 1, 1)
        else: s += '%6d%6d%6d%6d%6d\n'%(k+1, 1, 2, 1, 1)
        s += '%.9e %.9e\n'%(10*k, 10*k+1)
    return s

xyz = ['x', 'y', 'z']
longNames = xyz+['variable_name_%04d'%i for i in range(450)] # more than 4096 characters

# binary v3d
open(LOCAL+'/t.v3d', 'wb').write(v3d(xyz+['ro', 'rou']))
a = C.convertFile2Arrays(LOCAL+'/t.v3d', 'bin_v3d')
assert a[0][0] == 'x,y,z,ro,rou'
test.testA(a, 1)
for names in (longNames,                          # names longer than varString
              xyz+['var%d'%i for i in range(600)], # more than 500 variables
              xyz+['a'*10000]):                    # name longer than the read buffer
    open(LOCAL+'/t.v3d', 'wb').write(v3d(names))
    try:
        C.convertFile2Arrays(LOCAL+'/t.v3d', 'bin_v3d')
        raise AssertionError('invalid binary v3d file read without error')
    except IOError: pass

# formatted v3d
open(LOCAL+'/t.dat', 'w').write(fv3d(xyz+['ro', 'rou']))
a = C.convertFile2Arrays(LOCAL+'/t.dat', 'fmt_v3d')
assert a[0][0] == 'x,y,z,ro,rou'
test.testA(a, 2)
for names in (longNames,            # names longer than varString
              xyz+['b'*300]):       # name longer than the read buffer
    open(LOCAL+'/t.dat', 'w').write(fv3d(names))
    try:
        C.convertFile2Arrays(LOCAL+'/t.dat', 'fmt_v3d')
        raise AssertionError('invalid formatted v3d file read without error')
    except IOError: pass
