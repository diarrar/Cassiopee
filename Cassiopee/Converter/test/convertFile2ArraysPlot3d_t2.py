# - convertFile2Arrays (binary plot3d) -
# function files with many variables: the variable names must fit in varString
import struct
import numpy
import Converter as C
import KCore.test as test

LOCAL = test.getLocal()

def rec(payload):
    m = struct.pack('<i', len(payload))
    return m+payload+m

def ffile(nv, dims=(2,1,1)):
    n = dims[0]*dims[1]*dims[2]
    return (rec(struct.pack('<i', 1)) + rec(struct.pack('<4i', *(dims+(nv,)))) +
            rec(struct.pack('<%dd'%(nv*n), *[float(k) for k in range(nv*n)])))

# 500 variables: names var0...var499 fit in varString
open(LOCAL+'/many.fbin', 'wb').write(ffile(500))
a = C.convertFile2Arrays(LOCAL+'/many.fbin', 'bin_plot3d')
assert a[0][1].shape == (500, 2)
assert a[0][0].split(',')[-1] == 'var499'
test.testA(a, 1)

# 1000 variables: the names do not fit, the file is rejected (no buffer overflow)
open(LOCAL+'/many.fbin', 'wb').write(ffile(1000))
try:
    a = C.convertFile2Arrays(LOCAL+'/many.fbin', 'bin_plot3d')
    assert a == [] # without propagation of the error by plot3dread
except IOError: pass
