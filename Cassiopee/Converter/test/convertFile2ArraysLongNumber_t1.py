# - convertFile2Arrays (formatted files) -
# a number written with more characters than the buffers of the number parsers
import re
import numpy
import Converter as C
import Generator as G
import KCore.test as test

LOCAL = test.getLocal()
long = '1.'+'0'*300 # 1 written with 302 characters

a = G.cart((0,0,0), (1,1,1), (3,2,1)); a = C.initVars(a, 'F', 1.)
out = []
for fmt, ext in (('fmt_tp', 'dat'), ('fmt_v3d', 'v3d')):
    C.convertArrays2File([a], LOCAL+'/ref.'+ext, fmt)
    txt = open(LOCAL+'/ref.'+ext).read()
    m = list(re.finditer(r'1\.0+[eE]\+00', txt))[-1] # last 1. of the file (F)
    open(LOCAL+'/long.'+ext, 'w').write(txt[:m.start()]+long+txt[m.end():])
    r = C.convertFile2Arrays(LOCAL+'/ref.'+ext, fmt)
    b = C.convertFile2Arrays(LOCAL+'/long.'+ext, fmt)
    assert numpy.array_equal(r[0][1], b[0][1])
    out += b

# obj: a long real coordinate
v = 'v 0 0 0\nv 1 0 0\nv 0 1 0\n'
open(LOCAL+'/long.obj', 'w').write(v.replace('v 1 0 0', 'v '+long+' 0 0')+'f 1 2 3\n')
b = C.convertFile2Arrays(LOCAL+'/long.obj', 'fmt_obj')
assert b[0][1][0,1] == 1.
out += b
test.testA(out, 1)
