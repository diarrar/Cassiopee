# - convertFile2Arrays (fmt_obj) -
# face indices (negative, out of range, texture coordinates) and long names
import Converter as C
import KCore.test as test

LOCAL = test.getLocal()
V = 'v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1 1 0\n'
VT = 'vt 0 0\nvt 1 0\nvt 0 1\nvt 1 1\n'

def read(txt):
    open(LOCAL+'/t.obj', 'w').write(txt)
    return C.convertFile2Arrays(LOCAL+'/t.obj', 'fmt_obj')

# valid files: the same two triangles
ref = read(V+'f 1 2 3\nf 2 4 3\n')
for txt in (V+'f -4 -3 -2\nf -3 -1 -2\n',                     # negative indices: -1 is the last vertex
            V+VT+'f 1/1 2/2 3/3\nf 2/2 4/4 3/3\n',               # texture coordinates
            V+'f 1/1/1 2/2/2 3/3/3\nf 2/5/5 4/4/4 3/3/3\n'):   # vt indices without vt lines
    a = read(txt)
    assert (a[0][2] == ref[0][2]).all(), txt
test.testA(ref, 1)

# long material name: one zone named after it
a = read(V+'usemtl '+'m'*300+'\nf 1 2 3\n')
assert a[0][2].shape == (3, 1)

# invalid indices
for txt in (V+'f 1 2 5\n', V+'f 1 2 -5\n', V+'f 1 2 0\n', V+VT+'f 1/1 2/2 3/9\n'):
    try:
        read(txt)
        raise AssertionError('invalid face read without error: '+txt.splitlines()[-1])
    except IOError: pass
