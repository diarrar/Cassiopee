# - isValue (pyTree) -
import Converter.Internal as Internal
import numpy
import KCore.test as test

# Check a float value
node = Internal.createNode('node1', 'DataArray_t', value=1.)
ret = Internal.isValue(node, 1.)
test.testO(ret,1)
#>> True

# Check a int value
node = Internal.createNode('node1', 'DataArray_t', value=1)
ret = Internal.isValue(node, 1)
test.testO(ret,2)
#>> True

# Check a numpy array float values
node = Internal.createNode('node1', 'DataArray_t', value=numpy.zeros(10))
ret = Internal.isValue(node, numpy.zeros(10))
test.testO(ret,3)
#>> True

# Check a string value
node = Internal.createNode('node1', 'DataArray_t', value='toto')
ret = Internal.isValue(node, 'toto')
test.testO(ret,4)
#>> True

# Check a string value
node = Internal.createNode('node1', 'DataArray_t', value='toto')
ret = Internal.isValue(node, 'toto')
test.testO(ret,5)
#>> True

# Check a float32 node against a python float
node = Internal.createNode('node1', 'DataArray_t', value=numpy.array([0.1], dtype=numpy.float32))
ret = Internal.isValue(node, 0.1)
test.testO(ret,6)
#>> True

# Check an int32 and an int64 node against a python int
node = Internal.createNode('node1', 'DataArray_t', value=numpy.array([3], dtype=numpy.int32))
node2 = Internal.createNode('node2', 'DataArray_t', value=numpy.array([3], dtype=numpy.int64))
ret = Internal.isValue(node, 3) and Internal.isValue(node2, 3) and not Internal.isValue(node, 3.)
test.testO(ret,7)
#>> True
