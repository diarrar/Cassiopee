# - bcastZone (pyTree) -
# variables at nodes and centers, with the same name at both locations
import Converter.PyTree as C
import Converter.Mpi as Cmpi
import Converter.Internal as Internal
import Generator.PyTree as G
import KCore.test as test

z = None
if Cmpi.rank == 0:
    z = G.cart((0,0,0), (1,1,1), (4,3,2))
    C._initVars(z, '{F}={CoordinateX}')
    C._initVars(z, '{centers:F}=10.+{centers:CoordinateY}')
    C._initVars(z, '{centers:G}=20.')
    C._initVars(z, '{H}=30.')

zp = Cmpi.bcastZone(z, root=0, variables=['centers:F', 'F', 'centers:G'])

# every rank must hold the same zone
zones = Cmpi.allgather(zp)
if Cmpi.rank == 0:
    for c, zr in enumerate(zones): Internal.setName(zr, 'rank%d'%c)
    t = C.newPyTree(['Base', zones])
    test.testT(t, 1)
