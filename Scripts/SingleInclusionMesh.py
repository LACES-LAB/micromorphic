import gmsh
import numpy as np

MeshFilename = "../Meshes/SingleInclusionFarField.msh"
InclusionRadius = 0.001
FarFieldRadius = 1e4 * InclusionRadius

gmsh.initialize()

# Create geometry
Inclusion = gmsh.model.occ.addDisk(0.0, 0.0, 0.0, InclusionRadius, InclusionRadius)
FarField = gmsh.model.occ.addDisk(0.0, 0.0, 0.0, FarFieldRadius, FarFieldRadius)
Cut = gmsh.model.occ.cut([(2, FarField)], [(2, Inclusion)])
gmsh.model.occ.synchronize()

Boundary = gmsh.model.getBoundary(Cut[0], oriented=False)

gmsh.model.mesh.setSize([(0, Boundary[0][1])], (InclusionRadius/100.0))
gmsh.model.mesh.setSize([(0, Boundary[1][1])], (FarFieldRadius/40.0))

# Physical group for inner circle boundary 
gmsh.model.addPhysicalGroup(1, [Boundary[0][1]], tag=1, name="Inclusion")

# Physical group for the outer circle boundary 
gmsh.model.addPhysicalGroup(1, [Boundary[1][1]], tag=2, name="Far Field")

# Physical group for plane surface
Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
gmsh.model.addPhysicalGroup(2, Surface, tag=3, name="Surface")

gmsh.model.mesh.generate(dim=2)

_, ElementTags, ElementNodeTags = gmsh.model.mesh.get_elements(dim=2)

MinimumElementSize = InclusionRadius
MaximumElementSize = 0.
SumOfElementSizes = 0.
NumberOfElements = 0.

for el in range(0,len(ElementTags[0])):
    NodeTags = ElementNodeTags[0][(3*el):(3*el+3)]
    NodeCoords = []
    for Tag in NodeTags:
        NodeCoords.append(gmsh.model.mesh.get_node(Tag)[0])

    Edge1 = np.sqrt((NodeCoords[0][0] - NodeCoords[1][0])**2 + (NodeCoords[0][1] - NodeCoords[1][1])**2)
    Edge2 = np.sqrt((NodeCoords[1][0] - NodeCoords[2][0])**2 + (NodeCoords[1][1] - NodeCoords[2][1])**2)
    Edge3 = np.sqrt((NodeCoords[2][0] - NodeCoords[0][0])**2 + (NodeCoords[2][1] - NodeCoords[0][1])**2)
    ElementSize = max(Edge1, max(Edge2, Edge3))

    MinimumElementSize = min(MinimumElementSize, ElementSize)
    MaximumElementSize= max(MaximumElementSize, ElementSize)
    SumOfElementSizes += ElementSize
    NumberOfElements += 1

AverageElementSize = SumOfElementSizes / NumberOfElements

print("Min element size:", "{:.8f}".format(MinimumElementSize))
print("Max element size:", "{:.8f}".format(MaximumElementSize))
print("Mean element size:", "{:.8f}".format(AverageElementSize))

gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write(MeshFilename)

gmsh.finalize()

