import gmsh

ElementsPerEdge = 4

gmsh.initialize()

gmsh.model.add("QuadrilateralUnitSquare")
QuadSquare = gmsh.model.occ.addRectangle(0., 0., 0., 1., 1.)
gmsh.model.occ.synchronize()
gmsh.model.mesh.setSize(gmsh.model.getEntities(0), 1./ElementsPerEdge)
gmsh.model.mesh.setTransfiniteSurface(QuadSquare)

QuadSquareBoundary = gmsh.model.getBoundary([(2, QuadSquare)], oriented=False)
gmsh.model.addPhysicalGroup(1, [QuadSquareBoundary[0][1]], tag=1, name="Bottom")
gmsh.model.addPhysicalGroup(1, [QuadSquareBoundary[1][1]], tag=2, name="Right")
gmsh.model.addPhysicalGroup(1, [QuadSquareBoundary[2][1]], tag=3, name="Top")
gmsh.model.addPhysicalGroup(1, [QuadSquareBoundary[3][1]], tag=4, name="Left")

QuadSquareSurface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
gmsh.model.addPhysicalGroup(2, QuadSquareSurface, tag=6, name="Surface")

gmsh.option.setNumber("Mesh.Algorithm", 6)
gmsh.option.setNumber("Mesh.RecombineAll", 1)
#gmsh.option.setNumber("Mesh.ElementOrder", 1)
#gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
#gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
gmsh.model.mesh.generate(dim=2)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("meshes/QuadrilateralUnitSquare.msh")
gmsh.clear()

gmsh.model.add("TriangleUnitSquare")
TriSquare = gmsh.model.occ.addRectangle(0., 0., 0., 1., 1.)
gmsh.model.occ.synchronize()
gmsh.model.mesh.setSize(gmsh.model.getEntities(0), 1./ElementsPerEdge)

TriSquareBoundary = gmsh.model.getBoundary([(2, TriSquare)], oriented=False)
gmsh.model.addPhysicalGroup(1, [TriSquareBoundary[0][1]], tag=1, name="Bottom")
gmsh.model.addPhysicalGroup(1, [TriSquareBoundary[1][1]], tag=2, name="Right")
gmsh.model.addPhysicalGroup(1, [TriSquareBoundary[2][1]], tag=3, name="Top")
gmsh.model.addPhysicalGroup(1, [TriSquareBoundary[3][1]], tag=4, name="Left")

TriSquareSurface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
gmsh.model.addPhysicalGroup(2, TriSquareSurface, tag=6, name="Surface")

gmsh.option.setNumber("Mesh.Algorithm", 6)
gmsh.option.setNumber("Mesh.RecombineAll", 0)
#gmsh.option.setNumber("Mesh.ElementOrder", 2)
#gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
#gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
gmsh.model.mesh.generate(dim=2)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("meshes/TriangleUnitSquare.msh")
gmsh.clear()

gmsh.model.add("HexehedralUnitCube")
QuadCube = gmsh.model.occ.addBox(0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
gmsh.model.occ.synchronize()

for dim, tag in gmsh.model.getEntities(1): 
    gmsh.model.mesh.setTransfiniteCurve(tag, ElementsPerEdge+1)

for i, (dim, tag) in enumerate(gmsh.model.getEntities(2), start=1):
    gmsh.model.mesh.setTransfiniteSurface(tag)
    gmsh.model.mesh.setRecombine(2, tag)
    gmsh.model.addPhysicalGroup(dim, [tag], i)
    gmsh.model.setPhysicalName(dim, i, f"Face_{i}")

for dim, tag in gmsh.model.getEntities(3):
    gmsh.model.mesh.setTransfiniteVolume(tag)
    gmsh.model.mesh.setRecombine(3, tag)
    gmsh.model.addPhysicalGroup(dim, [tag], 1)
    gmsh.model.setPhysicalName(dim, 1, "Cube")

#gmsh.option.setNumber("Mesh.ElementOrder", 2)
#gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
#gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
gmsh.model.mesh.generate(dim=3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("meshes/HexehedralUnitCube.msh")
gmsh.clear()

gmsh.model.add("TetrahedralUnitCube")
TetCube = gmsh.model.occ.addBox(0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
gmsh.model.occ.synchronize()

for i, (dim, tag) in enumerate(gmsh.model.getEntities(2), start=1):
    gmsh.model.addPhysicalGroup(dim, [tag], i)
    gmsh.model.setPhysicalName(dim, i, f"Face_{i}")

for dim, tag in gmsh.model.getEntities(3):
    gmsh.model.addPhysicalGroup(dim, [tag], 1)
    gmsh.model.setPhysicalName(dim, 1, "Cube")

gmsh.option.setNumber("Mesh.Algorithm3D", 1)
gmsh.option.setNumber("Mesh.RecombineAll", 0)
gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 0)
#gmsh.option.setNumber("Mesh.ElementOrder", 2)
#gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
#gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
gmsh.option.setNumber("Mesh.CharacteristicLengthMin", 0.99/ElementsPerEdge)
gmsh.option.setNumber("Mesh.CharacteristicLengthMax", 1.01/ElementsPerEdge)
gmsh.model.mesh.generate(dim=3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write("meshes/TetrahedralUnitCube.msh")

gmsh.finalize()
