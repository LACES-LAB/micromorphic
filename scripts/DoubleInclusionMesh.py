import gmsh

InclusionRadius = 0.001
InclusionSpacing = 0.006
FarFieldRadius = 1e2 * InclusionRadius

MeshFile = "../meshes/DoubleInclusionFarField.msh"
MeshSizes = [InclusionRadius/40., FarFieldRadius/20.]

def main():

    gmsh.initialize()

    # Coarser single inclusion mesh
    Inclusion1 = gmsh.model.occ.addDisk(-InclusionSpacing/2., 0., 0., InclusionRadius, InclusionRadius)
    Inclusion2 = gmsh.model.occ.addDisk(InclusionSpacing/2., 0., 0., InclusionRadius, InclusionRadius)
    FarField = gmsh.model.occ.addDisk(0., 0., 0., FarFieldRadius, FarFieldRadius)
    Cut = gmsh.model.occ.cut([(2, FarField)], [(2, Inclusion1), (2, Inclusion2)])
    gmsh.model.occ.synchronize()

    Boundary = gmsh.model.getBoundary(Cut[0], oriented=False)
    gmsh.model.mesh.setSize([(0, Boundary[0][1])], MeshSizes[0])
    gmsh.model.mesh.setSize([(0, Boundary[1][1])], MeshSizes[0])
    gmsh.model.mesh.setSize([(0, Boundary[2][1])], MeshSizes[1])

    gmsh.model.addPhysicalGroup(1, [Boundary[0][1]], tag=1, name="Inclusion1")
    gmsh.model.addPhysicalGroup(1, [Boundary[1][1]], tag=2, name="Inclusion1")
    gmsh.model.addPhysicalGroup(1, [Boundary[2][1]], tag=3, name="Far Field")
    Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
    gmsh.model.addPhysicalGroup(2, Surface, tag=4, name="Surface")

    #gmsh.option.setNumber("Mesh.ElementOrder", 2)
    #gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    #gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile)

    gmsh.finalize()

if __name__ == "__main__":
    main()
