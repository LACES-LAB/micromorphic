import gmsh

InclusionRadius = 0.001
FarFieldRadius = 1e4 * InclusionRadius

MeshFile1 = "../meshes/SingleInclusionFarField.msh"
MeshSizes1 = [InclusionRadius/150., FarFieldRadius/50.]

MeshFile2 = "../meshes/CoarseSingleInclusionFarField.msh"
MeshSizes2 = [InclusionRadius/40., FarFieldRadius/40.]

def main():

    gmsh.initialize()

    # Refined single inclusion mesh
    Inclusion = gmsh.model.occ.addDisk(0.0, 0.0, 0.0, InclusionRadius, InclusionRadius)
    FarField = gmsh.model.occ.addDisk(0.0, 0.0, 0.0, FarFieldRadius, FarFieldRadius)
    Cut = gmsh.model.occ.cut([(2, FarField)], [(2, Inclusion)])
    gmsh.model.occ.synchronize()

    Boundary = gmsh.model.getBoundary(Cut[0], oriented=False)
    gmsh.model.mesh.setSize([(0, Boundary[0][1])], MeshSizes1[0])
    gmsh.model.mesh.setSize([(0, Boundary[1][1])], MeshSizes1[1])

    gmsh.model.addPhysicalGroup(1, [Boundary[0][1]], tag=1, name="Inclusion")
    gmsh.model.addPhysicalGroup(1, [Boundary[1][1]], tag=2, name="Far Field")
    Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
    gmsh.model.addPhysicalGroup(2, Surface, tag=3, name="Surface")

    #gmsh.option.setNumber("Mesh.ElementOrder", 2)
    #gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    #gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile1)
    gmsh.clear()

    # Coarser single inclusion mesh
    Inclusion = gmsh.model.occ.addDisk(0.0, 0.0, 0.0, InclusionRadius, InclusionRadius)
    FarField = gmsh.model.occ.addDisk(0.0, 0.0, 0.0, FarFieldRadius/10., FarFieldRadius/10.)
    Cut = gmsh.model.occ.cut([(2, FarField)], [(2, Inclusion)])
    gmsh.model.occ.synchronize()

    Boundary = gmsh.model.getBoundary(Cut[0], oriented=False)
    gmsh.model.mesh.setSize([(0, Boundary[0][1])], MeshSizes2[0])
    gmsh.model.mesh.setSize([(0, Boundary[1][1])], MeshSizes2[1]/10.)

    gmsh.model.addPhysicalGroup(1, [Boundary[0][1]], tag=1, name="Inclusion")
    gmsh.model.addPhysicalGroup(1, [Boundary[1][1]], tag=2, name="Far Field")
    Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
    gmsh.model.addPhysicalGroup(2, Surface, tag=3, name="Surface")

    #gmsh.option.setNumber("Mesh.ElementOrder", 2)
    #gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    #gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile2)

    gmsh.finalize()

if __name__ == "__main__":
    main()
