import gmsh

InclusionRadius = 0.001

FarFieldRadius1 = 1e4 * InclusionRadius
MeshFile1 = "../meshes/SingleInclusionFarField.msh"
MeshSizes1 = [InclusionRadius/150., FarFieldRadius1/50.]

FarFieldRadius2 = 1e3 * InclusionRadius
MeshFile2 = "../meshes/CoarseSingleInclusionFarField.msh"
MeshSizes2 = [InclusionRadius/40., FarFieldRadius2/40.]

def main():

    gmsh.initialize()

    # Refined single inclusion mesh
    Inclusion1 = gmsh.model.occ.addDisk(0., 0., 0., InclusionRadius, InclusionRadius)
    FarField1 = gmsh.model.occ.addDisk(0., 0., 0., FarFieldRadius1, FarFieldRadius1)
    Cut1 = gmsh.model.occ.cut([(2, FarField1)], [(2, Inclusion1)])
    gmsh.model.occ.synchronize()

    Boundary1 = gmsh.model.getBoundary(Cut1[0], oriented=False)
    gmsh.model.mesh.setSize([(0, Boundary1[0][1])], MeshSizes1[0])
    gmsh.model.mesh.setSize([(0, Boundary1[1][1])], MeshSizes1[1])

    gmsh.model.addPhysicalGroup(1, [Boundary1[0][1]], tag=1, name="Inclusion")
    gmsh.model.addPhysicalGroup(1, [Boundary1[1][1]], tag=2, name="Far Field")
    Surface1 = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
    gmsh.model.addPhysicalGroup(2, Surface1, tag=3, name="Surface")

    #gmsh.option.setNumber("Mesh.ElementOrder", 2)
    #gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    #gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile1)
    gmsh.clear()

    # Coarser single inclusion mesh
    Inclusion2 = gmsh.model.occ.addDisk(0., 0., 0., InclusionRadius, InclusionRadius)
    FarField2 = gmsh.model.occ.addDisk(0., 0., 0., FarFieldRadius2, FarFieldRadius2)
    Cut2 = gmsh.model.occ.cut([(2, FarField2)], [(2, Inclusion2)])
    gmsh.model.occ.synchronize()

    Boundary2 = gmsh.model.getBoundary(Cut2[0], oriented=False)
    gmsh.model.mesh.setSize([(0, Boundary2[0][1])], MeshSizes2[0])
    gmsh.model.mesh.setSize([(0, Boundary2[1][1])], MeshSizes2[1])

    gmsh.model.addPhysicalGroup(1, [Boundary2[0][1]], tag=1, name="Inclusion")
    gmsh.model.addPhysicalGroup(1, [Boundary2[1][1]], tag=2, name="Far Field")
    Surface2 = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
    gmsh.model.addPhysicalGroup(2, Surface2, tag=3, name="Surface")

    #gmsh.option.setNumber("Mesh.ElementOrder", 2)
    #gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    #gmsh.option.setNumber("Mesh.HighOrderOptimize", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile2)

    gmsh.finalize()

if __name__ == "__main__":
    main()
