import gmsh
from AuxiliaryFunctions import MeshDir

r_inc = 0.001

r_ff_1 = 1e4 * r_inc
MeshFile1 = MeshDir + "SingleInclusionFarField.msh"
MeshSizes1 = [r_inc/100., r_ff_1/50.]

FarFieldRadius2 = 1e3 * r_inc
MeshFile2 = MeshDir + "CoarseSingleInclusionFarField.msh"
MeshSizes2 = [r_inc/20., FarFieldRadius2/30.]

def main():

    gmsh.initialize()

    # Refined single inclusion mesh
    Inclusion1 = gmsh.model.occ.addDisk(0., 0., 0., r_inc, r_inc)
    FarField1 = gmsh.model.occ.addDisk(0., 0., 0., r_ff_1, r_ff_1)
    Cut1 = gmsh.model.occ.cut([(2, FarField1)], [(2, Inclusion1)])
    gmsh.model.occ.synchronize()

    Boundary1 = gmsh.model.getBoundary(Cut1[0], oriented=False)
    gmsh.model.mesh.setSize([(0, Boundary1[0][1])], MeshSizes1[0])
    gmsh.model.mesh.setSize([(0, Boundary1[1][1])], MeshSizes1[1])

    gmsh.model.addPhysicalGroup(1, [Boundary1[0][1]], tag=1, name="Inclusion")
    gmsh.model.addPhysicalGroup(1, [Boundary1[1][1]], tag=2, name="Far Field")
    Surface1 = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
    gmsh.model.addPhysicalGroup(2, Surface1, tag=3, name="Surface")

    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile1)
    gmsh.clear()

    # Coarser single inclusion mesh
    Inclusion2 = gmsh.model.occ.addDisk(0., 0., 0., r_inc, r_inc)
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

    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(MeshFile2)

    gmsh.finalize()

if __name__ == "__main__":
    main()
