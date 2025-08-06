import gmsh
from math import sqrt

# Mesh parameters
Height = 0.04
Width = 0.02
DomainMeshSize = Height/20.
CrackTipMeshSize = [DomainMeshSize/val for val in [4**ii for ii in range(0,9)]]

def main():

    for ii in range(0, len(CrackTipMeshSize)):

        MeshFilename = "../meshes/Crack_" + str(ii) + ".msh"

        gmsh.initialize()

        # Create crack-like geometry
        Beam = gmsh.model.occ.addRectangle(0., 0., 0., Width, Height)
        Point1 = gmsh.model.occ.addPoint(0., (Height*255./512.), 0.)
        Point2 = gmsh.model.occ.addPoint((1./4.*Width), (Height/2.), 0.)
        Point3 = gmsh.model.occ.addPoint(0., (Height*257./512.), 0.)
        Side1 = gmsh.model.occ.addLine(Point1, Point2)
        Side2 = gmsh.model.occ.addLine(Point2, Point3)
        Side3 = gmsh.model.occ.addLine(Point3, Point1)
        Loop = gmsh.model.occ.addCurveLoop([Side1, Side2, Side3])
        CrackTriangle = gmsh.model.occ.addPlaneSurface([Loop])
        Cut = gmsh.model.occ.cut([(2, Beam)], [(2, CrackTriangle)])
        gmsh.model.occ.synchronize()

        Boundary = gmsh.model.getBoundary(Cut[0], oriented=False)

        # Use fields to establish mesh sizes and zones
        DistanceField = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(DistanceField, "PointsList", [Point2])
        
        RefinedMeshField = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(RefinedMeshField, "InField", DistanceField)
        gmsh.model.mesh.field.setNumber(RefinedMeshField, "SizeMin", CrackTipMeshSize[ii])
        gmsh.model.mesh.field.setNumber(RefinedMeshField, "SizeMax", CrackTipMeshSize[ii])
        gmsh.model.mesh.field.setNumber(RefinedMeshField, "DistMin", 0.)
        gmsh.model.mesh.field.setNumber(RefinedMeshField, "DistMax", 8.*CrackTipMeshSize[ii])

        UnrefinedMeshField = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(UnrefinedMeshField, "InField", DistanceField)
        gmsh.model.mesh.field.setNumber(UnrefinedMeshField, "SizeMin", CrackTipMeshSize[ii])
        gmsh.model.mesh.field.setNumber(UnrefinedMeshField, "SizeMax", DomainMeshSize)
        gmsh.model.mesh.field.setNumber(UnrefinedMeshField, "DistMin", 8.*CrackTipMeshSize[ii])
        gmsh.model.mesh.field.setNumber(UnrefinedMeshField, "DistMax", sqrt((Height/2.)**2 + Width**2))
    
        MaxField = gmsh.model.mesh.field.add("Max")
        FieldList = [RefinedMeshField, UnrefinedMeshField]
        gmsh.model.mesh.field.setNumbers(MaxField, "FieldsList", FieldList)
        gmsh.model.mesh.field.setAsBackgroundMesh(MaxField)

         # Create physical groups for the edges
        gmsh.model.addPhysicalGroup(1, [Boundary[0][1]], tag=1, name="Crack Top Edge")
        gmsh.model.addPhysicalGroup(1, [Boundary[1][1]], tag=2, name="Crack Bottom Edge")
        gmsh.model.addPhysicalGroup(1, [Boundary[2][1]], tag=3, name="Left Edge Below Crack")
        gmsh.model.addPhysicalGroup(1, [Boundary[3][1]], tag=4, name="Left Edge Above Crack")
        gmsh.model.addPhysicalGroup(1, [Boundary[4][1]], tag=5, name="Top")
        gmsh.model.addPhysicalGroup(1, [Boundary[5][1]], tag=6, name="Right")
        gmsh.model.addPhysicalGroup(1, [Boundary[6][1]], tag=7, name="Bottom")

        # Create physical group for the surface
        Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
        gmsh.model.addPhysicalGroup(2, Surface, tag=8, name="Surface")

        gmsh.model.mesh.generate(dim=2)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(MeshFilename)

        gmsh.finalize()

if __name__ == "__main__":
    main()
