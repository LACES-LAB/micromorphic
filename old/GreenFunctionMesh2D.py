import gmsh

MeshFilename = "../meshes/GreenFunctionFarField2D.msh"
RefinedZoneRadius = 0.001
RefinedZoneMeshSize = RefinedZoneRadius/35.
FarFieldRadius = 10.
FarFieldMeshSize = FarFieldRadius/15.

gmsh.initialize()

FarField = gmsh.model.occ.addDisk(0., 0., 0., FarFieldRadius, FarFieldRadius, tag=1)
CenterPoint = gmsh.model.occ.addPoint(0., 0., 0., RefinedZoneMeshSize, tag=2)
gmsh.model.occ.synchronize()

# Embed the point center point in the disk to ensure a center node
gmsh.model.mesh.embed(0, [CenterPoint], 2, FarField)

# Create fields for mesh gradation
DistanceField = gmsh.model.mesh.field.add("Distance")
gmsh.model.mesh.field.setNumbers(DistanceField, "PointsList", [CenterPoint])
RefinedThresholdField = gmsh.model.mesh.field.add("Threshold")
gmsh.model.mesh.field.setNumber(RefinedThresholdField, "InField", DistanceField)
gmsh.model.mesh.field.setNumber(RefinedThresholdField, "SizeMin", RefinedZoneMeshSize)
gmsh.model.mesh.field.setNumber(RefinedThresholdField, "SizeMax", RefinedZoneMeshSize)
gmsh.model.mesh.field.setNumber(RefinedThresholdField, "DistMin", 0.)
gmsh.model.mesh.field.setNumber(RefinedThresholdField, "DistMax", RefinedZoneRadius)
FarFieldThresholdField = gmsh.model.mesh.field.add("Threshold")
gmsh.model.mesh.field.setNumber(FarFieldThresholdField, "InField", DistanceField)
gmsh.model.mesh.field.setNumber(FarFieldThresholdField, "SizeMin", RefinedZoneMeshSize)
gmsh.model.mesh.field.setNumber(FarFieldThresholdField, "SizeMax", FarFieldMeshSize)
gmsh.model.mesh.field.setNumber(FarFieldThresholdField, "DistMin", RefinedZoneRadius)
gmsh.model.mesh.field.setNumber(FarFieldThresholdField, "DistMax", FarFieldRadius)
CombinedField = gmsh.model.mesh.field.add("Max")
FieldList = [RefinedThresholdField, FarFieldThresholdField]
gmsh.model.mesh.field.setNumbers(CombinedField, "FieldsList", FieldList)
gmsh.model.mesh.field.setAsBackgroundMesh(CombinedField)

# Create a physicaly tag for the center point 
gmsh.model.addPhysicalGroup(0, [CenterPoint], tag=1, name="Center Point")

# Physical group for the outer circle Boundary
Boundary = gmsh.model.getBoundary([(2, FarField)], oriented=False) 
gmsh.model.addPhysicalGroup(1, [Boundary[0][1]], tag=2, name="Far Field")

# Physical group for plane surface
Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
gmsh.model.addPhysicalGroup(2, Surface, tag=3, name="Surface")

gmsh.model.mesh.generate(dim=2)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write(MeshFilename)

gmsh.finalize()
