import gmsh

MeshFilename = "../meshes/GreenFunctionFarField3D.msh"
RefinedZoneRadius = 0.01
RefinedZoneMeshSize = RefinedZoneRadius/6.
FarFieldRadius = 10.
FarFieldMeshSize = FarFieldRadius/4.

gmsh.initialize()

FarFieldSphere = gmsh.model.occ.addSphere(0., 0., 0., FarFieldRadius)
CenterPoint = gmsh.model.occ.addPoint(0., 0., 0., RefinedZoneMeshSize)
gmsh.model.occ.synchronize()
gmsh.model.mesh.embed(0, [CenterPoint], 3, FarFieldSphere) # Ensure center node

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
Surface = [Entity[1] for Entity in gmsh.model.getEntities(dim=2)]
gmsh.model.addPhysicalGroup(2, Surface, tag=2, name="Far Field Surface")

# Physical group for plane surface
Volume = [Entity[1] for Entity in gmsh.model.getEntities(dim=3)]
gmsh.model.addPhysicalGroup(3, Volume, tag=3, name="Volume")

gmsh.model.mesh.generate(dim=3)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
gmsh.write(MeshFilename)

gmsh.finalize()
