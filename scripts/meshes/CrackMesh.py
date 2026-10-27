import paths
import meshes.aux as ma
import gmsh

# Mesh parameters
L = 0.04
h1 = L/20. # Domain mesh size
h2 = [h1/val for val in [4**i for i in range(0,9)]] # Crack tip mesh size

def main():

    ma.CreateDirectory(ma.MeshDir)

    for i in range(0, len(h2)):

        gmsh.initialize()

        # Create crack-like geometry
        square = gmsh.model.occ.addRectangle(0., 0., 0., L, L)
        p1 = gmsh.model.occ.addPoint(0., (L*511./1024.), 0.)
        p2 = gmsh.model.occ.addPoint((L/4.), (L/2.), 0.)
        p3 = gmsh.model.occ.addPoint(0., (L*513./1024.), 0.)
        s1 = gmsh.model.occ.addLine(p1, p2)
        s2 = gmsh.model.occ.addLine(p2, p3)
        s3 = gmsh.model.occ.addLine(p3, p1)
        loop = gmsh.model.occ.addCurveLoop([s1, s2, s3])
        notch = gmsh.model.occ.addPlaneSurface([loop])
        cut = gmsh.model.occ.cut([(2, square)], [(2, notch)])
        gmsh.model.occ.synchronize()

        boundary = gmsh.model.getBoundary(cut[0], oriented=False)

        # Use fields to establish mesh sizes and zones
        distance_field = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(distance_field, "PointsList", [p2])
        
        crack_tip_field = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(crack_tip_field, "InField", distance_field)
        gmsh.model.mesh.field.setNumber(crack_tip_field, "SizeMin", h2[i])
        gmsh.model.mesh.field.setNumber(crack_tip_field, "SizeMax", h2[i])
        gmsh.model.mesh.field.setNumber(crack_tip_field, "DistMin", 0.)
        gmsh.model.mesh.field.setNumber(crack_tip_field, "DistMax", 10.*h2[i])

        domain_field = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(domain_field, "InField", distance_field)
        gmsh.model.mesh.field.setNumber(domain_field, "SizeMin", h2[i])
        gmsh.model.mesh.field.setNumber(domain_field, "SizeMax", h1)
        gmsh.model.mesh.field.setNumber(domain_field, "DistMin", 10.*h2[i])
        gmsh.model.mesh.field.setNumber(domain_field, "DistMax", L/2.)
    
        max_field = gmsh.model.mesh.field.add("Max")
        field_list = [crack_tip_field, domain_field]
        gmsh.model.mesh.field.setNumbers(max_field, "FieldsList", field_list)
        gmsh.model.mesh.field.setAsBackgroundMesh(max_field)

        # Create physical groups for the edges
        gmsh.model.addPhysicalGroup(1, [boundary[0][1]], tag=1, name="Crack Top Edge")
        gmsh.model.addPhysicalGroup(1, [boundary[1][1]], tag=2, name="Crack Bottom Edge")
        gmsh.model.addPhysicalGroup(1, [boundary[2][1]], tag=3, name="Left Edge Below Crack")
        gmsh.model.addPhysicalGroup(1, [boundary[3][1]], tag=4, name="Left Edge Above Crack")
        gmsh.model.addPhysicalGroup(1, [boundary[4][1]], tag=5, name="Top")
        gmsh.model.addPhysicalGroup(1, [boundary[5][1]], tag=6, name="Right")
        gmsh.model.addPhysicalGroup(1, [boundary[6][1]], tag=7, name="Bottom")

        # Create physical group for the surface
        surface = [entity[1] for entity in gmsh.model.getEntities(dim=2)]
        gmsh.model.addPhysicalGroup(2, surface, tag=8, name="Surface")

        gmsh.model.mesh.generate(dim=2)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.write(ma.MeshDir + "Crack_" + str(i) + ".msh")

        gmsh.finalize()

if __name__ == "__main__":
    main()
