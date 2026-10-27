import paths
import meshes.aux as ma
import gmsh

CylinderMeshFile = ma.MeshDir + "Cylinder.msh"

R = 0.01
H = 0.03
Nc = 10 # Number of seed points for circumferential curves
Nr = 8 # Number of seed points for radial curves
Nz = 14 # Number of seed points for axial curves

def main():

    ma.CreateDirectory(ma.MeshDir)

    gmsh.initialize()
    gmsh.model.add("Notbohm-Cylinder")

    center = gmsh.model.occ.addPoint(0., 0., 0.)
    p1 = gmsh.model.occ.addPoint(R, 0., 0.)
    p2 = gmsh.model.occ.addPoint(0., R, 0.)
    p3 = gmsh.model.occ.addPoint(-R, 0., 0.)
    p4 = gmsh.model.occ.addPoint(0., -R, 0.)

    # Outer arcs
    a1 = gmsh.model.occ.addCircleArc(p1, center, p2)
    a2 = gmsh.model.occ.addCircleArc(p2, center, p3)
    a3 = gmsh.model.occ.addCircleArc(p3, center, p4)
    a4 = gmsh.model.occ.addCircleArc(p4, center, p1)

    # Radial lines
    l1 = gmsh.model.occ.addLine(center, p1)
    l2 = gmsh.model.occ.addLine(center, p2)
    l3 = gmsh.model.occ.addLine(center, p3)
    l4 = gmsh.model.occ.addLine(center, p4)

    # Curve loops
    cl1 = gmsh.model.occ.addCurveLoop([l1, a1, -l2])
    cl2 = gmsh.model.occ.addCurveLoop([l2, a2, -l3])
    cl3 = gmsh.model.occ.addCurveLoop([l3, a3, -l4])
    cl4 = gmsh.model.occ.addCurveLoop([l4, a4, -l1])

    # Plane surfaces
    s1 = gmsh.model.occ.addPlaneSurface([cl1])
    s2 = gmsh.model.occ.addPlaneSurface([cl2])
    s3 = gmsh.model.occ.addPlaneSurface([cl3])
    s4 = gmsh.model.occ.addPlaneSurface([cl4])

    gmsh.model.occ.synchronize()

    gmsh.model.occ.extrude([(2, s1), (2, s2), (2, s3), (2, s4)], 0, 0, H, [Nz], recombine=True)

    gmsh.model.occ.synchronize()

    edges = gmsh.model.getEntities(1)
    for e in edges:

        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(e[0], e[1])

        if (abs(xmin) > ma.mtol or abs(xmax) > ma.mtol) and \
            (abs(ymin) > ma.mtol or abs(ymax) > ma.mtol): # Circumferential curves
            gmsh.model.mesh.setTransfiniteCurve(e[1], Nc)

        elif ((abs(xmin) < ma.mtol and abs(xmax) < ma.mtol) and \
            ((abs(ymin) - R) < ma.mtol or (abs(ymax) - R) < ma.mtol)) or \
            (((abs(xmin) - R) < ma.mtol or (abs(xmax) - R) < ma.mtol) and \
             ((abs(ymin) < ma.mtol and abs(ymax) < ma.mtol))): # Radial curves
            gmsh.model.mesh.setTransfiniteCurve(e[1], Nr)

    bottom, top, wall = [], [], []
    surfaces = gmsh.model.getEntities(2)
    for s in surfaces:
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(s[0], s[1])

        if abs(zmin) < ma.mtol and abs(zmax) < ma.mtol:
            bottom.append(s[1])
        elif abs(zmin - H) < ma.mtol and abs(zmax - H) < ma.mtol:
            top.append(s[1])
        else:
            wall.append(s[1])

    volumes = gmsh.model.getEntities(3) # Volumes based on the concatenated mesh

    gmsh.model.addPhysicalGroup(2, bottom, tag=1, name="Bottom")
    gmsh.model.addPhysicalGroup(2, top, tag=2, name="Top")
    gmsh.model.addPhysicalGroup(2, wall, tag=3, name="Wall")
    gmsh.model.addPhysicalGroup(3, [v[1] for v in volumes], tag=7, name="Volume")

    gmsh.model.mesh.generate(dim=3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(CylinderMeshFile)

    gmsh.finalize()

if __name__ == "__main__":
    main()
