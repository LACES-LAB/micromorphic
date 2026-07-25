import gmsh
from AuxiliaryFunctions import MeshDir, mtol

CylinderMeshFile = MeshDir + "cylinder.msh"

R = 0.01
H = 0.03

nr = 6 # radial divisions
nc = 12 # circumferential divisions (multiple of 4)
nz = 18 # axial divisions

def main():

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

    for c in [l1, l2, l3, l4]:
        gmsh.model.mesh.setTransfiniteCurve(c, nr)

    for c in [a1, a2, a3, a4]:
        gmsh.model.mesh.setTransfiniteCurve(c, nc // 4 + 1)

    for s in [s1, s2, s3, s4]:
        gmsh.model.mesh.setTransfiniteSurface(s)
        gmsh.model.mesh.setRecombine(2, s)
        gmsh.model.occ.extrude([(2, s)], 0, 0, H, [nz], recombine=True)

    gmsh.model.occ.synchronize()

    surfaces = gmsh.model.getEntities(2)
    volumes = gmsh.model.getEntities(3)

    bottom, top, wall = [], [], []

    for dim, tag in surfaces:

        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(dim, tag)

        if abs(zmin) < mtol and abs(zmax) < mtol:
            bottom.append(tag)
        elif abs(zmin - H) < mtol and abs(zmax - H) < mtol:
            top.append(tag)
        else:
            wall.append(tag)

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
