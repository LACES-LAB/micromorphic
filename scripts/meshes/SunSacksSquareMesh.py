import gmsh
from numpy import sqrt
from AuxiliaryFunctions import MeshDir, mtol

L = 0.025
cx, cy = L/2., L/2.
r = 0.001
NE = 6400

SquareMeshFile = MeshDir + "SunSacksSquare.msh"

def main():

    gmsh.initialize()
    gmsh.model.add("Sun-Sacks-Square")

    square = gmsh.model.occ.addRectangle(0., 0., 0., L, L)
    p_left   = gmsh.model.occ.addPoint(0., cy, 0.)
    p_right  = gmsh.model.occ.addPoint(L, cy, 0.)
    p_bottom = gmsh.model.occ.addPoint(cx, 0., 0.)
    p_top    = gmsh.model.occ.addPoint(cx, L, 0.)
    hline = gmsh.model.occ.addLine(p_left, p_right)
    vline = gmsh.model.occ.addLine(p_bottom, p_top)
    gmsh.model.occ.fragment([(2, square)], [(1, hline), (1, vline)])
    gmsh.model.occ.synchronize()
    
    edges = gmsh.model.getEntities(1)
    surfaces = gmsh.model.getEntities(2)

    left, right, bottom, top, hsplit, vsplit = [], [], [], [], [], []

    for dim, tag in edges:
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(dim, tag)

        if abs(xmin) < mtol and abs(xmax) < mtol:
            left.append(tag)
        elif abs(xmin - L) < mtol and abs(xmax - L) < mtol:
            right.append(tag)
        elif abs(ymin) < mtol and abs(ymax) < mtol:
            bottom.append(tag)
        elif abs(ymin - L) < mtol and abs(ymax - L) < mtol:
            top.append(tag)
        elif abs(ymin - cy) < mtol and abs(ymax - cy) < mtol:
            hsplit.append(tag)
        elif abs(xmin - cx) < mtol and abs(xmax - cx) < mtol:
            vsplit.append(tag)

    gmsh.model.addPhysicalGroup(1, bottom, tag=1, name="Bottom")
    gmsh.model.addPhysicalGroup(1, right, tag=2, name="Right")
    gmsh.model.addPhysicalGroup(1, top, tag=3, name="Top")
    gmsh.model.addPhysicalGroup(1, left, tag=4, name="Left")
    gmsh.model.addPhysicalGroup(1, hsplit, tag=5, name="hSplit")
    gmsh.model.addPhysicalGroup(1, vsplit, tag=6, name="vSplit")
    gmsh.model.addPhysicalGroup(2, [s[1] for s in surfaces], tag=8, name="Domain")

    # Set mesh size at all mesh points
    gmsh.model.mesh.setSize(gmsh.model.getEntities(0), L/sqrt(NE))

    # Make the mesh quadrilateral
    for dim, tag in surfaces:
        gmsh.model.mesh.setTransfiniteSurface(tag)
    
    gmsh.option.setNumber("Mesh.RecombineAll", 1)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.model.mesh.generate(dim=2)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(SquareMeshFile)
    gmsh.clear()
    gmsh.finalize()

if __name__ == "__main__":
    main()
