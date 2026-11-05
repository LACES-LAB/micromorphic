from pathlib import Path

# Directory where all mesh files are stored 
MeshDir = "../meshes/"

# Tolerance for mesh bounding boxes in gmsh
mtol = 1e-6

def CreateDirectory(dir_name):
    """ Make a directory (for results files). """
    dir_path = Path(dir_name)
    dir_path.mkdir(parents=True, exist_ok=True)
