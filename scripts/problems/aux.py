import paths
from meshes.aux import MeshDir # Re-used in problems module
import numpy as np
from pathlib import Path

# Directory with all MFEM binaries
BinaryDir = str(Path.cwd()) + "/../build/problems/"

# Parent directory to send result files to
ResultDir = str(Path.cwd()) + "/../results/"

def ProcessBarrier(processes):
    """ Forces all active processes to return before proceding. """
    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"

def RemoveFile(filename):
    """ Removes the file described by filename if it exists. """
    Path(filename).unlink(missing_ok=True)

def CreateDirectory(dir_name):
    """ Make a directory (for results files). """
    dir_path = Path(dir_name)
    dir_path.mkdir(parents=True, exist_ok=True)

def RotateSunSacksFungCoefficients(A1, A2, A3, A4, A5, A6, theta=-np.pi/4):
    """ Rotate the Sun Sacks Fung material coefficients by angle theta. """

    dim = 2
    A = np.zeros((dim, dim, dim, dim))

    A[0, 0, 0, 0] = A1
    A[1, 1, 1, 1] = A2

    A[0, 0, 1, 1] = A3
    A[1, 1, 0, 0] = A3

    for i, j, k, l in [
        (0, 1, 0, 1),
        (1, 0, 0, 1),
        (0, 1, 1, 0),
        (1, 0, 1, 0),
    ]:
        A[i, j, k, l] = A4 / 4.

    for i, j, k, l in [
        (0, 0, 0, 1),
        (0, 0, 1, 0),
        (0, 1, 0, 0),
        (1, 0, 0, 0),
    ]:
        A[i, j, k, l] = A5 / 2.

    for i, j, k, l in [
        (1, 1, 0, 1),
        (1, 1, 1, 0),
        (0, 1, 1, 1),
        (1, 0, 1, 1),
    ]:
        A[i, j, k, l] = A6 / 2.

    c = np.cos(theta)
    s = np.sin(theta)
    Q = np.array([
        [c, -s],
        [s,  c]
    ])

    Arot = np.einsum('ip,jq,kr,ls,pqrs->ijkl', Q, Q, Q, Q, A)

    A1r = Arot[0, 0, 0, 0]
    A2r = Arot[1, 1, 1, 1]
    A3r = Arot[0, 0, 1, 1]
    A4r = 4. * Arot[0, 1, 0, 1]
    A5r = 2. * Arot[0, 0, 0, 1]
    A6r = 2. * Arot[1, 1, 0, 1]

    return A1r, A2r, A3r, A4r, A5r, A6r
