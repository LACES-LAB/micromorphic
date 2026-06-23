import numpy as np
from scipy.optimize import curve_fit 
import vtk
import vtk.util.numpy_support as vns # type: ignore
from pathlib import Path

# Global tolerance
tol = 1e-8

# Directories
PlotDir = str(Path.cwd()) + "/../results/Plots/"
BinaryDir = str(Path.cwd()) + "/../build/problems/"
MeshDir = str(Path.cwd()) + "/../meshes/"
ResultDir = str(Path.cwd()) + "/../results/"

# Plot parameters
FontSize = 16
MarkerSize = 10
LineWidth = 3


def ComputeLambda(E, nu):
    """ Computes Lame parameter lambda. """
    return E * (nu/((1+nu)*(1-2*nu)))


def ComputeMu(E, nu):
    """ Computes the shear modulus mu. """
    return E * (1./(2*(1+nu)))


def ConvertNodesToPolarCoordinates(nodes, x_c=0., y_c=0.):
    """ Converts nodes to 2D polar coordinates equivalent [r, theta, 0]. """
    polar_nodes = np.zeros([nodes.shape[0], 2], dtype=np.float64)
    for i in range(0, nodes.shape[0]):
        x_r = nodes[i,0] - x_c
        y_r = nodes[i,1] - y_c
        polar_nodes[i,0] = np.sqrt(x_r**2 + y_r**2)
        if np.abs(polar_nodes[i,0]) > tol:
            polar_nodes[i,1] = np.arccos(x_r/polar_nodes[i,0])
        if y_r < 0.:
            polar_nodes[i,1] += np.pi
    return polar_nodes


def GetRadialProjection(nodes, u, x_c=0., y_c=0.):
    """ Get projection of u in radial direction defined by nodes. """
    e_r = np.zeros_like(nodes)
    for i in range(0, nodes.shape[0]):
        x_r = nodes[i,0] - x_c
        y_r = nodes[i,1] - y_c
        r = np.sqrt(x_r**2 + y_r**2)
        if r > tol:
            e_r[i,0] = x_r / r
            e_r[i,1] = y_r / r
    u_r = np.zeros(nodes.shape[0])
    for j in range(0, nodes.shape[0]):
        for k in range(0, nodes.shape[1]):
            u_r[j] += e_r[j,k] * u[j,k]
    return u_r


def NotbohmFunc(x, A, B, n):
    """ Functional form to fit to the radial displacements. """
    return (A * x**(-n)) + (B * x**(n))


def ElasticFunc(x, A, n):
    """ Functional form to fit to the radial displacements. """
    return A * x**(-n)


def ProjectFunction(r, C, func, return_sorted_r=False):
    """ Determine nodal values of funtion, func, at radial locations, r. """
    r_s = np.sort(r)
    proj = np.zeros_like(r)
    for l in range(0, r_s.size):
        proj[l] = func(r_s[l], C[0], C[1])
    if return_sorted_r:
        return proj, r_s
    else:
        return proj


def GetIndicesInSlice(polar_nodes, bound):
    """ Get indices of nodes in slice defined by +/- bound. """
    bound *= np.pi / 180.
    count = 0
    for i in range(0,polar_nodes.shape[0]):
        if polar_nodes[i,1] > (360 - bound) or polar_nodes[i,1] < bound:
            count += 1
    idxs = np.zeros(count, dtype=int)
    k = 0
    for j in range(0, polar_nodes.shape[0]):
        if polar_nodes[j,1] > (360 - bound) or polar_nodes[j,1] < bound:
            idxs[k] = j
            k += 1
    return idxs


def GetIndicesInRing(min_r, max_r, r):
    """ Get the indices within a given ring of the domain. """
    ring_idxs = []
    for i in range(0,r.size):
        if (min_r < r[i]) and (r[i] < max_r):
            ring_idxs.append(i)
    return np.array(ring_idxs)


def FitRegion(func, r, u_r, bounds):
    """ Fits Region u_r = func(r) from bounds[0] to bounds[1]. """
    region_idxs = GetIndicesInRing(bounds[0], bounds[1], r)
    coeffs, _ = curve_fit(func, r[region_idxs], u_r[region_idxs])
    return coeffs


def Create3DTensorFrom2DComponents(filename, var, zz=False, nu=None):
    """ Assembles a VTK tensor quantity from individual 2D components. """
    reader = vtk.vtkUnstructuredGridReader()
    reader.ReadAllScalarsOn()
    reader.SetFileName(filename)
    reader.Update()
    data = reader.GetOutput()
    num_points = data.GetNumberOfPoints()

    tensor = vtk.vtkDoubleArray()
    tensor.SetNumberOfComponents(9)
    tensor.SetName(var)
    component_names = [str(var+"0"), str(var+"1"), str(var+"2"), str(var+"3")]
    components = [data.GetPointData().GetArray(name) for name in component_names]

    # Create tensor array
    for j in range(num_points):
        tens_vals = [0 for k in range(9)]
        tens_vals[0] = components[0].GetValue(j)
        tens_vals[1] = components[1].GetValue(j)
        tens_vals[3] = components[2].GetValue(j)
        tens_vals[4] = components[3].GetValue(j)
        if zz:
            tens_vals[8] = (-nu/(1.-nu))*(tens_vals[0] + tens_vals[4])
        tensor.InsertNextTuple(tens_vals)

    # Remove scalar arrays and add new tensor array
    for i in range(0, len(component_names)):
        data.GetPointData().RemoveArray(component_names[i])
    data.GetPointData().AddArray(tensor)
    data.Modified()

    writer = vtk.vtkUnstructuredGridWriter()
    writer.SetFileName(filename)
    writer.SetInputData(data)
    writer.Write()
    
    return None


def GetVTKArray(filename, array):
    """ Get a numpy array from a vtk file. """
    reader = vtk.vtkUnstructuredGridReader()
    reader.SetFileName(filename)
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.ReadAllTensorsOn()
    reader.Update()
    output = reader.GetOutput()
    
    if array == "nodes":
        data = vns.vtk_to_numpy(output.GetPoints().GetData())
    else:
        data = vns.vtk_to_numpy(output.GetPointData().GetArray(array))
    
    return data


def GetCSVFile(filename):
    """ Get a numpy array from a CSV file. """
    file = np.loadtxt(filename, delimiter=",", dtype=float, comments='#')
    return file


def GetEdgeBoundaryIntegral(nodes, field, bdr_attr, xbounds=[0.,1.], ybounds=[0.,1.]):
    """
    Get the traction acting on face defined by bdr_attr.
    bdr_attr = 1 = bottom face
    bdr_attr = 2 = right face
    bdr_attr = 3 = top face 
    bdr_attr = 4 = left face
    """
    node_count = 0
    field_value_sum = 0.
    
    if bdr_attr == 1:
        for i in range(0,nodes.shape[0]):
            if abs(nodes[i,1] - ybounds[0]) < tol:
                field_value_sum += abs(field[i]) 
                node_count += 1

    elif bdr_attr == 2:
        for i in range(0,nodes.shape[0]):
            if abs(nodes[i,0] - xbounds[1]) < tol:
                field_value_sum += abs(field[i]) 
                node_count += 1

    elif bdr_attr == 3:
        for i in range(0,nodes.shape[0]):
            if abs(nodes[i,1] - ybounds[1]) < tol:
                field_value_sum += abs(field[i]) 
                node_count += 1

    elif bdr_attr == 4:
        for i in range(0,nodes.shape[0]):
            if abs(nodes[i,0] - xbounds[0]) < tol:
                field_value_sum += abs(field[i]) 
                node_count += 1
    
    else:
        raise NotImplementedError("bdr_attr must be 1-4")

    return (field_value_sum/node_count)


def GetRadialDisplacements(filename):
    """ Get the magnitude of the radial displacements assuming an axisymmetric problem."""
    nodes = GetVTKArray(filename, "nodes")
    u = GetVTKArray(filename, "u")
    return np.abs(GetRadialProjection(nodes, u))


def GetBestFitExponent(filename, FitBounds):
    """ Get the best fit exponent between FitBounds for a """
    nodes = GetVTKArray(filename, "nodes")
    r = ConvertNodesToPolarCoordinates(nodes)[:,0]
    u = GetVTKArray(filename, "u")
    u_r = np.abs(GetRadialProjection(nodes, u))
    return FitRegion(ElasticFunc, r, u_r, FitBounds)[1]


def Get2DTensorInPolarCoordinates(filename, arrayname):
    """ Transform a the 2D tensor defined as scalars in filename 
         into the polar frame. """
    t0 = GetVTKArray(filename, str(arrayname + "0"))
    t1 = GetVTKArray(filename, str(arrayname + "1"))
    t2 = GetVTKArray(filename, str(arrayname + "2"))
    t3 = GetVTKArray(filename, str(arrayname + "3"))

    nodes = GetVTKArray(filename, "nodes")
    theta = ConvertNodesToPolarCoordinates(nodes)[:,1]

    t_pc_array = np.zeros((4, t0.size))

    for i in range(0, theta.size):
        t = np.array([[t0[i], t1[i]], [t2[i], t3[i]]])
        Q = np.array([[np.cos(theta[i]), np.sin(theta[i])], 
                        [-np.sin(theta[i]), np.cos(theta[i])]])
        t_pc = Q @ t @ Q.T
        t_pc_array[0,i] = t_pc[0,0]
        t_pc_array[1,i] = t_pc[0,1]
        t_pc_array[2,i] = t_pc[1,0]
        t_pc_array[3,i] = t_pc[1,1]
    
    return t_pc_array


def ComputeFieldDifference(file1, file2, output_file, field_names, association="point"):
    """ Read a scalar/vector field from two VTK unstructured grid files,
        subtract field2 from field1, and write the result to a new VTK file. """

    reader1 = vtk.vtkUnstructuredGridReader()
    reader1.SetFileName(file1)
    reader1.ReadAllScalarsOn()
    reader1.ReadAllVectorsOn()
    reader1.ReadAllTensorsOn()
    reader1.Update()
    grid1 = reader1.GetOutput()

    reader2 = vtk.vtkUnstructuredGridReader()
    reader2.SetFileName(file2)
    reader2.ReadAllScalarsOn()
    reader2.ReadAllVectorsOn()
    reader2.ReadAllTensorsOn()
    reader2.Update()
    grid2 = reader2.GetOutput()

    output_grid = vtk.vtkUnstructuredGrid()
    output_grid.DeepCopy(grid1)

    if association.lower() == "point":
        output_grid.GetPointData().Initialize()
    elif association.lower() == "cell":
        output_grid.GetCellData().Initialize()

    for field_name in field_names:

        if association.lower() == "point":
            data1 = grid1.GetPointData().GetArray(field_name)
            data2 = grid2.GetPointData().GetArray(field_name)
        elif association.lower() == "cell":
            data1 = grid1.GetCellData().GetArray(field_name)
            data2 = grid2.GetCellData().GetArray(field_name)
        else:
            raise ValueError("association must be 'point' or 'cell'")

        if data1 is None:
            raise RuntimeError(f"Field '{field_name}' not found in {file1}")

        if data2 is None:
            raise RuntimeError(f"Field '{field_name}' not found in {file2}")

        n_tuples = data1.GetNumberOfTuples()
        n_components = data1.GetNumberOfComponents()

        if n_tuples != data2.GetNumberOfTuples():
            raise RuntimeError("Field sizes do not match")

        if n_components != data2.GetNumberOfComponents():
            raise RuntimeError("Field component counts do not match")

        result = vtk.vtkDoubleArray()
        result.SetName(f"{field_name}_difference")
        result.SetNumberOfComponents(n_components)
        result.SetNumberOfTuples(n_tuples)

        for i in range(n_tuples):
            val1 = data1.GetTuple(i)
            val2 = data2.GetTuple(i)
            diff = [(val1[j] - val2[j]) for j in range(n_components)]
            result.SetTuple(i, diff)

        if association.lower() == "point":
            output_grid.GetPointData().AddArray(result)
        elif association.lower() == "cell":
            output_grid.GetCellData().AddArray(result)

    output_grid.Modified()

    writer = vtk.vtkUnstructuredGridWriter()
    writer.SetFileName(output_file)
    writer.SetInputData(output_grid)
    writer.Write()

    return None


def ProcessBarrier(processes):
    """ Forces all active processes to return before proceding. """
    for process in processes:
        returncode = process.wait()
        assert int(returncode) == 0, "\033[31mProcess Failed\033[0m"
    return None


def RemoveFile(filename):
    """ Removes the file described by filename if it exists. """
    Path(filename).unlink(missing_ok=True)
    return None


def CheckExistence(filename):
    """ Returns True if filename exists, False if it doesn't. """
    return Path(filename).is_file()


def AppendTraction(filename, stress_name, bdr_attr, traction_list, L=1.):
    """ Get and append the traction on a boundary attribute to traction_list. """
    nodes = GetVTKArray(filename, "nodes")
    stress = GetVTKArray(filename, stress_name)
    avg_traction = GetEdgeBoundaryIntegral(nodes, stress, bdr_attr, xbounds=[0.,L], ybounds=[0.,L])
    traction_list.append(avg_traction)
    return None


def GetSunSacksProperties(set=1):
    """ Get the best-fit properties used in Sun and Sacks paper. """
    if set == 1: # No bounds
        a = 4.25
        A1 = 56.55
        A2 = 86.27
        A3 = -16.76
        A4 = -76.08
        A5 = -9.07
        A6 = -22.29
        print("Warning: this set of Sun/Sacks properties will not converge.")
    elif set == 2: # Bounds and low condition number
        a = 5.12e3
        A1 = 60.12
        A2 = 86.34
        A3 = 2.00
        A4 = 203.16
        A5 = 43.05
        A6 = 42.14
    elif set == 3: # Bounds and high condition number
        a = 4.16e3
        A1 = 60.09
        A2 = 90.58
        A3 = -13.76
        A4 = 2.10
        A5 = 6.57 
        A6 = -5.97
    return a, A1, A2, A3, A4, A5, A6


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


def GetAverageFieldValue(filename, field_name, xbounds=[0.01, 0.015], ybounds=[0.01, 0.015]):
    """ Gets the average field value in the center of the domain bounded by xbounds and ybounds. """
    node_count = 0
    field_sum = 0.

    nodes = GetVTKArray(filename, "nodes")
    field = GetVTKArray(filename, field_name)
    
    for i in range(0,nodes.shape[0]):
        if (nodes[i,1] > ybounds[0]) and (nodes[i,1] < ybounds[1])  \
            and (nodes[i,0] > xbounds[0]) and (nodes[i,0] < xbounds[1]):
            field_sum += abs(field[i]) 
            node_count += 1

    return field_sum / node_count
