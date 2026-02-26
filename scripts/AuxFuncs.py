import numpy as np
from scipy.optimize import curve_fit 
import vtk
import vtk.util.numpy_support as vns #type: ignore

# Global tolerance
tol = 1e-12

# Plot parameters
PlotDirectory = "../results/Plots/"
FontSize = 16
MarkerSize = 10
LineWidth = 3.0

def ComputeLambda(E, nu):
    """Computes Lame parameter lambda."""
    return E * (nu/((1+nu)*(1-2*nu)))

def ComputeMu(E, nu):
    """Computes the shear modulus mu."""
    return E * (1./(2*(1+nu)))

def ConvertNodesToPolarCoordinates(nodes, x_c=0.0, y_c=0.0):
    """Converts nodes to 2D polar coordinates equivalent [r, theta, 0]."""
    polar_nodes = np.zeros([nodes.shape[0], 2], dtype=np.float64)
    for ii in range(0, nodes.shape[0]):
        x_r = nodes[ii,0] - x_c
        y_r = nodes[ii,1] - y_c
        polar_nodes[ii,0] = np.sqrt(x_r**2 + y_r**2)
        if np.abs(polar_nodes[ii,0]) > tol:
            polar_nodes[ii,1] = np.arccos(x_r/polar_nodes[ii,0])
        if y_r < 0.0:
            polar_nodes[ii,1] += np.pi
    return polar_nodes
        
def GetRadialProjection(nodes, u, x_c=0.0, y_c=0.0):
    """Get projection of u in radial direction defined by nodes."""
    e_r = np.zeros_like(nodes)
    for ii in range(0, nodes.shape[0]):
        x_r = nodes[ii,0] - x_c
        y_r = nodes[ii,1] - y_c
        r = np.sqrt(x_r**2 + y_r**2)
        if r > tol:
            e_r[ii,0] = x_r / r
            e_r[ii,1] = y_r / r
    u_r = np.zeros(nodes.shape[0])
    for jj in range(0, nodes.shape[0]):
        for kk in range(0, nodes.shape[1]):
            u_r[jj] += e_r[jj,kk] * u[jj,kk]
    return u_r
    
def NotbohmFunc(x, A, B, n):
    """Functional form to fit to the radial displacements."""
    return (A * x**(-n)) + (B * x**(n))

def ElasticFunc(x, A, n):
    """Functional form to fit to the radial displacements."""
    return A * x**(-n)

def ProjectFunction(r, C, func, return_sorted_r=False):
    """Determine nodal values of funtion, func, at radial locations, r."""
    r_s = np.sort(r)
    proj = np.zeros_like(r)
    for ll in range(0, r_s.size):
        proj[ll] = func(r_s[ll], C[0], C[1])
    if return_sorted_r:
        return proj, r_s
    else:
        return proj
    
def FilterByRadialBins(polar_nodes, u_r, radial_bins):
    """Sorts the radial data by bins for plotting."""
    radial_max_data = np.zeros_like(radial_bins)
    for ll in range(0,radial_bins.size):
        for mm in range(0,polar_nodes.shape[0]):
            if ll == 0 and polar_nodes[mm,0] < radial_bins[ll]:
                    if radial_max_data[ll] < u_r[mm]:
                        radial_max_data[ll] = u_r[mm]
            elif ll != 0 and polar_nodes[mm,0] < radial_bins[ll] and polar_nodes[mm,0] > radial_bins[ll-1]:
                    if radial_max_data[ll] < u_r[mm]:
                        radial_max_data[ll] = u_r[mm]
    return radial_max_data

def NormalizeByCos(polar_nodes, u_r):
    """Normalize the radial displacement by the cosine of their angular position."""
    return u_r / np.cos(polar_nodes[:,1])

def GetIndiciesInSlice(polar_nodes, bound):
    """Get indicies of nodes in slice defined by +/- bound."""
    bound *= np.pi / 180.0
    count = 0
    for ii in range(0,polar_nodes.shape[0]):
        if polar_nodes[ii,1] > (360 - bound) or polar_nodes[ii,1] < bound:
            count += 1
    idxs = np.zeros(count, dtype=int)
    kk = 0
    for jj in range(0, polar_nodes.shape[0]):
        if polar_nodes[jj,1] > (360 - bound) or polar_nodes[jj,1] < bound:
            idxs[kk] = jj
            kk += 1
    return idxs

def GetIndiciesInRing(min_r, max_r, r):
    """Get the indicies within a given ring of the domain."""
    ring_idxs = []
    for ii in range(0,r.size):
        if (min_r < r[ii]) and (r[ii] < max_r):
            ring_idxs.append(ii)
    return np.array(ring_idxs)

def FitRegion(func, r, u_r, bounds):
    """Fits Region u_r = func(r) from bounds[0] to bounds[1]."""
    region_idxs = GetIndiciesInRing(bounds[0], bounds[1], r)
    coeffs, _ = curve_fit(func, r[region_idxs], u_r[region_idxs])
    return coeffs

def FitPiecewise(func, r, u_r, bounds):
    """Fits the curves in (region_bounds.size-1) regions."""
    coeffs = np.zeros([(bounds.size-1),3], dtype=np.float64)
    for ii in range(0, (bounds.size-1)):
        coeffs[ii,:] = FitRegion(func, r, u_r, [bounds[ii], bounds[(ii+1)]])
    return coeffs

def Create3DTensorFrom2DComponents(filename, var, zz=False, nu=None):
    """Assembles a VTK tensor quantity from individual 2D components."""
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
    for jj in range(num_points):
        tens_vals = [0 for kk in range(9)]
        tens_vals[0] = components[0].GetValue(jj)
        tens_vals[1] = components[1].GetValue(jj)
        tens_vals[3] = components[2].GetValue(jj)
        tens_vals[4] = components[3].GetValue(jj)
        if zz:
            tens_vals[8] = (-nu/(1.-nu))*(tens_vals[0] + tens_vals[4])
        tensor.InsertNextTuple(tens_vals)

    # Remove scalar arrays and add new tensor array
    for ii in range(0, len(component_names)):
        data.GetPointData().RemoveArray(component_names[ii])
    data.GetPointData().AddArray(tensor)
    data.Modified()

    writer = vtk.vtkUnstructuredGridWriter()
    writer.SetFileName(filename)
    writer.SetInputData(data)
    writer.Write()
    
    return None

def GetArray(Filename, Array):
    """Get a numpy array from the vtk file described by <Filename>."""
    Reader = vtk.vtkUnstructuredGridReader()
    Reader.SetFileName(Filename)
    Reader.ReadAllVectorsOn()
    Reader.ReadAllScalarsOn()
    Reader.Update()
    Output = Reader.GetOutput()
    
    if Array == "nodes":
        ArrayData = vns.vtk_to_numpy(Output.GetPoints().GetData())
    else:
        ArrayData = vns.vtk_to_numpy(Output.GetPointData().GetArray(Array))
    
    return ArrayData

def PopulateListFromFile(filename):
    """Create a list from the entries in file where # is a comment."""
    list = []
    file = open(filename)
    for line in file:
        if line[0] == '#':
            continue
        else:
            list.append(float(line))
    return list

def ComputeEquivalentModulus(E0, NumElements, DistributionFunction, DomainLength=1.):
    """Compute the equivalent modulus for gradient material over a 1D domain."""
    ReciprocalSum = 0.
    for i in range(0,NumElements):
        x = (DomainLength/NumElements)*(float(i) + 1./2.) # x at element midpoint
        ReciprocalSum += 1./(E0*NumElements * DistributionFunction(x))
    return (1./ReciprocalSum)

def GetSquareBoundaryNormalTraction(nodes, s0, s3):
    trac_sum = 0.
    node_count = 0
    for i in range(0,nodes.shape[0]):
        if abs(nodes[i,0]) < 1e-8 or abs(nodes[i,0] - 1.) < 1e-8:
            trac_sum += s0[i] 
            node_count += 1
        elif abs(nodes[i,1]) < 1e-8 or abs(nodes[i,1] - 1.) < 1e-8:
            trac_sum += s3[i] 
            node_count += 1
    return (trac_sum/node_count)

def GetSquareBoundaryAvgDisp(nodes, u):
    u_sum = 0.
    node_count = 0
    for i in range(0,nodes.shape[0]):
        if abs(nodes[i,0]) < 1e-8 or abs(nodes[i,0] - 1.) < 1e-8:
            u_sum += abs(u[i,0]) 
            node_count += 1
        elif abs(nodes[i,1]) < 1e-8 or abs(nodes[i,1] - 1.) < 1e-8:
            u_sum += abs(u[i,1]) 
            node_count += 1
    return (u_sum/node_count)

def GetSquareEdgeTangentDoubleTraction(nodes, m0):
    dub_trac_sum = 0.
    node_count = 0
    for i in range(0,nodes.shape[0]):
        if abs(nodes[i,0] - 1.) < 1e-8:
            dub_trac_sum += abs(m0[i]) 
            node_count += 1
    return (dub_trac_sum/node_count)
