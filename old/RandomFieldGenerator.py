import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy.special import erf

def cdf(x,mu,sigma):
    """
        CDF of normal distribution
    """
    return 0.5*(1+erf((x-mu)/(sigma*np.sqrt(2.0))))

def RFG3D(Lx, Ly, Lz, b, Nx, Ny, Nz):
    """
        Nx - correspond to x axis ~ indices
        Ny - correspond to y axis ~ indices
        Nz - correspond to z axis ~ indices
        Lx- domain size along x - dir
        Ly- domain size along y - dir
        Lz- domain size along z - dir
        b - isotropic correlation length for EXPONENTIAL KERNEL
    """
    
    u = np.ones((Nz,Ny,Nx))
    v = np.ones((Nz,Ny,Nx))
    z = u + 1j*v
    
    # creating flags for the filling algorithm
    z = 9999.0*z
    pi = 3.141592654
    
    # Nequist  = 0,1 depending on existence of Nequist
    # This helps to create indexes for the coef matrix
    if(np.mod(Nx,2)==1):
        armlengthx = int((Nx-1)/2)
        Nequistx = 0
    else:
        armlengthx = int((Nx-2)/2)
        Nequistx = 1
   
    if(np.mod(Ny,2)==1):
        armlengthy = int((Ny-1)/2)
        Nequisty = 0
    else:
        armlengthy = int((Ny-2)/2)
        Nequisty = 1
        
    if(np.mod(Nz,2)==1):
        armlengthz = int((Nz-1)/2)
        Nequistz = 0
    else:
        armlengthz = int((Nz-2)/2)
        Nequistz = 1

    # dwx, dwy, dwz ~ grid units in the Fourier Space
    dwx = 2.0*pi/Lx
    dwy = 2.0*pi/Ly
    dwz = 2.0*pi/Lz
    
    coef =  np.zeros((Nz,Ny,Nx))
    # The filling algorithm (to create conjugate sym. matrix)
    for rz in range(1,(Nz+1)):
        for ry in range(1,(Ny+1)):
            for rx in range(1,(Nx+1)):
                # indices of the conjugate values
                rzcomp = np.mod(Nz - rz + 1, Nz) + 1
                rycomp = np.mod(Ny - ry + 1, Ny) + 1
                rxcomp = np.mod(Nx - rx + 1, Nx) + 1
           
                iz = int(rz - (armlengthz + 1))
                iy = int(ry - (armlengthy + 1))
                ix = int(rx - (armlengthx + 1))
           
                # coordinate of the point in K-space
                wz = iz*dwz
                wy = iy*dwy
                wx = ix*dwx
           
                # modify iz,iy,ix to calculate the position the values (wx,wy,wz) in coef
                # matrix (Nz,Ny,Nx). This is based on the periodicity assumption of the K-space
                # i.e. (iz,iy,ix) ~ (iz+-Nz, iy+-Ny, ix+-Nx)"
                if( iz < 0 ):
                    iz = int(Nz + iz)
               
                if( iy < 0 ):
                    iy = int(Ny + iy)
               
                if( ix < 0 ):
                    ix = int(Nx + ix)
               
                iz = iz+1
                iy = iy+1
                ix = ix+1
           
                # S is derived from spectral Power density S(wx,wy,wz)
                # This of type Matern-class kernel 
                # v = 1/2 - i.e. exponential
                d = np.sqrt((wx**2) + (wy**2) + (wz**2))
               
               
                S = (1/(pi*pi*b))*((1/((1/b)**2 + d**2))**2.0)
           
                coef[int(iz-1),int(iy-1),int(ix-1)] = np.sqrt(0.5*dwx*dwy*dwz*S)
           
                if(z[rz-1,ry-1,rx-1] == 9999.0*(1+1j*1)):
                    z[rz-1,ry-1,rx-1] = np.random.normal(0.0,1.0) + 1j*(np.random.normal(0.0,1.0))
                    z[rzcomp-1, rycomp-1, rxcomp-1] = np.conj(z[rz-1,ry-1,rx-1])
               
                    if((rz == rzcomp) and (ry == rycomp) and (rx == rxcomp)):
                        #sqrt(2) is required to rescale the RV
                   
                        z[rz-1, ry-1, rx-1] = 0.5*(z[rz-1, ry-1, rx-1] +
                                np.conj(z[rz-1, ry-1, rx-1]))*np.sqrt(2)
    
    coef[0,0] = 0
    Mat = np.multiply(coef,z)
    
    Y = int(Nx*Ny*Nz)*np.fft.ifftn(Mat)
    
    return np.real(Y)

def SaveSquareDeviationPlot(uniform_data, SideLength, Filename):
    """
        Create a square 2D plot of the field
    """
    fig = plt.figure()
    fig.add_subplot(1,1,1)
    ax = plt.gca()
    field_extents = (0., SideLength, 0., SideLength)
    im = plt.imshow(uniform_data[:,:,0].T, extent=field_extents, origin='lower')
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="5%",pad=0.05)
    plt.colorbar(im, cax)
    ax.set_xticks([])
    ax.set_yticks([])
    plt.tight_layout()
    plt.savefig(Filename, dpi=300)
    plt.close(fig)

def GenerateRandom2DSquareField(SideLength, NumberOfElementsPerSide, CorrelationLength, ScaleFactor):
    """
        Assumes the Bottom right corner is at (0, 0, 0).
        Leaves margin_parameter, m, to be 3
    """

    # Domain lengths
    Lx0 = SideLength
    Ly0 = SideLength
    Lz0 = 1.
    
    # Number of elements in each direction
    Nx0 = NumberOfElementsPerSide
    Ny0 = NumberOfElementsPerSide
    Nz0 = 1

    m = 3 # margin_parameter
    b = CorrelationLength # length scale
    
    # NOE defines the no. of elements in the model
    NOE = Nx0*Ny0*Nz0

    # dx, dy, dz are grid units ~ i.e. the size of the rectangular mesh element
    dx = Lx0/Nx0
    dy = Ly0/Ny0
    dz = Lz0/Nz0

    # Lx, Ly, Lz are the domain lengths along x,y,z direction in Randon Field model
    Lx = 0.0
    Ly = 0.0
    Lz = 0.0

    # No. of elements to be added to create boundary margins
    adddx = np.ceil(m*b/dx)
    adddy = np.ceil(m*b/dy)
    adddz = np.ceil(m*b/dz)

    Lx = Lx0 + 2*adddx*dx
    Ly = Ly0 + 2*adddy*dy
    Lz = Lz0 + 2*adddz*dz

    # Nx, Ny, Nz are the modified number of elements in the random field model
    Nx = int(Nx0 + int(2*adddx))
    Ny = int(Ny0 + int(2*adddy))
    Nz = int(Nz0 + int(2*adddz))

    # Generate the random field
    RFfull = RFG3D(Lx, Ly, Lz, b, Nx, Ny, Nz)

    # Cut out the required portion - to make it aperiodic
    RF = RFfull[int(adddz):int(Nz0 + adddz), int(adddy):int(Ny0 + adddy), int(adddx):int(Nx0 + adddx)]
    RF = np.swapaxes(RF, 0, 2) # Vineet arranged it oddly
    
    uniform_data = cdf(RF, 0., 1.0)
    uniform_data[:,:,:] -= np.mean(uniform_data[:,:,:]) # Uniform data is considered to be the deviation from the average
    uniform_data[:,:,:] *= ScaleFactor # Scale the deviations from the mean

    # Write the file to the Results folder (header commented out)
    #File = "../Results/RFG.txt"
    #with open(File, 'w') as f:
        #f.write("%15e, %15e, %15e, %15e, %15e, %15e, %d, %d, %d,\n"%(xi,yi,zi,dx,dy,dz,RF.shape[0],RF.shape[1],RF.shape[2]))
        #for i in range(uniform_data.shape[2]):
            #for j in range(uniform_data.shape[1]):
                #for k in range(RF.shape[0]):
                    #f.write("%15e,"%(uniform_data[k,j,i]))
                #f.write("\n")
            #f.write("\n")

    PlotFile = "../Results/Plots/RFG-Slice.png"
    SaveSquareDeviationPlot(uniform_data, SideLength, PlotFile)





