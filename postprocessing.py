#%%
from evs_class import *
import pickle
from scipy.io import savemat

#%% Inputs
n = 100 # number of ky values
N = 9 # number of Bloch modes

a1 = np.array([1, 0]) # lattice vector 1
a2 = np.array([1, 2]) # lattice vector 2

#%%
for i in range(n):    
    file_o = 'QEP_data/ky_'+str(i)
    matfile_s = 'Matlab_data/ky_'+str(i)+'.mat'

    # Load the variables obtained by solving QEP
    with open(file_o, "rb") as picklefile:
        (ev, ef, ky, mesh, rho, mu) = pickle.load(picklefile)

    ########################## post-processing ##################################
    # Create an eigenspectrum object to handle filtering
    evs = eigenspectrum(ev, ef)
    # Select modes within the first Brillouin Zone
    evs.pick_first_BZ()
    # Select propagating and evanescent modes
    evs.generate_eigenspectrum(N, ky)

    ##################### lattice-properties ####################################
    # Computes the transformation matrix 'C' for converting lattice position coordinates (x, y) to Cartesian coordinates (u1, u2).
    C = np.column_stack((a1, a2))

    ########################### MATLAB readable form #############################
    # This section interpolates the NGSolve GridFunction solution onto a regular
    # Cartesian grid, and then maps to skew coordinates that is easier to work with in MATLAB.
    inter_x = 101 # Number of interpolation points in x
    inter_y = 101 # Number of interpolation points in y

    x, y = np.meshgrid(np.linspace(0, 1, inter_x), np.linspace(0, 1, inter_y)) # local coordinates
    u = C[0, 0]*x + C[0, 1]*y
    v = C[1, 0]*x + C[1, 1]*y  # global coordinates

    # Initialize arrays to store the interpolated data
    kappa = np.zeros(len(evs.krt), dtype=complex)                   # eigenvalue
    phi = np.zeros((inter_y, inter_x, len(evs.krt)), dtype=complex) # eigenfunction
    G = np.zeros((inter_y, inter_x))                                # shear modulus

    # Loop through the selected modes and evaluate them at each grid point
    for k in range(len(evs.krt)):
        temp_phi = evs.phin[k]
        kappa[k] = evs.krt [k][0]

        for i in range(inter_y):
            for j in range(inter_x):
                phi[i, j, k] = temp_phi(mesh(u[i, j], v[i, j]))
                G[i, j]  = mu(mesh(u[i, j], v[i, j]))
    
    # Save into matlab readable file
    mdict = {'x' : x, 'y' : y, 'phi' : phi, 'G' : G, 'kappa' : kappa, 'ky' : ky}
    savemat(matfile_s, mdict)
    