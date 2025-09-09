import numpy as np

class eigenspectrum(object):
    """
    A class to process and filter the eigenspectrum (eigenvalues and eigenfunctions)
    obtained from the QEP solver.
    """
    def __init__(self, ev, ef):
        ''' ev = eigenvalues, ef = eigenfuncions '''
        
        self.ev = ev
        self.ef = ef
    
    def pick_first_BZ(self):
        """
        Initializes the eigenspectrum object.

        Args:
            ev (list): A list of complex eigenvalues (kx).
            ef (list): A list of corresponding ngsolve.GridFunction eigenfunctions.
        """
        
        temp1 = []
        temp2 = []
        for i in range(len(self.ev)):
            if round(self.ev[i].real, 3) > -round(np.pi, 3) and round(self.ev[i].real, 3) <= round(np.pi, 3):
                temp1.append(self.ev[i])
                temp2.append(self.ef[i])

        temp1 = np.array(temp1, dtype=complex)
        self.ev_BZ = temp1
        self.ef_BZ = temp2
    
    def generate_eigenspectrum(self, num_ev, ky):
        """
        Generates the final eigenspectrum by selecting physically meaningful modes.

        This method sorts the eigenvalues from the first BZ by their imaginary part
        and then selects a specified number of modes based on physical criteria:
        1. Evanescent/decaying modes: Im(kx) > 0
        2. Forward-propagating modes: Im(kx) ≈ 0 and Re(kx) > 0

        Args:
            num_ev (int): The maximum number of eigenvalues/eigenfunctions to select.
            ky (float): The current ky value (for context, not used in logic).
        """
        # Sort eigenvalues based on their imaginary part to group propagating and
        # evanescent modes together.
        ind = np.argsort(np.imag(self.ev_BZ))
        ev_srt = []
        ef_srt = []
        for i in range(len(self.ev_BZ)):
            ev_srt.append(self.ev_BZ[ind[i]])
            ef_srt.append(self.ef_BZ[ind[i]])

        ctr = 0
        ev = []
        ef = []
        for i in range(len(ev_srt)):
            # Condition for evanescent (decaying) modes in the +x direction.
            # A small tolerance is used via rounding to handle floating point inaccuracies.
            if round(ev_srt[i].imag, 12) > 0:
                if ctr < num_ev:
                    ev.append(ev_srt[i])
                    ef.append(ef_srt[i])
                    ctr += 1
            # Condition for forward-propagating modes (real eigenvalues).
            elif round(ev_srt[i].imag, 12) == 0 and round(ev_srt[i].real, 3) > 0:
                if ctr < num_ev:
                    # For purely real eigenvalues, store them as real numbers.
                    ev.append(ev_srt[i].real)
                    ef.append(ef_srt[i])
                    ctr += 1
                    
        krt_vec = []
        for n in range(len(ev)):
            krt_vec.append((ev[n], ky))

        self.krt = krt_vec
        self.phin = ef