import numpy as np

def f_curved_beam_c(ri, R):
# Variables d'entrada (segons figura): ri, R (radi de la secció)
# Variables de sortida: radi centroide (rc), radi fibra neutre (rn), àrea (A), i moment de segon ordre (I)
    A = np.pi * R**2
    rc = ri + R
    rn = R**2 / (2*(rc - np.sqrt(rc**2 - R**2)))
    I = np.pi * R**4 / 4
    return rc, rn, A, I
