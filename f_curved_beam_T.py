import numpy as np

def f_curved_beam_T(ri, bi, c1, bo, c2):
# Variables d'entrada (segons figura): ri, bi, c1 (ala interior), bo, c2 (ànima)
# Variables de sortida: radi centroide (rc), radi fibra neutre (rn), àrea (A), i moment de segon ordre (I)
    ro = ri + c1 + c2
    A = bi*c1 + bo*c2
    rc = ri + (bi*c1**2 + 2*bo*c1*c2 + bo*c2**2) / (2*A)
    rn = A / (bi*np.log((ri + c1)/ri) + bo*np.log(ro/(ri + c1)))
    I = (bi*c1**3/12 + bi*c1*(rc - ri - c1/2)**2
         + bo*c2**3/12 + bo*c2*(rc - ri - c1 - c2/2)**2)
    return rc, rn, A, I
