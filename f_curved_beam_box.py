import numpy as np

def f_curved_beam_box(ri, ro, t, ti, to, b):
# Variables d'entrada (segons figura): ri, ro, t, ti, to, b
#   t = suma dels gruixos de les dues parets laterals
# Variables de sortida: radi centroide (rc), radi fibra neutre (rn), àrea (A), i moment de segon ordre (I)
    h = ro - ri
    A = h*t + (b - t)*(ti + to)
    rc = ri + (h**2*t/2 + ti**2*(b - t)/2 + to*(b - t)*(h - to/2)) / A
    rn = A / (b*np.log((ri + ti)/ri) + t*np.log((ro - to)/(ri + ti)) + b*np.log(ro/(ro - to)))
    I = (t*h**3/12      + h*t*(rc - ri - h/2)**2
         + ti**3*(b - t)/12 + ti*(b - t)*(rc - ri - ti/2)**2
         + to**3*(b - t)/12 + to*(b - t)*(rc - ri - (h - to/2))**2)
    return rc, rn, A, I
