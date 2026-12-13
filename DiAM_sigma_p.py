import numpy as np
sigma = np.array([[900, 200, 0],
                  [200, 300, 0],
                  [  0,   0, 0]])          # Estat de tensions
p, v = np.linalg.eigh(sigma)              # Valors propis 'p' i vectors propis 'v' (matriu simètrica)
ind = np.argsort(p)[::-1]                 # Ordena de major a menor
p, v = p[ind], v[:, ind]                  # p = [sigma_I, sigma_II, sigma_III]; v[:, i] vector de p[i]
