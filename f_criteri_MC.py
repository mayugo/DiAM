def f_criteri_MC(S_ut, S_uc, sigma_A, sigma_B):
# Calcula el coeficient de seguretat a trencament pel criteri de Coulomb-Mohr:
#   S_ut : resistència última a tracció
#   S_uc : resistència última a compressió
#   sigma_A = tensio principal major
#   sigma_B = tensio principal menor

#   Retorna:
#   SF : coeficient de seguretat
#   mode : mode de fallada ('tensile', 'compression', 'TC')

    if sigma_A < sigma_B:     # Ordena correctament les tensions: sigma_A ≥ sigma_B
        sigma_A, sigma_B = sigma_B, sigma_A

    if sigma_A >= 0 and sigma_B >= 0:
        SF = S_ut / sigma_A
        mode = 'tensile'
    elif sigma_A <= 0 and sigma_B <= 0:
        SF = S_uc / abs(sigma_B)
        mode = 'compression'
    else:
        SF = 1.0 / (sigma_A / S_ut - sigma_B / S_uc)
        mode = 'TC'

    return SF, mode