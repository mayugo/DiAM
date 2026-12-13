# -*- coding: utf-8 -*-
"""
DiAM - Exercici 09 (2026): junta cargolada a tallant amb carrega excentrica (4 perns M16, 8.8)
Solucio analitica (perns i placa rigids) i comparacio amb tres models d'elements finits
(gruix de la placa de suport t2 = 3, 30 i 300 mm).

Forces donades com la reaccio que fa cada pern sobre la barra (mateix criteri que el FEM);
sobre el pern actua la força oposada. Eixos: x horitzontal, y vertical.
"""
import os
import numpy as np
import matplotlib.pyplot as plt

# ============================ DADES =====================================
F    = 16e3          # N, força aplicada a la barra (cap avall)
e    = 425.          # mm, excentricitat: distància de F al centroide O dels perns
xb   = 75.           # mm
yb   = 60.           # mm
t1   = 15.           # mm, gruix de la barra
t2s  = [3., 30., 300.]   # mm, gruixos de la placa de suport (models FEM 1, 2 i 3)
d    = 16.           # mm, pern M16
Sy_b = 640.          # MPa, pern 8.8
Sy_p = 355.          # MPa, acer S355
K_SSY = 0.577        # S_sy = 0.577 S_y
SF_MIN = 1.5

noms = ['A', 'B', 'C', 'D']
xy   = np.array([[xb, -yb], [xb, yb], [-xb, yb], [-xb, -yb]])   # coordenades respecte a O

# Resultats del FEM (ANSYS): per a cada pern [Fx, Fy, Fz, |F|] en N
FEM = [
    np.array([[ 12429., 17363., 76.687, 21354.],      # model 1 (t2 = 3 mm)
              [-12428., 17539., -87.044, 21496.],
              [ -7896.4, -9478.8, -21.972, 12337.],
              [  7895.4, -9423.7, 32.33, 12294.]]),
    np.array([[ 19714., 15278., -413.51, 24945.],      # model 2 (t2 = 30 mm)
              [-19605., 15292., 418.3, 24867.],
              [ -6451.1, -7272., -33.175, 9721.1],
              [  6342.1, -7298.3, 28.384, 9668.9]]),
    np.array([[ 31760., 11676., -886.62, 33850.],      # model 3 (t2 = 300 mm)
              [-31778., 11627., 885.23, 33849.],
              [ -3647.2, -3665.6, -64.113, 5171.4],
              [  3665., -3637.5, 65.494, 5164.1]]),
]

# ============================ FUNCIO (apartat 2) ========================
def forces_perns(xy, F, xF):
    """Força de cada pern (reaccio sobre la barra) per a n perns iguals.
    xy: coordenades (n,2); F: força vertical cap avall; xF: abscissa de la seva linia d'acció."""
    O  = xy.mean(axis=0)                  # centroide (perns iguals)
    r  = xy - O
    M  = F*(xF - O[0])                    # moment respecte al centroide
    Fp = np.tile([0., F/len(xy)], (len(xy), 1))             # primari, cap amunt
    Fs = M*np.column_stack([-r[:, 1], r[:, 0]])/np.sum(r**2)  # secundari, perpendicular a r
    return Fp + Fs, Fp, Fs, O, M

# ============================ APARTAT 1 i 2: analitic ===================
Fan, Fp, Fs, O, M = forces_perns(xy, F, e)
mod_an = np.hypot(Fan[:, 0], Fan[:, 1])
print('Moment M = %.0f N·m,  F\' = %.0f N,  F\'\' = %.0f N' % (M/1e3, F/4, np.hypot(*Fs[0])))
print('\nANALITIC   Fx [N]    Fy [N]    |F| [N]')
for i in range(4):
    print('  %s   %9.0f %9.0f %9.0f' % (noms[i], Fan[i, 0], Fan[i, 1], mod_an[i]))
print('Equilibri: sum Fy = %.0f N,  sum Fx = %.0f N,  moment = %.0f N·mm (F·e = %.0f)'
      % (Fan[:, 1].sum(), Fan[:, 0].sum(), np.sum(xy[:, 0]*Fan[:, 1] - xy[:, 1]*Fan[:, 0]), F*e))

# Hipotesi 2: nomes actuen els dos perns de la dreta (A i B, els mes propers a la carrega)
Fan2, Fp2, Fs2, O2, M2 = forces_perns(xy[:2], F, e)
mod_an2 = np.hypot(Fan2[:, 0], Fan2[:, 1])
print('\nHIPOTESI 2 (nomes A i B): centroide (%.0f, %.0f) mm, M = %.0f N·m' % (O2[0], O2[1], M2/1e3))
for i in range(2):
    print('  %s   %9.0f %9.0f %9.0f' % (noms[i], Fan2[i, 0], Fan2[i, 1], mod_an2[i]))

# ============================ APARTAT 3: FEM ============================
print('\nFEM')
for k in range(3):
    fx, fy, fz, fm = FEM[k].T
    print('t2 = %3.0f mm: sum Fy = %.0f N, sum Fx = %.1f N, moment = %.0f N·mm, Fz/|F| max = %.1f %%'
          % (t2s[k], fy.sum(), fx.sum(), np.sum(xy[:, 0]*fy - xy[:, 1]*fx), 100*np.max(np.abs(fz)/fm)))
    for i in range(4):
        print('  %s   %9.0f %9.0f %9.0f' % (noms[i], fx[i], fy[i], fm[i]))

# ============================ APARTAT 4: comparacio =====================
Fmax_an, Fmin_an = mod_an.max(), mod_an.min()
Fmax = np.array([m[:, 3].max() for m in FEM])
Fmin = np.array([m[:, 3].min() for m in FEM])
param = (np.array(t2s)/t1)**3
print('\nCOMPARACIO  (t2/t1)^3   Fmax [N]  Fmax/Fan   Fmin [N]  Fmin/Fan')
print('  analitic  %9s %9.0f %9s %9.0f %9s' % ('-', Fmax_an, '-', Fmin_an, '-'))
for k in range(3):
    print('  FEM %d     %9.4g %9.0f %9.3f %9.0f %9.3f' % (k+1, param[k], Fmax[k], Fmax[k]/Fmax_an, Fmin[k], Fmin[k]/Fmin_an))

# ============================ APARTAT 5: factors de seguretat ===========
A_d  = np.pi*d**2/4
S_sy = K_SSY*Sy_b
forces = np.concatenate(([Fmax_an, mod_an2.max()], Fmax))        # hipotesi 1, hipotesi 2 i 3 FEM
tau  = forces/A_d
sig  = forces/(d*t1)
SF_a = S_sy/tau            # tallant del pern
SF_b = Sy_b/sig            # aixafament del pern
SF_c = Sy_p/sig            # aixafament de la platina
SF_d = Sy_p/(forces[2:]/(d*np.array(t2s)))   # (informatiu) aixafament de la placa de suport (FEM)
print('\nSF          analitic   FEM1   FEM2   FEM3')
print('  F max [kN]  ', np.round(forces/1e3, 2))
print('  tau [MPa]   ', np.round(tau, 1))
print('  sigma [MPa] ', np.round(sig, 1))
print('  SF tallant  ', np.round(SF_a, 2))
print('  SF aix.pern ', np.round(SF_b, 2))
print('  SF aix.plat.', np.round(SF_c, 2))
print('  SF aix.suport (informatiu)', np.round(SF_d, 2))

# ============================ FIGURES ===================================
os.makedirs('figures', exist_ok=True)
plt.rcParams.update({'font.size': 14})
ESC = 400.            # N per mm de vector dibuixat
titols = ['Analític (hipòtesis 1 i 2)'] + [r'FEM, $t_2=%d$ mm' % t for t in t2s]
fig, axs = plt.subplots(2, 2, figsize=(9.5, 7.8), sharex=True, sharey=True)
for j, ax in enumerate(axs.flatten()):
    ax.plot(xy[:, 0], xy[:, 1], 'kx')
    for i in range(4):
        ax.text(xy[i, 0], xy[i, 1]-8, noms[i], ha='center', va='top')
        # hipotesi 1 (magenta), hipotesi 2 (taronja) i FEM (negre); en tots els gràfics
        ax.quiver(xy[i, 0], xy[i, 1], Fan[i, 0], Fan[i, 1], angles='xy', scale_units='xy', scale=ESC,
                  color='m', width=0.008)
        if i < 2:
            ax.quiver(xy[i, 0], xy[i, 1], Fan2[i, 0], Fan2[i, 1], angles='xy', scale_units='xy', scale=ESC,
                      color='darkorange', width=0.008)
        if j > 0:
            ax.quiver(xy[i, 0], xy[i, 1], FEM[j-1][i, 0], FEM[j-1][i, 1], angles='xy', scale_units='xy',
                      scale=ESC, color='k', width=0.008)
    ax.text(3, 3, 'O', ha='left', va='bottom')
    ax.axhline(0, color='k', lw=0.5, ls='--'); ax.axvline(0, color='k', lw=0.5, ls='--')
    ax.set_aspect('equal'); ax.set_xlim(-220, 220); ax.set_ylim(-150, 150)
    ax.set_title(titols[j], fontsize=12); ax.grid(ls='--', lw=0.4)
    if j >= 2: ax.set_xlabel('x (mm)')
    if j % 2 == 0: ax.set_ylabel('y (mm)')
plt.tight_layout()
fig.savefig('figures/DiAM_09_vectors.pdf'); fig.savefig('figures/DiAM_09_vectors.png', dpi=200)
plt.close(fig)

fig, ax = plt.subplots(figsize=(7.5, 5.4))
ax.semilogx(param, Fmax/1e3, 'ko-', label='FEM: pern més carregat')
ax.semilogx(param, Fmin/1e3, 'ks--', label='FEM: pern menys carregat')
ax.axhline(Fmax_an/1e3, color='m', ls='-', lw=1.5, label='hipòtesi 1: més carregat')
ax.axhline(Fmin_an/1e3, color='m', ls='--', lw=1.5, label='hipòtesi 1: menys carregat')
ax.axhline(mod_an2.max()/1e3, color='darkorange', ls='-', lw=1.5, label='hipòtesi 2: més carregat')
ax.axhline(0, color='darkorange', ls='--', lw=1.5, label='hipòtesi 2: menys carregat')
ax.set_ylim(-2, 52)
ax.set_xlabel(r'$(t_2/t_1)^3$'); ax.set_ylabel('força al pern (kN)')
ax.grid(ls='--', lw=0.4)
ax.legend(fontsize=11, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2)
plt.tight_layout()
fig.savefig('figures/DiAM_09_rigidesa.pdf', bbox_inches='tight'); fig.savefig('figures/DiAM_09_rigidesa.png', dpi=200, bbox_inches='tight')
plt.close(fig)
