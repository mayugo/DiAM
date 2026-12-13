"""Gràfics de factors de concentració de tensió K_t per al llibre de DiAM.

Cada funció genera un PDF (gràfic + dibuix de la peça). Les corbes es calculen
amb les fórmules de W. D. Pilkey, Peterson's Stress Concentration Factors,
2a ed., Wiley, 1997 (ajustos polinòmics que acompanyen cada gràfic).
Els valors de D/d, h/r, etc. i els eixos són els dels gràfics del Shigley (Taula A-15).
"""
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch, Arc, Ellipse, Circle

# ------------------------------------------------------------------ estil
USETEX = False          # True: textos amb LaTeX (mathpazo), com el llibre
plt.rcParams.update({
    "text.usetex": USETEX,
    "text.latex.preamble": r"\usepackage{mathpazo}",
    "font.family": "serif",
    "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9,
    "axes.linewidth": 0.6,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3, "ytick.major.size": 3,
})
TARONJA, FONS = "#FF6600", "#FFE6D5"
MIDA = (4.1, 2.835)         # polzades
DIR = "."
GRUIX, PUNTA = 1.5, 10      # gruix i punta de les fletxes de càrrega (F, M, T)

# ------------------------------------------------------------------ eines
def polinomi_peterson(C, x):
    """K = C1 + C2 x + C3 x^2 + C4 x^3"""
    return C[0] + C[1]*x + C[2]*x**2 + C[3]*x**3

def coeficients(taula, tr):
    """taula: llista de (tr_min, tr_max, [[a,b,c] per C1..C4]) amb Ci = a + b sqrt(t/r) + c t/r"""
    for tmin, tmax, coef in taula:
        if tmin <= tr <= tmax:
            return [a + b*np.sqrt(tr) + c*tr for a, b, c in coef]
    # fora del rang de validesa: s'extrapola amb el tram més proper
    tmin, tmax, coef = taula[0] if tr < taula[0][0] else taula[-1]
    return [a + b*np.sqrt(tr) + c*tr for a, b, c in coef]

def valid(taula, tr):
    return taula[0][0] <= tr <= taula[-1][1]

def corba(Kfun, xs):
    """avalua Kfun(x) i retorna només els punts vàlids"""
    xv, yv = [], []
    for x in xs:
        k = Kfun(x)
        if k is not None and np.isfinite(k):
            xv.append(x); yv.append(k)
    return np.array(xv), np.array(yv)

def eixos(xlabel, ylabel, xlim, ylim, xticks, yticks):
    fig, ax = plt.subplots(figsize=MIDA)
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    ax.set_xticks(xticks); ax.set_yticks(yticks)
    ax.set_xlabel(xlabel, labelpad=1, fontsize=8); ax.set_ylabel(ylabel, labelpad=2, fontsize=8)
    ax.tick_params(labelsize=8)
    for eix, tk in ((ax.xaxis, xticks), (ax.yaxis, yticks)):        # el zero s'escriu «0»
        dec = max(0, -int(np.floor(np.log10(tk[1]-tk[0]) + 1e-9)))
        eix.set_major_formatter(matplotlib.ticker.FuncFormatter(
            lambda v, p, dec=dec: "0" if abs(v) < 1e-12 else f"{v:.{dec}f}"))
    ax.grid(True, color="0.85", lw=0.45)
    ax.xaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator(2))
    ax.grid(True, which="minor", color="0.93", lw=0.35)
    return fig, ax

def etiqueta(ax, x, y, text, xt, yt):
    ax.annotate(text, xy=(x, y), xytext=(xt, yt), fontsize=7.5, ha="center", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.4, shrinkA=0, shrinkB=1))

def dibuix(fig, rect):
    a = fig.add_axes(rect); a.set_aspect("equal"); a.axis("off"); return a

def dibuix_zona(fig, ax, x0, x1, y0, y1):
    """eixos per al dibuix dins la zona lliure del gràfic, donada en coordenades de dades"""
    fig.canvas.draw()
    p0 = fig.transFigure.inverted().transform(ax.transData.transform((x0, y0)))
    p1 = fig.transFigure.inverted().transform(ax.transData.transform((x1, y1)))
    a = fig.add_axes([p0[0], p0[1], p1[0]-p0[0], p1[1]-p0[1]])
    a.set_aspect("equal"); a.set_anchor("C"); a.axis("off"); return a

def text_corba(ax, x, y, txt, rot=0):
    ax.text(x, y, txt, fontsize=7.5, ha="center", va="center", rotation=rot,
            bbox=dict(fc="white", ec="none", pad=0.4))

def fletxa(a, p0, p1):
    a.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=PUNTA, lw=GRUIX, color="k"))

def cota(a, p0, p1, text, off):
    a.add_patch(FancyArrowPatch(p0, p1, arrowstyle="<|-|>", mutation_scale=5, lw=0.45, color="k"))
    a.text((p0[0]+p1[0])/2+off[0], (p0[1]+p1[1])/2+off[1], text, ha="center", va="center", fontsize=8)

def moment(a, x, s, R=0.8, y0=0.0):
    """parell de flexió en el pla del dibuix: arc al costat de l'extrem x.
    s = -1 extrem esquerre, +1 extrem dret; tots dos amb la punta cap avall (parell equilibrat)."""
    a.add_patch(FancyArrowPatch((x, y0+R*1.05), (x, y0-R*1.05), connectionstyle=f"arc3,rad={-0.45*s}",
                                arrowstyle="-|>", mutation_scale=PUNTA, lw=GRUIX, color="k"))

def parell_torsor(a, x, s, R=0.8):
    """parell torsor: el·lipse estreta al voltant de l'eix (~300°) amb punta de fletxa;
    s = +1 / -1 dona sentits oposats (dos extrems amb s oposat = parell equilibrat)."""
    e, h = 0.3*R, 1.3*R
    t = np.radians(np.linspace(-150, 150, 60)) * s
    xs, ys = x + e*np.cos(t), h*np.sin(t)
    a.plot(xs[:-4], ys[:-4], color="k", lw=GRUIX)
    a.add_patch(FancyArrowPatch((xs[-5], ys[-5]), (xs[-1], ys[-1]), arrowstyle="-|>",
                                mutation_scale=PUNTA, lw=GRUIX, color="k", shrinkA=0, shrinkB=0))

def trencament(a, x, h, s):
    """trencament d'eix massís (corba en S i lòbul ombrejat).
    x: posició; h: radi; s = -1 extrem esquerre, +1 dret."""
    w = 0.12*h + 0.04
    y = np.linspace(h, -h, 40)
    xs = x - s*w*np.sin(np.pi*y/h)                    # contorn en S: tanca el cos (taronja clar)
    yl = np.linspace(h, 0, 20)
    xl = x + s*w*np.sin(np.pi*yl/h)                   # mitja S: tanca només el lòbul (taronja fosc)
    return list(zip(xs, y)), list(zip(xl, yl)), list(zip(x - s*w*np.sin(np.pi*yl/h), yl))

def eix_espatlla(a, X0=-1.9, X1=1.9, xs=-0.05, R=0.8, rp=0.5, rf=0.17, placa=False):
    """eix rodó amb espatlla: vista normalitzada (2D), extrems amb trencament d'eix.
    Arrodoniment còncau de radi rf (centre a (xs+rf, rp+rf)); la cara de l'espatlla és a x = xs."""
    tf = np.linspace(0, np.pi/2, 12)
    sup = [(xs+rf-rf*np.cos(t), rp+rf-rf*np.sin(t)) for t in tf]       # (xs, rp+rf) -> (xs+rf, rp)
    if placa:   # placa plana: extrems rectes
        Esq, Dre = [(X0, R), (X0, -R)], [(X1, rp), (X1, -rp)]
    else:
        Esq, Lesq, Cesq = trencament(a, X0, R, -1)
        Dre, Ldre, Cdre = trencament(a, X1, rp, +1)
    pts = Esq + [(xs, -R), (xs, -(rp+rf))] + [(x, -y) for x, y in sup] + Dre[::-1] + sup[::-1] + [(xs, rp+rf), (xs, R)]
    a.add_patch(Polygon(pts, fc=FONS, ec=TARONJA, lw=1.1, joinstyle="round"))
    if not placa:
        for L, C in [(Lesq, Cesq), (Ldre, Cdre)]:                     # lòbuls del trencament
            a.add_patch(Polygon(C + L[::-1], fc=TARONJA, alpha=0.30, ec="none"))
            a.plot(*zip(*L), color=TARONJA, lw=0.8)
        a.plot([xs, xs], [-R, R], color=TARONJA, lw=0.8)              # aresta de la cara de l'espatlla
    cota(a, (-1.1, -R), (-1.1, R), r"$D$", (-0.25, 0))
    cota(a, (1.15, -rp), (1.15, rp), r"$d$", (-0.22, 0))
    cota_r(a, (xs+rf-rf*np.cos(np.pi/4), rp+rf-rf*np.sin(np.pi/4)))

def cota_ext(a, x, y0, y1, text, l=0.35):
    """cota petita: fletxes per fora apuntant cap a les línies de referència, etiqueta a l'esquerra"""
    st = dict(arrowstyle="-|>", mutation_scale=5, lw=0.45, color="k", shrinkA=0, shrinkB=0)
    a.add_patch(FancyArrowPatch((x, y1+l), (x, y1), **st))
    a.add_patch(FancyArrowPatch((x, y0-l), (x, y0), **st))
    a.plot([x, x], [y0, y1], color="k", lw=0.45)
    a.text(x-0.1, (y0+y1)/2, text, ha="right", va="center", fontsize=8)

def cota_r(a, p):
    """fletxa de la cota del radi r, amb l'etiqueta a la dreta de l'extrem superior"""
    q = (p[0]+0.45, p[1]+0.5)
    a.add_patch(FancyArrowPatch(q, p, arrowstyle="-|>", mutation_scale=5, lw=0.45, color="k", shrinkA=0, shrinkB=0))
    a.text(q[0]+0.06, q[1], r"$r$", fontsize=8, ha="left", va="center")

def eix_recte(a, y0=0.0, R=0.8, X0=-1.9, X1=1.9):
    """eix rodó de diàmetre constant, amb trencament normalitzat als dos extrems"""
    Esq, Lesq, Cesq = trencament(a, X0, R, -1)
    Dre, Ldre, Cdre = trencament(a, X1, R, +1)
    mou = lambda P: [(x, y + y0) for x, y in P]
    a.add_patch(Polygon(mou(Esq + Dre[::-1]), fc=FONS, ec=TARONJA, lw=1.1, joinstyle="round"))
    for L, C in [(Lesq, Cesq), (Ldre, Cdre)]:
        a.add_patch(Polygon(mou(C + L[::-1]), fc=TARONJA, alpha=0.30, ec="none"))
        a.plot(*zip(*mou(L)), color=TARONJA, lw=0.8)

def zigzag(a, x0, x1, y, amp=0.08, n=2):
    """línia de trencament d'una placa (zig-zag)"""
    xs = np.linspace(x0, x1, 4*n+1); ys = y + amp*np.array([0, 1, 0, -1]*n + [0])
    return list(zip(xs, ys))

def eix_ranura(a, R=0.8, rn=0.28, X0=-1.9, X1=1.9):
    """eix rodó amb una ranura en U de radi rn (d = D - 2 rn), extrems amb trencament"""
    Esq, Lesq, Cesq = trencament(a, X0, R, -1)
    Dre, Ldre, Cdre = trencament(a, X1, R, +1)
    t = np.linspace(np.pi, 2*np.pi, 30)
    dalt = [(-rn, R)] + [(rn*np.cos(u), R + rn*np.sin(u)) for u in t] + [(rn, R)]
    baix = [(x, -y) for x, y in dalt]                       # d'esquerra a dreta
    a.add_patch(Polygon(Esq + baix + Dre[::-1] + dalt[::-1], fc=FONS, ec=TARONJA, lw=1.1, joinstyle="round"))
    for L, C in [(Lesq, Cesq), (Ldre, Cdre)]:
        a.add_patch(Polygon(C + L[::-1], fc=TARONJA, alpha=0.30, ec="none"))
        a.plot(*zip(*L), color=TARONJA, lw=0.8)
    for xx in (-rn, rn): a.plot([xx, xx], [-R, R], color=TARONJA, lw=0.8)   # vores de la ranura
    cota(a, (-1.1, -R), (-1.1, R), r"$D$", (-0.25, 0))
    for yy in (R-rn, -(R-rn)): a.plot([0, 1.1], [yy, yy], color="k", lw=0.35)
    cota(a, (1.0, -(R-rn)), (1.0, R-rn), r"$d$", (-0.2, 0))
    cota_r(a, (rn*np.cos(-3*np.pi/4), R + rn*np.sin(-3*np.pi/4)))

def eix_ranura_plana(a, R=0.8, t=0.3, w=1.2, rf=0.12, X0=-1.9, X1=1.9):
    """eix rodó amb ranura de fons pla (amplada a = w, profunditat t, arrodoniments rf al fons)"""
    Esq, Lesq, Cesq = trencament(a, X0, R, -1)
    Dre, Ldre, Cdre = trencament(a, X1, R, +1)
    h = w/2; yb = R - t
    u1 = np.linspace(np.pi, 1.5*np.pi, 12); u2 = np.linspace(1.5*np.pi, 2*np.pi, 12)
    dalt = [(-h, R), (-h, yb+rf)] + [(-h+rf+rf*np.cos(u), yb+rf+rf*np.sin(u)) for u in u1] + \
           [(h-rf+rf*np.cos(u), yb+rf+rf*np.sin(u)) for u in u2] + [(h, yb+rf), (h, R)]
    baix = [(x, -y) for x, y in dalt]
    a.add_patch(Polygon(Esq + baix + Dre[::-1] + dalt[::-1], fc=FONS, ec=TARONJA, lw=1.1, joinstyle="round"))
    for L, C in [(Lesq, Cesq), (Ldre, Cdre)]:
        a.add_patch(Polygon(C + L[::-1], fc=TARONJA, alpha=0.30, ec="none"))
        a.plot(*zip(*L), color=TARONJA, lw=0.8)
    for xx in (-h, h): a.plot([xx, xx], [-R, R], color=TARONJA, lw=0.8)       # vores de la ranura
    cota(a, (-1.45, -R), (-1.45, R), r"$D$", (-0.25, 0))
    cota(a, (0.15, -yb), (0.15, yb), r"$d$", (-0.2, 0))
    for xx in (-h, h): a.plot([xx, xx], [R+0.1, R+0.7], color="k", lw=0.35)
    cota(a, (-h, R+0.6), (h, R+0.6), r"$a$", (0, 0.22))
    a.plot([h-rf, h+0.55], [yb, yb], color="k", lw=0.35); a.plot([h, h+0.55], [R, R], color="k", lw=0.35)
    cota_ext(a, h+0.45, yb, R, r"$t$", l=0.3)
    cota_r(a, (-h+rf-rf*np.cos(np.pi/4), yb+rf-rf*np.sin(np.pi/4)))

def placa_forat(a, y0=0.0, R=0.8, rh=0.32, X0=-1.9, X1=1.9, cotes=True):
    """placa plana (vista en planta) amb forat transversal de diàmetre 2 rh"""
    a.add_patch(Polygon([(X0, y0-R), (X1, y0-R), (X1, y0+R), (X0, y0+R)], fc=FONS, ec=TARONJA, lw=1.1))
    a.add_patch(Circle((0, y0), rh, fc="white", ec=TARONJA, lw=1.1))
    if cotes:
        cota(a, (-1.1, y0-R), (-1.1, y0+R), r"$w$", (-0.25, 0))
        for yy in (y0-rh, y0+rh):
            a.plot([0, 1.0], [yy, yy], color="k", lw=0.35)
        cota(a, (0.95, y0-rh), (0.95, y0+rh), r"$d$", (-0.2, 0))

def placa_osques(a, R=0.8, rn=0.3, X0=-1.9, X1=1.9):
    """placa plana amb dues osques en U oposades de radi rn (d = w - 2 rn)"""
    t = np.linspace(np.pi, 2*np.pi, 30)
    dalt = [(X0, R), (-rn, R)] + [(rn*np.cos(u), R + rn*np.sin(u)) for u in t] + [(rn, R), (X1, R)]
    baix = [(x, -y) for x, y in dalt[::-1]]
    a.add_patch(Polygon(dalt + baix, fc=FONS, ec=TARONJA, lw=1.1, joinstyle="round"))
    cota(a, (-1.1, -R), (-1.1, R), r"$w$", (-0.25, 0))
    for yy in (R-rn, -(R-rn)):
        a.plot([0, 0.8], [yy, yy], color="k", lw=0.35)
    cota(a, (0.75, -(R-rn)), (0.75, R-rn), r"$d$", (-0.2, 0))
    cota_r(a, (rn*np.cos(np.pi*5/4), R + rn*np.sin(np.pi*5/4)))

def desa(fig, nom):
    fig.savefig(f"{DIR}/{nom}.pdf", bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)

# ------------------------------------------------------------------ dades Pilkey 1997, capítol 3
# Chart 3.4: eix amb espatlla a tracció. sigma_nom = 4P/(pi d^2)
T34 = [(0.1, 2.0,  [[0.926, 1.157, -0.099], [0.012, -3.036, 0.961], [-0.302, 3.977, -1.744], [0.365, -2.098, 0.878]]),
       (2.0, 20.0, [[1.200, 0.860, -0.022], [-1.805, -0.346, -0.038], [2.198, -0.486, 0.165], [-0.593, -0.028, -0.106]])]
# Chart 3.10: eix amb espatlla a flexió. sigma_nom = 32M/(pi d^3)
T310 = [(0.1, 2.0,  [[0.947, 1.206, -0.131], [0.022, -3.405, 0.915], [0.869, 1.777, -0.555], [-0.810, 0.422, -0.260]]),
        (2.0, 20.0, [[1.232, 0.832, -0.008], [-3.813, 0.968, -0.260], [7.423, -4.868, 0.869], [-3.839, 3.070, -0.600]])]
# Chart 3.12: eix amb espatlla a torsió. tau_nom = 16T/(pi d^3)
T312 = [(0.25, 4.0, [[0.905, 0.783, -0.075], [-0.437, -1.969, 0.553], [1.557, 1.073, -0.578], [-1.061, 0.171, 0.086]])]

def Kt_espatlla(taula, Dd, rd):
    tr = (Dd - 1)/(2*rd)              # t/r amb t = (D-d)/2
    C = coeficients(taula, tr)
    if C is None: return None
    return polinomi_peterson(C, (Dd - 1)/Dd)   # 2t/D

def familia(ax, taula, dominis):
    """dominis = {D/d: (r/d min, r/d max)} llegits dels gràfics del Shigley"""
    res = {}
    for Dd, (x0, x1) in dominis.items():
        rd = np.linspace(x0, x1, 400)
        x, y = corba(lambda r: Kt_espatlla(taula, Dd, r), rd)
        ok = np.array([valid(taula, (Dd-1)/(2*r)) for r in x])
        ax.plot(np.where(ok, x, np.nan), y, color="k", lw=1.0)                 # dins del rang de Peterson
        if (~ok).any():                                                         # extrapolat: discontinu
            m = ~ok; m[1:] |= ~ok[:-1]; m[:-1] |= ~ok[1:]
            ax.plot(np.where(m, x, np.nan), y, color="k", lw=0.8, ls=(0, (3, 2)))
            print(f"  D/d={Dd}: extrapolat per a r/d en [{x[~ok].min():.3f}, {x[~ok].max():.3f}]")
        res[Dd] = (x, y)
    return res

def punt(res, Dd, xr):
    x, y = res[Dd]; i = np.argmin(abs(x - xr)); return x[i], y[i]

def etiquetes(ax, res, llista):
    """llista: (D/d, text, r/d del punt, x text, y text)"""
    for Dd, txt, xr, xt, yt in llista:
        x, y = punt(res, Dd, xr); etiqueta(ax, x, y, txt, xt, yt)

# ------------------------------------------------------------------ A-15-7
def A15_07():
    fig, ax = eixos(r"$r/d$", r"$K_t$", (0, 0.3), (1.0, 2.6),
                    np.arange(0, 0.31, 0.05), 
                    np.arange(1.0, 2.61, 0.4))
    res = familia(ax, T34, {1.50: (0.043, 0.30), 
                            1.10: (0.028, 0.30),
                            1.05: (0.032, 0.30), 
                            1.02: (0.026, 0.30)})
    etiquetes(ax, res, [(1.50, r"$D/d = 1.50$", 0.15, 0.18, 1.76), 
                        (1.10, "1.10", 0.12, 0.135, 1.605),
                        (1.05, "1.05", 0.07, 0.07, 1.42), 
                        (1.02, "1.02", 0.10, 0.12, 1.13)])
    a = dibuix(fig, [0.39, 0.55, 0.5, 0.36]); eix_espatlla(a)
    fletxa(a, (-2.05, 0), (-3.05, 0)); fletxa(a, (2.05, 0), (3.05, 0))
    a.text(-2.9, 0.2, r"$F$", ha="center", va="bottom"); a.text(2.9, 0.2, r"$F$", ha="center", va="bottom")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_07")

# ------------------------------------------------------------------ A-15-8
def A15_08():
    fig, ax = eixos(r"$r/d$", r"$K_{ts}$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    res = familia(ax, T312, {2: (0.011, 0.30), 1.33: (0.020, 0.30),
                             1.20: (0.013, 0.30), 1.09: (0.015, 0.30)})
    etiquetes(ax, res, [(2, r"$D/d = 2$", 0.16, 0.205, 1.72), (1.33, "1.33", 0.12, 0.13, 1.68),
                        (1.20, "1.20", 0.08, 0.085, 1.72), (1.09, "1.09", 0.05, 0.035, 1.25)])
    a = dibuix(fig, [0.39, 0.55, 0.5, 0.36]); eix_espatlla(a)
    parell_torsor(a, -2.5, 1); parell_torsor(a, 2.4, -1)
    a.text(-2.95, 0, r"$T$", ha="right", va="center"); a.text(2.9, 0, r"$T$", va="center")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_08")

# ------------------------------------------------------------------ A-15-9
def A15_09():
    fig, ax = eixos(r"$r/d$", r"$K_t$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    res = familia(ax, T310, {3: (0.025, 0.30), 1.5: (0.012, 0.215), 1.10: (0.012, 0.197),
                             1.05: (0.012, 0.30), 1.02: (0.012, 0.30)})
    etiquetes(ax, res, [(3, r"$D/d = 3$", 0.13, 0.16, 1.8), 
                        (1.5, "1.5", 0.065, 0.057, 1.89),
                        (1.10, "1.10", 0.07, 0.084, 1.72), 
                        (1.05, "1.05", 0.075, 0.083, 1.4),
                        (1.02, "1.02", 0.16, 0.18, 1.12)])
    a = dibuix(fig, [0.39, 0.55, 0.5, 0.36]); eix_espatlla(a)
    moment(a, -2.2, -1); moment(a, 2.25, 1)
    a.text(-2.95, 0, r"$M$", ha="right", va="center"); a.text(2.95, 0, r"$M$", va="center")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_09")

# ------------------------------------------------------------------ dades Pilkey 1997, capítols 2 i 4
# Chart 2.4: placa amb osques en U oposades, tracció. sigma_nom = P/(h d)
T24 = [(0.1, 2.0,  [[0.955, 2.169, -0.081], [-1.557, -4.046, 1.032], [4.013, 0.424, -0.748], [-2.461, 1.538, -0.236]]),
       (2.0, 50.0, [[1.037, 1.991, 0.002], [-1.886, -2.181, -0.048], [0.649, 1.086, 0.142], [1.218, -0.922, -0.086]])]
# Chart 2.25: placa amb osques en U oposades, flexió. sigma_nom = 6M/(h d^2)
T225 = [(0.1, 2.0,  [[1.024, 2.092, -0.051], [-0.630, -7.194, 1.288], [2.117, 8.574, -2.160], [-1.420, -3.494, 0.932]]),
        (2.0, 50.0, [[1.113, 1.957, 0.0], [-2.579, -4.017, -0.013], [4.100, 3.922, 0.083], [-1.528, -1.893, -0.066]])]

def Kt_forat(dw):
    """Chart 4.1 (Howland): placa a tracció amb forat, tensió nominal a la secció neta"""
    u = 1 - dw
    return 2 + 0.284*u - 0.600*u**2 + 1.32*u**3

# corbes digitalitzades del Shigley (casos sense fórmula a Pilkey 1997)
import json, os
DIGIT = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "Kt_digitalitzat.json")))

def digitalitzada(ax, graf, lab, xmax=None):
    X, Y = map(np.array, DIGIT[graf][lab])
    if xmax is not None:
        m = X <= xmax; X, Y = X[m], Y[m]
    ax.plot(X, Y, color="k", lw=1.0)
    return X, Y

# ------------------------------------------------------------------ A-15-1
def A15_01():
    fig, ax = eixos(r"$d/w$", r"$K_t$", (0, 0.8), (2.0, 3.0),
                    np.arange(0, 0.81, 0.1), np.arange(2.0, 3.01, 0.2))
    x = np.linspace(0, 0.8, 400); y = Kt_forat(x)
    ax.plot(np.where(x <= 0.5, x, np.nan), y, color="k", lw=1.0)
    ax.plot(np.where(x >= 0.5, x, np.nan), y, color="k", lw=0.8, ls=(0, (3, 2)))
    a = dibuix_zona(fig, ax, 0.3, 0.8, 2.42, 2.98); placa_forat(a)
    fletxa(a, (-2.05, 0), (-3.05, 0)); fletxa(a, (2.05, 0), (3.05, 0))
    a.text(-2.9, 0.2, r"$F$", ha="center", va="bottom"); a.text(2.9, 0.2, r"$F$", ha="center", va="bottom")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_01")

# ------------------------------------------------------------------ A-15-2
def A15_02():
    fig, ax = eixos(r"$d/w$", r"$K_t$", (0, 0.8), (1.0, 3.0),
                    np.arange(0, 0.81, 0.1), np.arange(1.0, 3.01, 0.4))
    for lab in ["0", "0.25", "0.5", "1.0", "2.0", "inf"]:
        digitalitzada(ax, "A2", lab)
    for txt, x, y in [(r"$d/h = 0$", 0.15, 2.67), ("0.25", 0.15, 2.42), ("0.5", 0.15, 2.22),
                      ("1.0", 0.15, 2.02), ("2.0", 0.15, 1.83), (r"$\infty$", 0.15, 1.64)]:
        text_corba(ax, x, y, txt, rot=-18)
    a = dibuix_zona(fig, ax, 0.38, 0.8, 2.3, 2.98)
    placa_forat(a, y0=0.8, R=0.6, rh=0.25, cotes=False)
    cota(a, (-1.1, 0.2), (-1.1, 1.4), r"$w$", (-0.25, 0))
    for yy in (0.55, 1.05): a.plot([0, 1.2], [yy, yy], color="k", lw=0.35)
    cota_ext(a, 1.1, 0.55, 1.05, r"$d$")
    # vista lateral (gruix h), amb el forat en línies ocultes
    yl, hh = -0.75, 0.22
    a.add_patch(Polygon([(-1.9, yl-hh), (1.9, yl-hh), (1.9, yl+hh), (-1.9, yl+hh)], fc=FONS, ec=TARONJA, lw=1.1))
    for xx in (-0.25, 0.25):
        a.plot([xx, xx], [yl-hh, yl+hh], color=TARONJA, lw=0.8, ls=(0, (2, 1.5)))
    cota_ext(a, -1.1, yl-hh, yl+hh, r"$h$")
    moment(a, -2.2, -1, R=0.62, y0=yl); moment(a, 2.25, 1, R=0.62, y0=yl)
    a.text(-2.85, yl, r"$M$", ha="right", va="center"); a.text(2.85, yl, r"$M$", va="center")
    a.set_xlim(-3.4, 3.4); a.set_ylim(-1.4, 1.5)
    desa(fig, "Kt_A15_02")

# ------------------------------------------------------------------ A-15-3
def A15_03():
    fig, ax = eixos(r"$r/d$", r"$K_t$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    res = familia(ax, T24, {3: (0.08, 0.30), 
                            1.5: (0.06, 0.30), 
                            1.2: (0.04, 0.30),
                            1.1: (0.03, 0.30), 
                            1.05: (0.015, 0.30)})
    etiquetes(ax, res, [(3, r"$w/d = 3$", 0.2, 0.235, 2.3), 
                        (1.5, "1.5", 0.17, 0.2, 1.42),
                        (1.2, "1.2", 0.13, 0.155, 1.55), 
                        (1.1, "1.1", 0.1, 0.11, 1.48),
                        (1.05, "1.05", 0.07, 0.06, 1.42)])
    a = dibuix_zona(fig, ax, 0.135, 0.3, 2.4, 2.98); placa_osques(a)
    fletxa(a, (-2.05, 0), (-3.05, 0)); fletxa(a, (2.05, 0), (3.05, 0))
    a.text(-2.9, 0.2, r"$F$", ha="center", va="bottom"); 
    a.text(2.9, 0.2, r"$F$", ha="center", va="bottom")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_03")

# ------------------------------------------------------------------ A-15-4
def A15_04():
    fig, ax = eixos(r"$r/d$", r"$K_t$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    res = familia(ax, T225, {1.5: (0.03, 0.30), 
                             1.10: (0.02, 0.30), 
                             1.05: (0.027, 0.30), 
                             1.02: (0.025, 0.30)})
    etiquetes(ax, res, [(1.5, r"$w/d = 1.5$", 0.2, 0.235, 2.05), 
                        (1.10, "1.10", 0.15, 0.17, 1.55),
                        (1.05, "1.05", 0.06, 0.048, 2.01), 
                        (1.02, "1.02", 0.08, 0.07, 1.45)])
    a = dibuix_zona(fig, ax, 0.135, 0.3, 2.35, 2.98); placa_osques(a)
    moment(a, -2.2, -1); moment(a, 2.25, 1)
    a.text(-2.95, 0, r"$M$", ha="right", va="center"); a.text(2.95, 0, r"$M$", va="center")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_04")

# ------------------------------------------------------------------ A-15-5
def A15_05():
    fig, ax = eixos(r"$r/d$", r"$K_t$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    res = {lab: digitalitzada(ax, "A5", lab, xmax=0.30) for lab in ["1.50", "1.10", "1.05", "1.02"]}
    etiquetes(ax, res, [("1.50", r"$D/d = 1.50$", 0.15, 0.163 , 2.0), 
                        ("1.10", "1.10", 0.11, 0.12, 1.75),
                        ("1.05", "1.05", 0.07, 0.087 , 1.6 ), 
                        ("1.02", "1.02", 0.06, 0.05, 1.30)])
    a = dibuix(fig, [0.39, 0.55, 0.5, 0.36]); eix_espatlla(a, placa=True)
    fletxa(a, (-2.05, 0), (-3.05, 0)); fletxa(a, (2.05, 0), (3.05, 0))
    a.text(-2.9, 0.2, r"$F$", ha="center", va="bottom"); a.text(2.9, 0.2, r"$F$", ha="center", va="bottom")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_05")

# ------------------------------------------------------------------ A-15-6
def A15_06():
    fig, ax = eixos(r"$r/d$", r"$K_t$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    res = {lab: digitalitzada(ax, "A6", lab, xmax=0.30) for lab in ["3", "1.3", "1.1", "1.05", "1.02"]}
    etiquetes(ax, res, [("3", r"$D/d = 3$", 0.16, 0.2, 1.95), ("1.3", "1.3", 0.12, 0.155, 1.95),
                        ("1.1", "1.1", 0.09, 0.115, 2.05), 
                         ("1.05", "1.05", 0.04, 0.03, 1.6),
                        ("1.02", "1.02", 0.1, 0.12, 1.25)])
    a = dibuix(fig, [0.39, 0.55, 0.5, 0.36]); eix_espatlla(a, placa=True)
    moment(a, -2.2, -1); moment(a, 2.25, 1)
    a.text(-2.95, 0, r"$M$", ha="right", va="center"); a.text(2.95, 0, r"$M$", va="center")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, "Kt_A15_06")

# ------------------------------------------------------------------ A-15-10
def A15_10():
    fig, ax = eixos(r"$d/D$", r"$K_{ts}$", (0, 0.3), (2.4, 4.0),
                    np.arange(0, 0.31, 0.05), np.arange(2.4, 4.01, 0.4))
    for lab, txt, xt, yt in [("A", r"$K_{ts,A}$", 0.095, 3.22), ("B", r"$K_{ts,B}$", 0.095, 2.88)]:
        X, Y = map(np.array, DIGIT["A10"][lab])
        ax.plot(np.where(X >= 0.075, X, np.nan), Y, color="k", lw=1.0)
        m = X <= 0.076
        ax.plot(X[m], Y[m], color="k", lw=0.8, ls=(0, (3, 2)))
        ax.text(xt, yt, txt, fontsize=8, ha="center", va="center")
    a = dibuix_zona(fig, ax, 0.075, 0.3, 3.42, 3.98)
    eix_recte(a); a.add_patch(Circle((0, 0), 0.22, fc="white", ec=TARONJA, lw=1.1))
    cota(a, (-1.1, -0.8), (-1.1, 0.8), r"$D$", (-0.25, 0))
    parell_torsor(a, -2.5, 1); parell_torsor(a, 2.4, -1)
    a.text(-2.95, 0, r"$T$", ha="right", va="center"); a.text(2.8, 0.55, r"$T$", va="center")
    # secció transversal pel forat: punts A i B
    xc, R, rh = 5.5, 0.8, 0.22
    a.add_patch(Circle((xc, 0), R, fc=FONS, ec=TARONJA, lw=1.1))
    a.add_patch(Polygon([(xc-np.sqrt(R**2-rh**2), -rh), (xc+np.sqrt(R**2-rh**2), -rh),
                         (xc+np.sqrt(R**2-rh**2), rh), (xc-np.sqrt(R**2-rh**2), rh)], fc="white", ec="none"))
    for yy in (-rh, rh):
        xr = np.sqrt(R**2-yy**2); a.plot([xc-xr, xc+xr], [yy, yy], color=TARONJA, lw=1.1)
    xr = np.sqrt(R**2-rh**2)
    pA = (xc-xr, rh)                  # A: a la superfície de l'eix, a la vora del forat
    pB = (xc-xr+0.32, rh)             # B: a la paret del forat, cap a dins
    a.plot(*pA, "o", ms=2.4, color="k"); a.text(pA[0]-0.12, pA[1]+0.18, "A", fontsize=8, ha="right", va="center")
    a.plot(*pB, "o", ms=2.4, color="k")
    a.annotate("B", xy=pB, xytext=(pB[0]-0.05, pB[1]+0.45), fontsize=8, ha="center", va="bottom",
               arrowprops=dict(arrowstyle="-", lw=0.4, shrinkA=0, shrinkB=1.5))
    for yy in (-rh, rh): a.plot([xc+xr, xc+1.35], [yy, yy], color="k", lw=0.35)
    cota_ext(a, xc+1.25, -rh, rh, r"$d$", l=0.3)
    a.set_xlim(-3.4, 7.2); a.set_ylim(-1.05, 1.3)
    desa(fig, "Kt_A15_10")

# ------------------------------------------------------------------ A-15-11
def A15_11():
    fig, ax = eixos(r"$d/D$", r"$K_t$", (0, 0.3), (1.0, 3.0),
                    np.arange(0, 0.31, 0.05), np.arange(1.0, 3.01, 0.4))
    digitalitzada(ax, "A11", "M")
    a = dibuix_zona(fig, ax, 0.1, 0.3, 2.35, 2.98)
    R, rh, ys, yi = 0.55, 0.15, 0.7, -0.75
    eix_recte(a, y0=ys, R=R); a.add_patch(Circle((0, ys), rh, fc="white", ec=TARONJA, lw=1.1))
    cota(a, (-1.1, ys-R), (-1.1, ys+R), r"$D$", (-0.25, 0))
    for yy in (ys-rh, ys+rh): a.plot([0, 1.15], [yy, yy], color="k", lw=0.35)
    cota_ext(a, 1.05, ys-rh, ys+rh, r"$d$", l=0.3)
    eix_recte(a, y0=yi, R=R)
    for xx in (-rh, rh): a.plot([xx, xx], [yi-R, yi+R], color=TARONJA, lw=0.8, ls=(0, (2, 1.5)))
    moment(a, -2.2, -1, R=0.6, y0=yi); moment(a, 2.25, 1, R=0.6, y0=yi)
    a.text(-2.85, yi, r"$M$", ha="right", va="center"); a.text(2.85, yi, r"$M$", va="center")
    a.set_xlim(-3.4, 3.4); a.set_ylim(-1.45, 1.4)
    desa(fig, "Kt_A15_11")

# ------------------------------------------------------------------ A-15-12
def A15_12():
    fig, ax = eixos(r"$d/w$", r"$K_t$", (0, 0.8), (1, 11),
                    np.arange(0, 0.81, 0.1), np.arange(1, 11.1, 2))
    for lab in ["0.35", "0.50", "1.0"]:
        digitalitzada(ax, "A12", lab)
    for txt, x, y in [(r"$h/w = 0.35$", 0.18, 9.0), 
                      (r"$h/w = 0.50$", 0.5, 3.15), 
                       (r"$h/w \geq 1.0$", 0.36, 2.25)]:
        ax.text(x, y, txt, fontsize=8, ha="center", va="center")
    a = dibuix_zona(fig, ax, 0.33, 0.8, 4.6, 10.8)
    # vista frontal: placa d'amplada w amb el forat a una distància h de la vora
    W, yt, yb, yc, rh = 0.75, 1.2, -1.5, 0.55, 0.25
    pf = [(-W, yb), (-W, yt), (W, yt), (W, yb)] + zigzag(a, W, -W, yb)[1:-1]
    a.add_patch(Polygon(pf, fc=FONS, ec=TARONJA, lw=1.1))
    a.add_patch(Circle((0, yc), rh, fc="white", ec=TARONJA, lw=1.1))
    a.plot([0, 1.25], [yc, yc], color="k", lw=0.35); a.plot([W, 1.25], [yt, yt], color="k", lw=0.35)
    cota(a, (1.15, yc), (1.15, yt), r"$h$", (-0.17, 0))
    a.plot([-W, -W], [yb-0.1, yb-0.45], color="k", lw=0.35); a.plot([W, W], [yb-0.1, yb-0.45], color="k", lw=0.35)
    cota(a, (-W, yb-0.38), (W, yb-0.38), r"$w$", (0, -0.22))
    # vista lateral: gruix t, passador de diàmetre d carregat amb F/2 a cada costat
    xl, t, Lp = 3.6, 0.32, 0.85
    pl = [(xl-t, yb), (xl-t, yt), (xl+t, yt), (xl+t, yb)] + zigzag(a, xl+t, xl-t, yb, n=1)[1:-1]
    a.add_patch(Polygon(pl, fc=FONS, ec=TARONJA, lw=1.1))
    a.add_patch(Polygon([(xl-Lp, yc-rh), (xl-t, yc-rh), (xl-t, yc+rh), (xl-Lp, yc+rh)], fc="0.85", ec="k", lw=0.7))
    a.add_patch(Polygon([(xl+t, yc-rh), (xl+Lp, yc-rh), (xl+Lp, yc+rh), (xl+t, yc+rh)], fc="0.85", ec="k", lw=0.7))
    for yy in (yc-rh, yc+rh): a.plot([xl-t, xl+t], [yy, yy], color="k", lw=0.6, ls=(0, (2, 1.5)))
    for yy in (yc-rh, yc+rh): a.plot([xl-Lp-0.45, xl-Lp], [yy, yy], color="k", lw=0.35)
    cota_ext(a, xl-Lp-0.35, yc-rh, yc+rh, r"$d$", l=0.3)
    for xx in (xl-t, xl+t): a.plot([xx, xx], [yt+0.1, yt+0.5], color="k", lw=0.35)
    cota(a, (xl-t, yt+0.4), (xl+t, yt+0.4), r"$t$", (0, 0.22))
    for xx in (xl-0.62, xl+0.62):
        fletxa(a, (xx, yc-rh-0.9), (xx, yc-rh-0.05))
    a.text(xl-0.75, yc-rh-0.75, r"$F/2$", ha="right", va="center", fontsize=8)
    a.text(xl+0.75, yc-rh-0.75, r"$F/2$", ha="left", va="center", fontsize=8)
    fletxa(a, (xl, yb-0.1), (xl, yb-0.95)); a.text(xl+0.15, yb-0.75, r"$F$", ha="left", va="center")
    a.set_xlim(-1.3, 5.0); a.set_ylim(-2.6, 1.75)
    desa(fig, "Kt_A15_12")

# ------------------------------------------------------------------ A-15-13 a 15 (ranura en U)
def ranura(nom, fitxer, corbes, etiq, ylab, ylim, yticks, zona, carrega):
    fig, ax = eixos(r"$r/d$", ylab, (0, 0.3), ylim, np.arange(0, 0.31, 0.05), yticks)
    res = {lab: digitalitzada(ax, nom, lab) for lab in corbes}
    etiquetes(ax, res, etiq)
    a = dibuix_zona(fig, ax, *zona); eix_ranura(a); carrega(a)
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.5)
    desa(fig, fitxer)

def c_F(a):
    fletxa(a, (-2.05, 0), (-3.05, 0)); fletxa(a, (2.05, 0), (3.05, 0))
    a.text(-2.9, 0.2, r"$F$", ha="center", va="bottom"); a.text(2.9, 0.2, r"$F$", ha="center", va="bottom")

def c_M(a):
    moment(a, -2.2, -1); moment(a, 2.25, 1)
    a.text(-2.95, 0, r"$M$", ha="right", va="center"); a.text(2.95, 0, r"$M$", va="center")

def c_T(a):
    parell_torsor(a, -2.5, 1); parell_torsor(a, 2.4, -1)
    a.text(-2.95, 0, r"$T$", ha="right", va="center"); a.text(2.9, 0, r"$T$", va="center")

def A15_13():
    ranura("A13", "Kt_A15_13", ["1.50", "1.15", "1.05", "1.02"],
           [("1.50", r"$D/d = 1.50$", 0.2, 0.22, 2.0), 
            ("1.15", "1.15", 0.06, 0.074, 2.15),
            ("1.05", "1.05", 0.04, 0.018, 2.403), 
            ("1.02", "1.02", 0.06, 0.075, 1.5)],
           r"$K_t$", (1.0, 3.0), np.arange(1.0, 3.01, 0.4), (0.1, 0.3, 2.3, 2.98), c_F)

def A15_14():
    ranura("A14", "Kt_A15_14", ["1.50", "1.05", "1.02"],
           [("1.50", r"$D/d = 1.50$", 0.13, 0.157, 1.95), 
            ("1.05", "1.05", 0.05, 0.0715, 2.03),
            ("1.02", "1.02", 0.06, 0.0708, 1.5045)],
           r"$K_t$", (1.0, 3.0), np.arange(1.0, 3.01, 0.4), (0.1, 0.3, 2.3, 2.98), c_M)

def A15_15():
    ranura("A15", "Kt_A15_15", ["1.30", "1.05", "1.02"],
           [("1.30", r"$D/d = 1.30$", 0.12, 0.15, 1.502), 
            ("1.05", "1.05", 0.05, 0.07, 1.52),
            ("1.02", "1.02", 0.06, 0.07, 1.22)],
           r"$K_{ts}$", (1.0, 2.6), np.arange(1.0, 2.61, 0.4), (0.1, 0.3, 1.85, 2.58), c_T)

# ------------------------------------------------------------------ A-15-16 i 17 (ranura de fons pla, eix a/t logarítmic)
MIDA_ALT = (4.1, 4.5)

def eixos_log(ylab, ylim, yticks):
    fig, ax = plt.subplots(figsize=MIDA_ALT)
    ax.set_xscale("log"); ax.set_xlim(0.5, 6.0); ax.set_ylim(*ylim)
    xt = [0.5, 0.6, 0.7, 0.8, 0.9, 1, 2, 3, 4, 5, 6]
    ax.set_xticks(xt); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xticklabels(["0.5", "0.6", "0.7", "0.8", "", "1", "2", "3", "4", "5", "6"])
    ax.set_yticks(yticks)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f"{v:.0f}"))
    ax.tick_params(labelsize=8)
    ax.set_xlabel(r"$a/t$", labelpad=1, fontsize=8); ax.set_ylabel(ylab, labelpad=2, fontsize=8)
    ax.grid(True, color="0.85", lw=0.45)
    ax.yaxis.set_minor_locator(matplotlib.ticker.AutoMinorLocator(2))
    ax.grid(True, which="minor", color="0.93", lw=0.35)
    return fig, ax

def familia_rt(ax, nom, etiq, xe=4.3):
    for lab, txt in etiq:
        X, Y = map(np.array, DIGIT[nom][lab]); ax.plot(X, Y, color="k", lw=1.0)
        text_corba(ax, xe, np.interp(xe, X, Y), txt)

def A15_16():
    fig, ax = eixos_log(r"$K_t$", (1, 11), np.arange(1, 11.1, 1))
    familia_rt(ax, "A16", [("0.03", r"$r/t = 0.03$"), ("0.04", "0.04"), ("0.05", "0.05"), ("0.07", "0.07"),
                           ("0.10", "0.10"), ("0.15", "0.15"), ("0.20", "0.20"), ("0.40", "0.40"),
                           ("0.60", "0.60"), ("1.00", "1.00")])
    a = dibuix_zona(fig, ax, 1.55, 6.0, 8.75, 10.9); eix_ranura_plana(a)
    fletxa(a, (-2.05, 0), (-3.7, 0)); fletxa(a, (2.05, 0), (3.7, 0))
    a.text(-3.5, 0.15, r"$F$", ha="center", va="bottom"); a.text(3.5, 0.15, r"$F$", ha="center", va="bottom")
    moment(a, -2.2, -1); moment(a, 2.25, 1)
    a.text(-2.75, -0.95, r"$M$", ha="right", va="center"); a.text(2.8, -0.95, r"$M$", va="center")
    a.set_xlim(-3.9, 3.9); a.set_ylim(-1.15, 1.75)
    desa(fig, "Kt_A15_16")

def A15_17():
    fig, ax = eixos_log(r"$K_{ts}$", (1, 7), np.arange(1, 7.1, 1))
    familia_rt(ax, "A17", [("0.03", r"$r/t = 0.03$"), ("0.04", "0.04"), ("0.06", "0.06"),
                           ("0.10", "0.10"), ("0.20", "0.20")])
    a = dibuix_zona(fig, ax, 0.55, 6.0, 5.15, 6.9); eix_ranura_plana(a)
    parell_torsor(a, -2.5, 1); parell_torsor(a, 2.4, -1)
    a.text(-2.95, 0, r"$T$", ha="right", va="center"); a.text(2.9, 0, r"$T$", va="center")
    a.set_xlim(-3.5, 3.5); a.set_ylim(-1.05, 1.75)
    desa(fig, "Kt_A15_17")

if __name__ == "__main__":
    for f in (A15_01, A15_02, A15_03, A15_04, A15_05, A15_06, A15_07, A15_08, A15_09, A15_10, A15_11, A15_12, A15_13, A15_14, A15_15, A15_16, A15_17):
        print(f.__name__); f()
