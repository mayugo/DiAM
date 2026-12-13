%% DiAM - Exercici 08 (2026): junta cargolada d'un suport amb 4 perns (M8 i M10, qualitat 8.8, pas normal)
% roscats a una bancada rígida.
% Resolució de l'exercici (apartats 1 a 5) i figures:
%   figures/DiAM_08_con_casos_M8.pdf i _M10.pdf   doble con de pressions dins de la peça per a cada cas
%   figures/DiAM_08_diagrama_junta_1.pdf ... _4.pdf   repartiment de la càrrega entre pern i peces
% (Cal MATLAB R2020a o posterior: funcions locals al final de l'script i exportgraphics.)
clear; close all; clc

%% DADES DEL PROBLEMA
% casos: [a b c d] = (alçada de la peça, separació dels perns, amplada, diàmetre del pern) [mm]
% ordre: 1.M8, 1.M10, 2.M8, 2.M10, 3.M8, 3.M10, 4.M8, 4.M10
CASOS = [30 30 30  8;  30 30 30 10;
         30 40 40  8;  30 40 40 10;
         60 30 30  8;  60 30 30 10;
         60 40 40  8;  60 40 40 10];
% pern
d_bolts  = [8 10];                % mm, diàmetres dels perns
At_bolts = [36.6 58.0];           % mm2, àrea resistent At dels perns M8 i M10 de pas normal
Sp       = 580;                   % MPa, tensió de prova (8.8, d <= 16 mm)
E        = 207e3;                 % MPa, mòdul d'elasticitat de l'acer
L_serie  = [10 12 16 20 25 30 35 40 45 50 55 60 65 70 80 90 100 ...
            110 120 130 140 150 160 180 200];   % mm, longituds normalitzades (ISO 888)
% junta
K_DW   = 1.5;                     % D_w = K_DW·d, diàmetre de contacte del cap
ANGLE  = 30;                      % graus, semiangle del con de pressions
K_PREC = 0.75;                    % F_i = K_PREC·F_p, precàrrega
% hipòtesis de repartiment de la força (apartat 1)
A_RIGIDA = 60;                    % mm, a >= A_RIGIDA: hipòtesi 1 (peça rígida a flexió); si no, hipòtesi 2 (palanca)
KAP_1 = 0.25;  KAP_2 = 0.9;       % P/P_T del pern més carregat a cada hipòtesi
% càrregues i factors de seguretat
PT_PROVA = 20e3;                  % N, força total P_T de l'apartat 4
SF_MIN   = 1.5;                   % factor de seguretat mínim de l'apartat 5
% figures
if ~exist('figures', 'dir'), mkdir('figures'); end
YMAX = 42;  XMAX = 60;            % kN, escales de força del diagrama de la junta
HTS  = containers.Map({'60', '30'}, {88, 57});   % mm, alçada de la vista dels cons segons a
HW   = [36 52];                   % mm, semiample de la vista contra c i de la vista dels dos perns
BL = [31 78 121]/255;  RD = [192 57 43]/255;     % colors pern / peces

TG = tand(ANGLE);

%% APARTATS 1 a 3) Força que rep cada pern, longitud del pern, rigideses i precàrrega
ncas = size(CASOS, 1);
cas  = struct([]);
for i = 1:ncas
    a = CASOS(i,1); b = CASOS(i,2); c = CASOS(i,3); d = CASOS(i,4);
    At = At_bolts(d_bolts == d);  Ad = pi*d^2/4;
    % apartat 1: hipòtesi de repartiment
    if a >= A_RIGIDA, kap = KAP_1; else, kap = KAP_2; end   % P = kap·P_T (P: força sobre el pern més carregat)
    kf = E*c*a^3/(4*b^3);                          % rigidesa a flexió de l'ala (voladís de llarg b), informatiu
    % apartat 2: longitud del pern
    Lb = tria_Lb(a, d, L_serie);  LT = LT_of(Lb, d);
    ld = Lb - LT;                                  % longitud de la canya dins la junta
    l  = a + d/2;                                  % longitud de la junta (el con de sota comença d/2 per sota)
    lt = l - ld;                                   % longitud roscada dins la junta
    % apartat 3: rigideses, constant de rigidesa i precàrrega
    Dw = K_DW*d;
    kb = 1/(ld/(Ad*E) + lt/(At*E));                % N/mm, pern (canya i rosca en sèrie)
    km = km_cons(l, Dw, d, E);                     % N/mm, peces (con complet)
    W  = min(b, c);                                % espai lateral
    Dmax = Dw + l*TG;                              % diàmetre màxim del con al pla mig
    tallat = Dmax > W;                             % true: el con complet NO hi cap
    C  = kb/(kb + km);
    Fp = Sp*At;  Fi = K_PREC*Fp;
    % apartat 4: factors de seguretat per a P_T = PT_PROVA
    P   = kap*PT_PROVA;                            % N, força sobre el pern més carregat
    P0  = Fi/(1 - C);                              % P que obre la junta (F_m = 0)
    PL  = P_trenc(Fp, Fi, C);                      % P que trenca el pern
    SF_0 = P0/P;  SF_L = PL/P;
    % apartat 5: P_T màxima. SF_0 i SF_L són inversament proporcionals a P_T: s'aïlla directament
    PTmax_0 = P0/(kap*SF_MIN);  PTmax_L = PL/(kap*SF_MIN);
    PTmax = min(PTmax_0, PTmax_L);
    cas(i).d = d; cas(i).a = a; cas(i).b = b; cas(i).c = c; cas(i).W = W; cas(i).At = At; cas(i).Ad = Ad;
    cas(i).Dw = Dw; cas(i).Lb = Lb; cas(i).LT = LT; cas(i).ld = ld; cas(i).l = l; cas(i).lt = lt;
    cas(i).kb = kb; cas(i).km = km; cas(i).km_tallat = km_tallat(l, Dw, d, W, E, TG);
    cas(i).Dmax = Dmax; cas(i).tallat = tallat; cas(i).C = C; cas(i).Fp = Fp; cas(i).Fi = Fi;
    cas(i).kf = kf; cas(i).kap = kap; cas(i).SF_0 = SF_0; cas(i).SF_L = SF_L;
    cas(i).PTmax_0 = PTmax_0; cas(i).PTmax_L = PTmax_L; cas(i).PTmax = PTmax;
end

% resultats per pantalla
fprintf(' cas      a    b    c    W   Lb  LT   ld    l   lt  kb[kN/mm] km[kN/mm] km_tallat   cap?     C   kf/kb  P/P_T\n');
for i = 1:ncas
    r = cas(i);
    cap = 'si'; if r.tallat, cap = 'no'; end
    fprintf('%d.M%-3d %4.0f %4.0f %4.0f %4.0f %4d %3.0f %4.0f %5.1f %4.0f %9.0f %9.0f %9.0f %6s %6.3f %6.1f %6.2f\n', ...
        ceil(i/2), r.d, r.a, r.b, r.c, r.W, r.Lb, r.LT, r.ld, r.l, r.lt, r.kb/1e3, r.km/1e3, r.km_tallat/1e3, ...
        cap, r.C, r.kf/r.kb, r.kap);
end
fprintf('\nFactors de seguretat amb P_T = %.0f kN i P_T màxima amb SF = %.1f:\n', PT_PROVA/1e3, SF_MIN);
fprintf(' cas      kap     SF_L     SF_0 PTmax_L PTmax_0 PTmax[kN]\n');
for i = 1:ncas
    r = cas(i);
    fprintf('%d.M%-3d %5.2f %8.2f %8.2f %7.1f %7.1f %9.1f\n', ceil(i/2), r.d, r.kap, r.SF_L, r.SF_0, ...
        r.PTmax_L/1e3, r.PTmax_0/1e3, r.PTmax/1e3);
end
for d = d_bolts
    r0 = cas(find([cas.d] == d, 1));
    fprintf('M%d: Fp = %.2f kN, Fi = %.2f kN\n', d, r0.Fp/1e3, r0.Fi/1e3);
end

%% FIGURA 1) Doble con dins de la peça (una figura per mida de pern, a pàgina completa)
% 4 files (un cas per fila) x 3 columnes: dades del cas, vista dels dos perns (centre) i vista contra c (dreta)
for d = d_bolts
    sel = cas([cas.d] == d);
    fig = figure('Units', 'centimeters', 'Position', [2 2 20.8 29], 'Color', 'w');
    hh = arrayfun(@(q) HTS(num2str(q.a)), sel);          % alçades relatives de les files
    wc = [30 2*HW(2) 2*HW(1)];                           % amplades relatives de les columnes
    x0 = 0.01; x1 = 0.98; y0 = 0.05; y1 = 0.97; gx = 0.01; gy = 0.045;
    wtot = (x1 - x0) - 2*gx;  htot = (y1 - y0) - 3*gy;
    for k = 1:4
        ytop = y1 - sum(hh(1:k-1))/sum(hh)*htot - (k-1)*gy;
        hk = hh(k)/sum(hh)*htot;
        xl = x0 + [0 cumsum(wc(1:2))]/sum(wc)*wtot + (0:2)*gx;
        wk = wc/sum(wc)*wtot;
        r = sel(k);
        axt = axes('Position', [xl(1) ytop-hk wk(1) hk]); axis off
        text(0, 0.97, sprintf('cas %d.M%d', k, d), 'FontSize', 13, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
        text(0, 0.82, sprintf('a = %.0f mm\nb = %.0f mm\nc = %.0f mm\nl = %.0f mm', r.a, r.b, r.c, r.l), ...
            'FontSize', 11, 'VerticalAlignment', 'top');
        axf = axes('Position', [xl(2) ytop-hk wk(2) hk]);
        axc = axes('Position', [xl(3) ytop-hk wk(3) hk]);
        col = vista(axc, r, false, HW(1), HTS, BL);
        vista(axf, r, true, HW(2), HTS, BL);
        set(axc, 'YTickLabel', []);
        ylabel(axf, 'z [mm]', 'FontSize', 11);
        txt = 'hi cap'; if r.tallat, txt = 'no hi cap'; end
        title(axf, sprintf('cas %d.M%d:  D_{max} = %.1f mm  (%s)', k, d, r.Dmax, txt), 'FontSize', 12, ...
            'Color', col, 'FontWeight', 'normal', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.01 0]);
        if k == 4
            xlabel(axf, 'vista dels dos perns (separació b) [mm]', 'FontSize', 11);
            xlabel(axc, 'vista contra c [mm]', 'FontSize', 11);
        end
    end
    exportgraphics(fig, sprintf('figures/DiAM_08_con_casos_M%d.pdf', d), 'ContentType', 'vector');
    exportgraphics(fig, sprintf('figures/DiAM_08_con_casos_M%d.png', d), 'Resolution', 150);
    close(fig)
end

%% FIGURA 2) Diagrama de rigideses (esquerra) i de forces (dreta): una figura per geometria, cas k.M8 (dalt) i k.M10 (baix)
noms = {'M8', 'M10'};
for g = 1:4                                       % geometries 1 a 4
DMAX = max(cas(2*g-1).Fp/cas(2*g-1).kb, cas(2*g).Fp/cas(2*g).kb)*1.5;   % mm, mateixa escala de desplaçaments
fig = figure('Units', 'centimeters', 'Position', [2 2 30 22.5], 'Color', 'w');
for row = 1:2
    r = cas(2*g - 2 + row);
    kb = r.kb; km = r.km; Fi = r.Fi; Fp = r.Fp; C = r.C;
    P0 = Fi/(1 - C);
    % ---- esquerra: rigideses (desplaçament del pern respecte de l'estat lliure, mm)
    ax = subplot(2, 2, 2*row - 1); hold on; box on; grid on
    di = Fi/kb; dp = Fp/kb; ds = di + Fi/km;       % precàrrega, F_b = F_p, separació (F_m = 0)
    Fs = kb*ds;                                     % F_b a la separació
    h1 = plot([0 ds], [0 Fs/1e3], '-', 'Color', BL, 'LineWidth', 2);
    plot([ds dp], [Fs/1e3 Fp/1e3], '--', 'Color', BL, 'LineWidth', 2);
    plot([ds dp], [Fs/1e3 Fp/1e3], 'o', 'Color', BL, 'MarkerFaceColor', BL, 'MarkerSize', 7);
    h2 = plot([di ds], [Fi/1e3 0], '-', 'Color', RD, 'LineWidth', 2);
    plot([ds DMAX], [0 0], '--', 'Color', RD, 'LineWidth', 2);          % F_m = 0 a partir d'aquí
    plot(ds, 0, 'o', 'Color', RD, 'MarkerFaceColor', RD, 'MarkerSize', 7, 'Clipping', 'off');
    yline(Fp/1e3, 'k--'); text(0.015*DMAX, Fp/1e3 + 0.9, '$F_p$', 'Interpreter', 'latex', 'FontSize', 16);
    yline(Fi/1e3, 'k--'); text(0.015*DMAX, Fi/1e3 + 0.9, '$F_i$', 'Interpreter', 'latex', 'FontSize', 16);
    xline(ds, '--', 'Color', RD); xline(dp, '--', 'Color', BL);
    plot(di, Fi/1e3, 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'MarkerSize', 8);
    text(0.985*DMAX, 0.04*YMAX, sprintf('$k_b$ = %.0f kN/mm\n$k_m$ = %.0f kN/mm\nC = %.3f', kb/1e3, km/1e3, C), ...
        'Interpreter', 'latex', 'FontSize', 13, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    xlabel('desplaçament $\delta$ [mm]', 'Interpreter', 'latex'); ylabel('força [kN]');
    text(0.04*DMAX, 0.95*YMAX, sprintf('cas %d.%s', g, noms{row}), 'FontSize', 15, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    legend([h1 h2], {'pern  $k_b$', 'peces  $k_m$'}, 'Interpreter', 'latex', 'Location', 'northeast', ...
        'Orientation', 'horizontal', 'FontSize', 13);
    xlim([0 DMAX]); ylim([0 YMAX]); pbaspect([XMAX YMAX 1]); set(ax, 'FontSize', 14);
    % ---- dreta: forces en funció de la càrrega externa per pern P (mateixa escala en kN als dos eixos)
    ax = subplot(2, 2, 2*row); hold on; box on; grid on
    plot([0 YMAX], [0 YMAX], '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.7);     % línia fina a 45 graus (F = P)
    h1 = plot([0 P0/1e3], [Fi/1e3 P0/1e3], '-', 'Color', BL, 'LineWidth', 2);
    plot([P0/1e3 Fp/1e3], [P0/1e3 Fp/1e3], '--', 'Color', BL, 'LineWidth', 2);   % separada: el pern porta tota la càrrega
    plot([P0/1e3 Fp/1e3], [P0/1e3 Fp/1e3], 'o', 'Color', BL, 'MarkerFaceColor', BL, 'MarkerSize', 7);
    h2 = plot([0 P0/1e3], [Fi/1e3 0], '-', 'Color', RD, 'LineWidth', 2);
    plot([P0/1e3 XMAX], [0 0], '--', 'Color', RD, 'LineWidth', 2);
    plot(P0/1e3, 0, 'o', 'Color', RD, 'MarkerFaceColor', RD, 'MarkerSize', 7, 'Clipping', 'off');
    yline(Fp/1e3, 'k--'); text(0.98*XMAX, Fp/1e3 + 0.9, '$F_p$', 'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'right');
    yline(Fi/1e3, 'k--'); text(0.98*XMAX, Fi/1e3 + 0.9, '$F_i$', 'Interpreter', 'latex', 'FontSize', 16, 'HorizontalAlignment', 'right');
    text(0.04*XMAX, 0.95*YMAX, sprintf('cas %d.%s', g, noms{row}), 'FontSize', 15, 'FontWeight', 'bold', 'VerticalAlignment', 'top');
    text(0.97*XMAX, 0.05*YMAX, sprintf('C = %.3f', C), 'FontSize', 15, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    xline(P0/1e3, '--', 'Color', RD); xline(Fp/1e3, '--', 'Color', BL);
    plot(0, Fi/1e3, 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w', 'LineWidth', 1.5, 'MarkerSize', 8, 'Clipping', 'off');
    xlabel('càrrega externa per pern $P$ [kN]', 'Interpreter', 'latex'); ylabel('força [kN]');
    legend([h1 h2], {'pern  $F_b$', 'peces  $F_m$'}, 'Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 13);
    axis equal; xlim([0 XMAX]); ylim([0 YMAX]); set(ax, 'FontSize', 14);
end
exportgraphics(fig, sprintf('figures/DiAM_08_diagrama_junta_%d.pdf', g), 'ContentType', 'vector');
exportgraphics(fig, sprintf('figures/DiAM_08_diagrama_junta_%d.png', g), 'Resolution', 150);
close(fig)
end

%% FUNCIONS
function LT = LT_of(Lb, d)
% longitud roscada L_T; el pern és roscat fins al cap si la canya seria massa curta (ISO 4017)
    if Lb <= 125, LT = 2*d + 6; elseif Lb <= 200, LT = 2*d + 12; else, LT = 2*d + 25; end
    if Lb <= LT + 4, LT = Lb; end
end

function Lb = tria_Lb(a, d, L_serie)
% longitud normalitzada més curta amb una longitud enroscada a la bancada >= d
    Lb = min(L_serie(L_serie >= a + d));
end

function k = kcone(t, D, d, E)
% rigidesa [N/mm] d'un tronc de con de gruix t i diàmetre menor D (forat de diàmetre d)
    k = 0.5774*pi*E*d/log((1.155*t + D - d)*(D + d)/((1.155*t + D + d)*(D - d)));
end

function k = km_cons(l, Dw, d, E)
% rigidesa de la junta amb el con complet: dos cons iguals de gruix l/2 en sèrie
    k = kcone(l/2, Dw, d, E)/2;
end

function k = km_tallat(l, Dw, d, W, E, TG)
% rigidesa de la junta amb el con tallat per l'espai lateral W (con + cilindre d'anell, tipus VDI 2230).
% Només és informatiu: la hipòtesi de l'exercici és el con complet.
    t = l/2;
    zW = (W - Dw)/(2*TG);                 % fondària on el con toca el límit lateral
    if zW >= t
        k = km_cons(l, Dw, d, E);
    else
        kc = E*pi/4*(W^2 - d^2)/(t - zW);
        if zW > 1e-9, k1 = 1/(1/kcone(zW, Dw, d, E) + 1/kc); else, k1 = kc; end
        k = k1/2;
    end
end

function P = P_trenc(Fp, Fi, C)
% càrrega P del pern que fa arribar F_b a F_p. Si la junta s'obre abans (P_0 < P_L), a partir
% de l'obertura el pern porta tota la càrrega (F_b = P) i trenca quan P = F_p.
    P0 = Fi/(1 - C); PL = (Fp - Fi)/C;
    if PL <= P0, P = PL; else, P = Fp; end
end

function col = vista(ax, r, dos, hw, HTS, BL)
% dibuixa una vista dels cons de pressions: dos = true, vista dels dos perns; false, vista contra c
    axes(ax); hold on; box on
    d = r.d; Dw = r.Dw; a = r.a; b = r.b; c = r.c; l = r.l; Dm = r.Dmax;
    t = l/2; zb = l + 5;
    if r.tallat, col = [192 57 43]/255; else, col = [46 125 50]/255; end
    if dos, wp = 2*b; else, wp = c; end                  % amplada de la peça representada
    rect(-wp/2, -a, wp, a, [246 217 184]/255, 1.1);                  % peça
    rect(-wp/2, -zb, wp, zb - a, [221 221 221]/255, 0.9);            % bancada
    if dos, xs = [-b/2 b/2]; else, xs = 0; end
    for x0 = xs
        up = [x0-Dw/2 0; x0+Dw/2 0; x0+Dm/2 -t; x0-Dm/2 -t];
        lo = [x0-Dw/2 -l; x0+Dw/2 -l; x0+Dm/2 -t; x0-Dm/2 -t];
        patch(up(:,1), up(:,2), col, 'FaceAlpha', 0.28, 'EdgeColor', col);
        patch(lo(:,1), lo(:,2), col, 'FaceAlpha', 0.28, 'EdgeColor', col);
        rect(x0 - d/2, -l - 3, d, l + 3, [184 184 184]/255, 0.7);    % pern
        rect(x0 - Dw/2, 0, Dw, 4, [154 154 154]/255, 0.7);           % cap
    end
    if dos, lims = [-b 0 b]; else, lims = [-c/2 c/2]; end
    for x = lims
        plot([x x], [-zb 7], '-.', 'Color', BL, 'LineWidth', 0.9);   % límit lateral
    end
    plot([-wp/2 wp/2], [-t -t], ':', 'Color', 'k', 'LineWidth', 0.6);   % pla mig
    daspect([1 1 1]); xlim([-hw hw]); ylim([-HTS(num2str(a)) + 12, 10]);
    set(ax, 'FontSize', 10);
end

function rect(x, y, w, h, fc, lw)
% rectangle ple
    patch([x x+w x+w x], [y y y+h y+h], fc, 'EdgeColor', 'k', 'LineWidth', lw);
end
