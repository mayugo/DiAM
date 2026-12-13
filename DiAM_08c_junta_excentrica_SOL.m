%% DiAM - Exercici 09 (2026): junta cargolada a tallant amb càrrega excèntrica (4 perns M16, 8.8)
% Solució analítica (perns i barra rígids, hipòtesis 1 i 2) i comparació amb tres models
% d'elements finits (gruix de la placa de suport t2 = 3, 30 i 300 mm).
% Les forces es donen com la reacció que fa cada pern sobre la barra (mateix criteri que el FEM);
% sobre el pern actua la força oposada. Eixos: x horitzontal, y vertical.
% Figures:
%   figures/DiAM_09_vectors.pdf    forces als perns (analític i FEM)
%   figures/DiAM_09_rigidesa.pdf   força al pern més i menys carregat en funció de (t2/t1)^3
% (Cal MATLAB R2020a o posterior: funció local al final de l'script i exportgraphics.)
clear; close all; clc

%% DADES DEL PROBLEMA
F     = 16e3;                     % N, força aplicada a la barra (cap avall)
e     = 425;                      % mm, excentricitat: distància de F al centroide O dels perns
xb    = 75;                       % mm
yb    = 60;                       % mm
t1    = 15;                       % mm, gruix de la barra
t2s   = [3 30 300];               % mm, gruixos de la placa de suport (models FEM 1, 2 i 3)
d     = 16;                       % mm, pern M16
Sy_b  = 640;                      % MPa, pern 8.8
Sy_p  = 355;                      % MPa, acer S355
K_SSY = 0.577;                    % S_sy = 0.577 S_y
SF_MIN = 1.5;

noms = {'A', 'B', 'C', 'D'};
xy   = [xb -yb; xb yb; -xb yb; -xb -yb];     % coordenades dels perns respecte a O

% Resultats del FEM (ANSYS): per a cada pern (files A, B, C, D) [Fx Fy Fz |F|] en N
% FEM(:,:,k) correspon al model k (t2 = 3, 30 i 300 mm)
FEM = cat(3, ...
    [ 12429    17363     76.687  21354;
     -12428    17539    -87.044  21496;
      -7896.4  -9478.8  -21.972  12337;
       7895.4  -9423.7   32.33   12294], ...
    [ 19714    15278   -413.51   24945;
     -19605    15292    418.3    24867;
      -6451.1  -7272    -33.175   9721.1;
       6342.1  -7298.3   28.384   9668.9], ...
    [ 31760    11676   -886.62   33850;
     -31778    11627    885.23   33849;
      -3647.2  -3665.6  -64.113   5171.4;
       3665    -3637.5   65.494   5164.1]);

%% APARTATS 1 i 2) Solució analítica
% hipòtesi 1: actuen els quatre perns
[Fan, ~, Fs, ~, M] = forces_perns(xy, F, e);
mod_an = hypot(Fan(:,1), Fan(:,2));
fprintf('Moment M = %.0f N·m,  F'' = %.0f N,  F'''' = %.0f N\n', M/1e3, F/4, norm(Fs(1,:)));
fprintf('\nANALITIC   Fx [N]    Fy [N]    |F| [N]\n');
for i = 1:4
    fprintf('  %s   %9.0f %9.0f %9.0f\n', noms{i}, Fan(i,1), Fan(i,2), mod_an(i));
end
fprintf('Equilibri: sum Fy = %.0f N,  sum Fx = %.0f N,  moment = %.0f N·mm (F·e = %.0f)\n', ...
    sum(Fan(:,2)), sum(Fan(:,1)), sum(xy(:,1).*Fan(:,2) - xy(:,2).*Fan(:,1)), F*e);

% hipòtesi 2: només actuen els dos perns de la dreta (A i B, els més propers a la càrrega)
[Fan2, ~, ~, O2, M2] = forces_perns(xy(1:2,:), F, e);
mod_an2 = hypot(Fan2(:,1), Fan2(:,2));
fprintf('\nHIPOTESI 2 (nomes A i B): centroide (%.0f, %.0f) mm, M = %.0f N·m\n', O2(1), O2(2), M2/1e3);
for i = 1:2
    fprintf('  %s   %9.0f %9.0f %9.0f\n', noms{i}, Fan2(i,1), Fan2(i,2), mod_an2(i));
end

%% APARTAT 3) Resultats del model d'elements finits
fprintf('\nFEM\n');
for k = 1:3
    fx = FEM(:,1,k); fy = FEM(:,2,k); fz = FEM(:,3,k); fm = FEM(:,4,k);
    fprintf('t2 = %3.0f mm: sum Fy = %.0f N, sum Fx = %.1f N, moment = %.0f N·mm, Fz/|F| max = %.1f %%\n', ...
        t2s(k), sum(fy), sum(fx), sum(xy(:,1).*fy - xy(:,2).*fx), 100*max(abs(fz)./fm));
    for i = 1:4
        fprintf('  %s   %9.0f %9.0f %9.0f\n', noms{i}, fx(i), fy(i), fm(i));
    end
end

%% APARTAT 4) Comparació i influència de la rigidesa
Fmax_an = max(mod_an);  Fmin_an = min(mod_an);
Fmax = zeros(1,3);  Fmin = zeros(1,3);
for k = 1:3
    Fmax(k) = max(FEM(:,4,k));  Fmin(k) = min(FEM(:,4,k));
end
param = (t2s/t1).^3;
fprintf('\nCOMPARACIO  (t2/t1)^3   Fmax [N]  Fmax/Fan   Fmin [N]  Fmin/Fan\n');
fprintf('  analitic  %9s %9.0f %9s %9.0f %9s\n', '-', Fmax_an, '-', Fmin_an, '-');
for k = 1:3
    fprintf('  FEM %d     %9.4g %9.0f %9.3f %9.0f %9.3f\n', k, param(k), Fmax(k), Fmax(k)/Fmax_an, Fmin(k), Fmin(k)/Fmin_an);
end

%% APARTAT 5) Factors de seguretat
A_d  = pi*d^2/4;
S_sy = K_SSY*Sy_b;
forces = [Fmax_an, max(mod_an2), Fmax];          % hipòtesi 1, hipòtesi 2 i 3 FEM
tau  = forces/A_d;
sig  = forces/(d*t1);
SF_b = Sy_b./sig;          % aixafament del pern
SF_c = Sy_p./sig;          % aixafament de la platina
SF_a = S_sy./tau;           % tallant del pern
SF_d = Sy_p./(forces(3:end)./(d*t2s));           % (informatiu) aixafament de la placa de suport (FEM)
fprintf('\nSF          analitic   FEM1   FEM2   FEM3\n');
fprintf('  F max [kN]   %s\n', num2str(forces/1e3, '%8.2f'));
fprintf('  tau [MPa]    %s\n', num2str(tau, '%8.1f'));
fprintf('  sigma [MPa]  %s\n', num2str(sig, '%8.1f'));
fprintf('  SF tallant   %s\n', num2str(SF_a, '%8.2f'));
fprintf('  SF aix.pern  %s\n', num2str(SF_b, '%8.2f'));
fprintf('  SF aix.plat. %s\n', num2str(SF_c, '%8.2f'));
fprintf('  SF aix.suport (informatiu) %s\n', num2str(SF_d, '%8.2f'));

%% FIGURA 1) Forces als perns (magenta: hipòtesi 1; taronja: hipòtesi 2; negre: FEM)
if ~exist('figures', 'dir'), mkdir('figures'); end
ESC    = 400;                     % N per mm de vector dibuixat
MAG    = [1 0 1];  ORA = [1 0.549 0];  NEG = [0 0 0];
titols = [{'Analític (hipòtesis 1 i 2)'}, arrayfun(@(t) sprintf('FEM, t_2 = %d mm', t), t2s, 'UniformOutput', false)];
fig1 = figure('Position', [100 100 760 640]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for j = 1:4
    nexttile; hold on
    plot(xy(:,1), xy(:,2), 'kx');
    for i = 1:4
        text(xy(i,1), xy(i,2)-8, noms{i}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        quiver(xy(i,1), xy(i,2), Fan(i,1)/ESC, Fan(i,2)/ESC, 0, 'Color', MAG, 'LineWidth', 1.8, 'MaxHeadSize', 0.8);
        if i <= 2
            quiver(xy(i,1), xy(i,2), Fan2(i,1)/ESC, Fan2(i,2)/ESC, 0, 'Color', ORA, 'LineWidth', 1.8, 'MaxHeadSize', 0.8);
        end
        if j > 1
            quiver(xy(i,1), xy(i,2), FEM(i,1,j-1)/ESC, FEM(i,2,j-1)/ESC, 0, 'Color', NEG, 'LineWidth', 1.8, 'MaxHeadSize', 0.8);
        end
    end
    text(3, 3, 'O', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    xline(0, 'k--'); yline(0, 'k--');
    axis equal; xlim([-220 220]); ylim([-150 150]); grid on; box on
    title(titols{j}, 'FontSize', 10);
    if j >= 3, xlabel('x (mm)'); end
    if mod(j, 2) == 1, ylabel('y (mm)'); end
end
exportgraphics(fig1, 'figures/DiAM_09_vectors.pdf');
exportgraphics(fig1, 'figures/DiAM_09_vectors.png', 'Resolution', 200);

%% FIGURA 2) Força al pern més carregat i al menys carregat en funció de (t2/t1)^3
fig2 = figure('Position', [100 100 640 520]);
semilogx(param, Fmax/1e3, 'ko-', 'LineWidth', 1.2, 'DisplayName', 'FEM: pern més carregat'); hold on
semilogx(param, Fmin/1e3, 'ks--', 'LineWidth', 1.2, 'DisplayName', 'FEM: pern menys carregat');
yline(Fmax_an/1e3,     'Color', MAG, 'LineStyle', '-',  'LineWidth', 1.5, 'DisplayName', 'hipòtesi 1: més carregat');
yline(Fmin_an/1e3,     'Color', MAG, 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'hipòtesi 1: menys carregat');
yline(max(mod_an2)/1e3,'Color', ORA, 'LineStyle', '-',  'LineWidth', 1.5, 'DisplayName', 'hipòtesi 2: més carregat');
yline(0,               'Color', ORA, 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'hipòtesi 2: menys carregat');
ylim([-2 52]); grid on
xlabel('(t_2/t_1)^3'); ylabel('força al pern (kN)');
legend('Location', 'southoutside', 'NumColumns', 2);
exportgraphics(fig2, 'figures/DiAM_09_rigidesa.pdf');
exportgraphics(fig2, 'figures/DiAM_09_rigidesa.png', 'Resolution', 200);

%% FUNCIONS LOCALS
function [Ft, Fp, Fs, O, M] = forces_perns(xy, F, xF)
% Força de cada pern (reacció sobre la barra) per a n perns iguals.
% xy: coordenades (n x 2); F: força vertical cap avall; xF: abscissa de la seva línia d'acció.
    n  = size(xy, 1);
    O  = mean(xy, 1);                                 % centroide (perns iguals)
    r  = xy - O;
    M  = F*(xF - O(1));                               % moment respecte al centroide
    Fp = repmat([0 F/n], n, 1);                       % primari, cap amunt
    Fs = M*[-r(:,2) r(:,1)]/sum(r(:).^2);             % secundari, perpendicular a r
    Ft = Fp + Fs;
end
