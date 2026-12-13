%% Suport en voladís de secció en T: vida limitada i dany acumulat
% DiAM - Disseny i assaig de màquines (UdG)
% J.A. Mayugo 2016, modificat 2021 i 2026
% - Apartat 2: factors de seguretat per a vida infinita (apèndix A), punts a i b.
% - Apartat 3: dany de cada pas de càrrega als punts a i b (corba S-N i Goodman).
% - Apartat 4: dany acumulat amb la regla de Palmgren-Miner.
% Fa servir la funció generalitzada f_fatiga_generalitzada (apartat 1).
clear; clc; close all;

%% Dades
% material: acer forjat
S_ut = 540;           % MPa, resistència a tracció
S_y  = 320;           % MPa, límit elàstic
% corba S-N (figura 2)
S_0 = 0.9*S_ut;       % MPa, resistència a N_0
N_0 = 1e3;            % cicles
N_e = 1e6;            % cicles
% geometria
x  = 140;             % mm, distància de la força a l'encastament
bf = 36; tf = 10;     % mm, amplada i gruix de l'ala
bw = 10; hw = 22;     % mm, gruix i alçada de l'ànima
% concentració de tensions (r/d = 0.1, D/d = 1.6)
K_t = 1.85;
q   = 0.8;
% apèndix A
F_min_A = 800; F_max_A = 2100;                 % N
% taula 1: passos de càrrega
n_i   = [5e4 4e4 5e3 1e5 5e4 8e5];             % cicles
F_min = [2000 1000 1300 4000 100 800];         % N
F_max = [6400 5800 3800 7200 4600 2100];       % N

%% Propietats de la secció en T
A   = bf*tf + bw*hw;                                       % mm2
y_c = (bf*tf*tf/2 + bw*hw*(tf + hw/2))/A;                  % mm, des de la base de l'ala
I   = bf*tf^3/12 + bf*tf*(y_c - tf/2)^2 + ...
      bw*hw^3/12 + bw*hw*(tf + hw/2 - y_c)^2;              % mm4
y_pts = [y_c, y_c - (tf + hw)];                            % mm, punts a i b
nom   = {'a', 'b'};
K_f = 1 + q*(K_t - 1);

%% Límit de fatiga corregit
S_ep = 0.5*S_ut;
k_a  = 272*S_ut^(-0.995);             % acer forjat
d_e  = 0.808*A^0.5;                   % mm, diàmetre equivalent
k_b  = (d_e/7.62)^(-0.107);
k_c  = 1;                             % flexió
S_e  = k_a*k_b*k_c*S_ep;

fprintf('Secció: y_c = %.2f mm, I = %.0f mm4, K_f = %.2f\n', y_c, I, K_f);
fprintf('Límit de fatiga: k_a = %.3f, k_b = %.3f, S_e = %.1f MPa\n', k_a, k_b, S_e);

% tensions mitjana i alterna (amb K_f) i tensió màxima en valor absolut
tensions = @(Fmin, Fmax, y) deal( (Fmax + Fmin)*x*y/I/2, ...
                                  abs(Fmax - Fmin)*x*y/I/2*K_f, ...
                                  max(abs([Fmin Fmax]))*x*abs(y)/I );

%% Apartat 2: vida infinita (apèndix A)
fprintf('\nApartat 2: factors de seguretat per a vida infinita\n');
for p = 1:2
    [s_m, s_a, s_ext] = tensions(F_min_A, F_max_A, y_pts(p));
    s_a = abs(s_a);
    if s_m > 0
        SF_f = 1/(s_a/S_e + s_m/S_ut);    % Goodman
    else
        SF_f = S_e/s_a;                   % la compressió no redueix S_e
    end
    SF_e = S_y/s_ext;
    fprintf('  punt %s: s_m = %6.1f MPa, s_a = %5.1f MPa, SF_f = %.2f, SF_e = %.2f\n', ...
            nom{p}, s_m, s_a, SF_f, SF_e);
end

%% Apartats 3 i 4: dany de cada pas i dany acumulat
D_pas = zeros(2, numel(n_i));
D_tot = zeros(1, 2);
for p = 1:2
    fprintf('\nPunt %s\n', nom{p});
    fprintf('%3s %7s %6s %7s %9s %9s %6s  %s\n', 'pas', 's_m', 's_a', '|s|max', 'n', 'N', 'D', 'mode');
    for k = 1:numel(n_i)
        [s_m, s_a, s_ext] = tensions(F_min(k), F_max(k), y_pts(p));
        s_a = abs(s_a);
        [N, mode] = f_fatiga_generalitzada(s_m, s_a, S_ut, S_0, N_0, S_e, N_e);
        if N > 0, D_pas(p,k) = n_i(k)/N; else, D_pas(p,k) = Inf; end
        avis = '';
        if s_ext > S_y, avis = '  (|s|max > S_y)'; end
        fprintf('%3d %7.1f %6.1f %7.1f %9.2e %9.2e %6.3f  %s%s\n', ...
                k, s_m, s_a, s_ext, n_i(k), N, D_pas(p,k), mode, avis);
    end
    D_tot(p) = sum(D_pas(p,:));
    if D_tot(p) >= 1
        fprintf('Dany acumulat (Palmgren-Miner): D = %.2f  -> falla\n', D_tot(p));
    else
        fprintf('Dany acumulat (Palmgren-Miner): D = %.2f  -> resisteix (%.1f blocs de càrrega)\n', ...
                D_tot(p), 1/D_tot(p));
    end
end

%% Figura: dany de cada pas de càrrega
fig = figure('Color', 'w');
bar(1:numel(n_i), D_pas');
hold on; yline(1, '--k');
xlabel('Pas de càrrega');
ylabel('Dany $D_i = n_i/N_i$', 'Interpreter', 'latex');
legend({sprintf('punt a (D = %.2f)', D_tot(1)), sprintf('punt b (D = %.2f)', D_tot(2))}, ...
       'Location', 'northeast');
grid on
exportgraphics(fig, 'FAT_dany.pdf', 'ContentType', 'vector');
