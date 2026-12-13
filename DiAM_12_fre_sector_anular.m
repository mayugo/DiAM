%% Fre de disc amb pastilles de sector anular (desgast uniforme)
% DiAM - Disseny i assaig de màquines (UdG)
% - Solució analítica de pa, F, re i rbar.
% - Integració numèrica genèrica sobre una malla cartesiana amb màscara:
%   la forma de la pastilla és la funció dins(x,y) i la llei de pressió p(x,y).
% - Estudi paramètric variant el radi interior ri, amb un bucle que troba
%   el mínim de la pressió màxima.
% - Anàlisi tèrmica d'una frenada.
clear; clc; close all;

%% Dades
ri    = 100;        % mm, radi interior de la pastilla
ro    = 140;        % mm, radi exterior de la pastilla
theta = 68;         % graus, angle del sector
f     = 0.37;       % coeficient de fricció dinàmic
Tt    = 1500e3;     % N·mm, parell de frenada total (dues pastilles)

I_eq  = 12;         % kg·m2, moment d'inèrcia equivalent del sistema que s'atura
n_0   = 1500;       % min-1, velocitat inicial del disc
m_d   = 8;          % kg, massa del disc
C_p   = 500;        % J/(kg·°C), calor específica de l'acer

h     = 0.5;        % mm, mida de les cel·les de la malla

T      = Tt/2;                  % N·mm, parell de cada pastilla
theta1 = deg2rad(90 - theta/2); % rad, pastilla simètrica respecte de l'eix y
theta2 = deg2rad(90 + theta/2); % rad

%% Geometria i llei de pressió
% La funció sector (al final del fitxer) retorna la màscara dins(X,Y), la llei de
% pressió p(X,Y) amb pa = 1 i el rectangle que conté la pastilla. Canviant
% aquestes funcions es pot calcular qualsevol forma de pastilla i qualsevol
% hipòtesi de pressió.
[dins, pres, caixa] = sector(ri, ro, theta1, theta2);

%% Cas base: analític i numèric
[pa, F, re, rb] = fre_analitic(ri, ro, theta1, theta2, f, T);
A_an = (theta2 - theta1)*(ro^2 - ri^2)/2;
[A_n, pa_n, F_n, re_n, rb_n] = fre_numeric(dins, pres, caixa, f, T, h);

fprintf('Cas base: ri = %g mm, ro = %g mm, theta = %g graus, h = %g mm\n', ri, ro, theta, h);
fprintf('%-6s %12s %12s\n', '', 'Analític', 'Numèric');
fprintf('%-6s %12.0f %12.0f   mm2\n', 'A',    A_an, A_n);
fprintf('%-6s %12.3f %12.3f   MPa\n', 'pa',   pa,   pa_n);
fprintf('%-6s %12.1f %12.1f   N\n',   'F',    F,    F_n);
fprintf('%-6s %12.1f %12.1f   mm\n',  're',   re,   re_n);
fprintf('%-6s %12.1f %12.1f   mm\n',  'rbar', rb,   rb_n);

%% Estudi paramètric: bucle en ri i cerca del mínim de pa
ri_min = 40; ri_max = 120; d_ri = 1;    % mm
ri_v = ri_min:d_ri:ri_max;
n    = numel(ri_v);
[pa_v, F_v, re_v, rb_v] = deal(zeros(1, n));
pa_best = inf; ri_best = NaN;
for k = 1:n
    % mateix càlcul numèric que el cas base, amb el radi interior ri_v(k)
    [dins_k, pres_k, caixa_k] = sector(ri_v(k), ro, theta1, theta2);
    [~, pa_v(k), F_v(k), re_v(k), rb_v(k)] = fre_numeric(dins_k, pres_k, caixa_k, f, T, h);
    if pa_v(k) < pa_best                 % guarda el mínim
        pa_best = pa_v(k); ri_best = ri_v(k);
    end
end
fprintf('\nBucle (pas %g mm): mínim de pa a ri = %.0f mm, pa = %.2f MPa\n', d_ri, ri_best, pa_best);

% comprovació amb el mínim analític, ri = ro/sqrt(3)
ri_opt = ro/sqrt(3);
pa_opt = fre_analitic(ri_opt, ro, theta1, theta2, f, T);
fprintf('Analític: ri = ro/sqrt(3) = %.1f mm, pa = %.2f MPa\n', ri_opt, pa_opt);

%% Anàlisi tèrmica d'una frenada
w_0 = 2*pi*n_0/60;              % rad/s
E   = 0.5*I_eq*w_0^2;           % J
t_f = I_eq*w_0/(Tt*1e-3);       % s, parell constant
P_0 = Tt*1e-3*w_0;              % W
P_m = E/t_f;                    % W
dT  = E/(m_d*C_p);              % °C
fprintf('\nFrenada: E = %.1f kJ, t_f = %.2f s, P_0 = %.0f kW, P_mitjana = %.0f kW, dT = %.1f °C\n', ...
        E/1e3, t_f, P_0/1e3, P_m/1e3, dT);

%% Figura 1: pa i F
fig1 = figure('Color', 'w');
yyaxis left
plot(ri_v, pa_v, 'LineWidth', 1.5); hold on
plot(ri_best, pa_best, 'o', 'MarkerFaceColor', 'auto');
ylabel('$p_a$ [MPa]', 'Interpreter', 'latex');
yyaxis right
plot(ri_v, F_v/1e3, 'LineWidth', 1.5);
ylabel('$F$ [kN]', 'Interpreter', 'latex');
xlabel('$r_i$ [mm]', 'Interpreter', 'latex');
grid on
exportgraphics(fig1, 'FRE_pa_F.pdf', 'ContentType', 'vector');

%% Figura 2: re i rbar
fig2 = figure('Color', 'w');
plot(ri_v, re_v, 'LineWidth', 1.5); hold on
plot(ri_v, rb_v, 'LineWidth', 1.5);
xlabel('$r_i$ [mm]', 'Interpreter', 'latex');
ylabel('$r$ [mm]', 'Interpreter', 'latex');
legend({'$r_e$', '$\bar{r}$'}, 'Interpreter', 'latex', 'Location', 'southeast');
grid on
exportgraphics(fig2, 'FRE_erres.pdf', 'ContentType', 'vector');

%% Funcions
function [pa, F, re, rb] = fre_analitic(ri, ro, theta1, theta2, f, T)
    % Solució analítica amb desgast uniforme (p = pa*ri/r)
    dth = theta2 - theta1;
    pa  = 2*T/(dth*f*ri*(ro^2 - ri^2));
    F   = dth*pa*ri*(ro - ri);
    re  = (ro + ri)/2;
    rb  = (cos(theta1) - cos(theta2))/dth*re;
end

function [dins, pres, caixa] = sector(ri, ro, theta1, theta2)
    % Sector anular amb desgast uniforme.
    % hypot(X,Y) = sqrt(X.^2 + Y.^2): distància r al centre (mòdul de (X,Y))
    dins  = @(X,Y) hypot(X,Y) >= ri & hypot(X,Y) <= ro & ...
                   atan2(Y,X) >= theta1 & atan2(Y,X) <= theta2;   % màscara
    pres  = @(X,Y) ri./hypot(X,Y);                                 % p = ri/r (pa = 1)
    caixa = [ro*cos(theta2), ro*cos(theta1), ri*min(sin(theta1), sin(theta2)), ro];
end

function [A, pa, F, re, rb] = fre_numeric(dins, pres, caixa, f, T, h)
    % Integració sobre una malla cartesiana amb màscara.
    %   dins(X,Y): true als punts de la pastilla (geometria)
    %   pres(X,Y): pressió amb pa = 1 (llei de pressió)
    %   caixa = [xmin xmax ymin ymax]: rectangle que conté la pastilla
    nx = ceil((caixa(2) - caixa(1))/h);
    ny = ceil((caixa(4) - caixa(3))/h);
    x  = caixa(1) + ((1:nx) - 0.5)*h;      % centres de les cel·les
    y  = caixa(3) + ((1:ny) - 0.5)*h;
    [X, Y] = meshgrid(x, y);
    M  = dins(X, Y);                        % màscara
    R  = hypot(X, Y);                       % distància r al centre: sqrt(X.^2 + Y.^2), mòdul de (X,Y)
    P  = zeros(size(X));
    P(M) = pres(X(M), Y(M));
    dA = h*h;
    A  = sum(M, 'all')*dA;
    SF = sum(P, 'all')*dA;
    ST = sum(f*P.*R, 'all')*dA;
    SM = sum(P.*Y, 'all')*dA;
    pa = T/ST;
    F  = pa*SF;
    re = T/(f*F);
    rb = pa*SM/F;
end
