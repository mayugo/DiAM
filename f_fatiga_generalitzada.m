function [N, mode] = f_fatiga_generalitzada(sigma_m, sigma_a, S_ut, S_0, N_0, S_e, N_e)
% Vida esperada (nombre de cicles) per a un estat de càrrega equivalent, amb la
% corba S-N generalitzada (funció de Basquin) i la regla de Goodman.
%
% Generalització de f_fatiga_limitada per a tensió mitjana de tracció i de
% compressió:
%   - sigma_m > 0 (tracció): la tensió mitjana redueix la resistència a fatiga.
%     Es treballa amb sigma_max i amb la corba S-N de la relació A = sigma_a/sigma_m
%     (regla de Goodman).
%   - sigma_m <= 0 (compressió o alternant pura): la tensió mitjana no redueix la
%     resistència a fatiga. Es treballa amb sigma_a i amb la corba S-N per a R = -1.
%
%   sigma_m = tensió equivalent mitjana
%   sigma_a = tensió equivalent alterna (positiva)
%   S_ut    = resistència a tracció
%   S_0     = resistència a N_0, per a R = -1
%   N_0     = cicles
%   S_e     = límit de fatiga a N_e, per a R = -1
%   N_e     = cicles

sigma_a = abs(sigma_a);
if sigma_m > 0                          % tracció: corba S-N per a la relació A
    S_ref = sigma_m + sigma_a;          % tensió màxima
    A   = sigma_a/sigma_m;              % A = (1-R)/(1+R)
    Sfe = (1+A)*S_ut/(1+A*S_ut/S_e);
    Sf0 = (1+A)*S_ut/(1+A*S_ut/S_0);
else                                    % compressió: corba S-N per a R = -1
    S_ref = sigma_a;                    % tensió alterna
    Sfe = S_e;
    Sf0 = S_0;
end

if abs(sigma_m) + sigma_a > S_ut        % tensió extrema per sobre de S_ut
    N = 0;
    mode = 'falla estatica';
elseif S_ref > Sf0                      % tram de baix nombre de cicles
    b_1 = (log10(S_ut)-log10(Sf0))/(log10(1)-log10(N_0));
    a_1 = 10^(log10(S_ut)-b_1*log10(1));
    N = (S_ref/a_1)^(1/b_1);
    mode = 'baix #cicles: vida limitada';
elseif S_ref > Sfe                      % tram d'alt nombre de cicles
    b_2 = (log10(Sf0)-log10(Sfe))/(log10(N_0)-log10(N_e));
    a_2 = 10^(log10(Sf0)-b_2*log10(N_0));
    N = (S_ref/a_2)^(1/b_2);
    mode = 'alt #cicles: vida limitada';
else
    N = Inf;
    mode = 'alt #cicles: vida ilimitada';
end
end
