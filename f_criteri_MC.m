function [SF,mode] = f_criteri_MC(S_ut, S_uc, sigma_A, sigma_B)
% Calcula el coeficient de seguretat a trencament pel criteri de Coulomb-Mohr:
%   sigma_A = tensio principal major
%   sigma_B = tensio principal menor

if (sigma_A<sigma_B) % ordena adequadament les tensions de sigma_A>sigma_B  
   [sigma_A,sigma_B]=deal(sigma_B,sigma_A);
end

if (sigma_A>=0 & sigma_B>=0)
    SF = S_ut/sigma_A;
    mode = 'tensile';
elseif (sigma_A<=0 & sigma_B<=0)
    SF = S_uc/abs(sigma_B);
    mode = 'compression';
else
    SF = 1/(sigma_A/S_ut-sigma_B/S_uc);
    mode = 'TC';
end

end