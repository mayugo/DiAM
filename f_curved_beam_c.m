function [rc,rn,A,I]=f_curved_beam_c(ri,R)
% Variables d'entrada (segons figura): ri, R (radi de la secció)
% Variables de sortida: radi centroide (rc), radi fibra neutre (rn), 
%                       àrea (A), i moment de segon ordre (I)
A  = pi*R^2;
rc = ri + R;
rn = R^2/(2*(rc - sqrt(rc^2 - R^2)));
I  = pi*R^4/4;
end
