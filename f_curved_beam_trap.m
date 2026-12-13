function [rc,rn,A,I]=f_curved_beam_trap(ri,ro,bi,bo)
% Variables d'entrada (segons figura): ri, ro, bi (amplada interior), bo (amplada exterior)
% Variables de sortida: radi centroide (rc), radi fibra neutre (rn), 
%                       àrea (A), i moment de segon ordre (I)
h  = ro-ri;
A  = h*(bi+bo)/2;
rc = ri + h/3*(bi+2*bo)/(bi+bo);
rn = A/(bo-bi+(bi*ro-bo*ri)/h*log(ro/ri));
I  = h^3*(bi^2+4*bi*bo+bo^2)/(36*(bi+bo));
end
