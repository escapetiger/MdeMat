function values=solveHermiteStage(matrix,rates,equilibrium,factor,base)
%SOLVEHERMITESTAGE Unit-mass forward substitution in the Hermite mode axis.
% Y_1=b_1, Y_k=b_k+a*T*(Y_(k-1)-E_(k-1))*rate_(k-1).
% Empty E denotes zero equilibrium without allocating a second field array.
% Callers own coefficient validation and verification of the physical stage.
values=base;
for k=2:size(base,2)
    previous=values(:,k-1);
    if ~isempty(equilibrium),previous=previous-equilibrium(:,k-1);end
    values(:,k)=base(:,k)+factor*((matrix*previous).*rates(k-1));
end
end
