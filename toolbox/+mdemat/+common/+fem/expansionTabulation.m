function tabulation=expansionTabulation(space,xi,elements,order)
%EXPANSIONTABULATION Explicit local expansion via its actual element owner.
% The expansion and recipe families share physical table axes, not a basis
% construction algorithm. This entry preserves the existing helper API.
tabulation=mdemat.common.fem.cellTabulation(space,xi,elements=elements,derivativeOrder=order);
end
