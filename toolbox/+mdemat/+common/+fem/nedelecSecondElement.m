function element = nedelecSecondElement(varargin)
%NEDELECSECONDELEMENT Simplex H(curl) second-kind element, p=1,2.
%   The polynomial space is [P_p]^d. Face and cell tests use the compatible
%   Raviart-Thomas test spaces and physical entity Piola transformations.
element=mdemat.common.fem.element.NedelecSecondElement(varargin{:});
end
