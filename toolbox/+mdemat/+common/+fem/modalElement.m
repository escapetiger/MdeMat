function element = modalElement(varargin)
%MODALELEMENT Orthonormal reference-cell modal Pp/Qp discontinuous element.
% Coefficients are Gram-dual moments, never samples at presumed nodes.
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.ModalElement(varargin{:});
end
