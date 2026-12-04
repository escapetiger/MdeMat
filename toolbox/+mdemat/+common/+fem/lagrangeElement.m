function element = lagrangeElement(varargin)
%LAGRANGEELEMENT Simplex Pp or tensor Qp nodal elements, p=0,...,4.
% H1 uses barycentric equispaced simplex / tensor Gauss-Lobatto nodes.
% p=0 and tensor Gauss nodes require conformity="L2".
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.LagrangeElement(varargin{:});
end
