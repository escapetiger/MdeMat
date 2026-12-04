function element = brezziDouglasMariniElement(varargin)
%BREZZIDOUGLASMARINIELEMENT Simplex H(div) BDM_p, p=1,2.
%   The polynomial space is [P_p]^d. Interior tests are the canonical
%   Nedelec first-kind space with index p-2, rather than selected rank rows.
element=mdemat.common.fem.element.BrezziDouglasMariniElement(varargin{:});
end
