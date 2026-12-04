classdef MassForm < mdemat.common.fem.BilinearForm
    %MASSFORM a(v,u)=integral conj(v)^T C u.
    methods
        function obj=MassForm(varargin)
            obj@mdemat.common.fem.BilinearForm(varargin{:});
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,0);
            nt=obj.Test.NLocalDofs;nu=obj.Trial.NLocalDofs;nq=numel(w);
            n=obj.Test.Element.ValueShape;
            if obj.Trial.Element.ValueShape~=n,error('mdemat:fem:ValueShape','Mass requires matching intrinsic shapes.');end
            tv=reshape(T.Values,nt,n,nq);uv=reshape(U.Values,nu,n,nq);shape=[n,n];
            C=obj.coefficientValues(geometry,xi,n,cellId,shape);
            A=obj.integratePair(tv,uv,C,geometry,w);
        end
    end
end
