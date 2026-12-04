classdef HessianForm < mdemat.common.fem.BilinearForm
    %HESSIANFORM a(v,u)=integral Hessian(v)^* C Hessian(u).
    methods
        function obj=HessianForm(varargin)
            obj@mdemat.common.fem.BilinearForm(varargin{:});
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,2);
            nt=obj.Test.NLocalDofs;nu=obj.Trial.NLocalDofs;d=obj.Test.NDims;nq=numel(w);
            if obj.Test.Element.ValueShape~=1||obj.Trial.Element.ValueShape~=1,error('mdemat:fem:ValueShape','Hessian requires scalar fields.');end
            n=d*d;tv=reshape(T.Hessians,nt,n,nq);uv=reshape(U.Hessians,nu,n,nq);shape=[d,d,d,d];
            C=obj.coefficientValues(geometry,xi,n,cellId,shape);
            A=obj.integratePair(tv,uv,C,geometry,w);
        end
    end
end
