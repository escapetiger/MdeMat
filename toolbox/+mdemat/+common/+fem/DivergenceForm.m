classdef DivergenceForm < mdemat.common.fem.BilinearForm
    %DIVERGENCEFORM a(q,u)=integral conj(q) c div(u).
    methods
        function obj=DivergenceForm(varargin)
            obj@mdemat.common.fem.BilinearForm(varargin{:});
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,1);
            nt=obj.Test.NLocalDofs;nu=obj.Trial.NLocalDofs;d=obj.Test.NDims;nq=numel(w);
            if obj.Test.Element.ValueShape~=1||obj.Trial.Element.ValueShape~=d,error('mdemat:fem:ValueShape','Divergence requires scalar test and vector trial.');end
            n=1;tv=reshape(T.Values,nt,1,nq);uv=reshape(U.Divergence,nu,1,nq);shape=[1,1];
            C=obj.coefficientValues(geometry,xi,n,cellId,shape);
            A=obj.integratePair(tv,uv,C,geometry,w);
        end
    end
end
