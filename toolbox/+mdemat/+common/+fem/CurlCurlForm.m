classdef CurlCurlForm < mdemat.common.fem.BilinearForm
    %CURLCURLFORM a(v,u)=integral curl(v)^* C curl(u).
    methods
        function obj=CurlCurlForm(varargin)
            obj@mdemat.common.fem.BilinearForm(varargin{:});
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,1);
            nt=obj.Test.NLocalDofs;nu=obj.Trial.NLocalDofs;nq=numel(w);
            if isempty(T.Curl)||isempty(U.Curl),error('mdemat:fem:ValueShape','Curl-curl requires intrinsic vector fields.');end
            n=size(T.Curl,2);tv=reshape(T.Curl,nt,n,nq);uv=reshape(U.Curl,nu,n,nq);shape=[n,n];
            C=obj.coefficientValues(geometry,xi,n,cellId,shape);
            A=obj.integratePair(tv,uv,C,geometry,w);
        end
    end
end
