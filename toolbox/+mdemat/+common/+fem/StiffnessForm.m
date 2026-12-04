classdef StiffnessForm < mdemat.common.fem.BilinearForm
    %STIFFNESSFORM a(v,u)=integral grad(v)^* C grad(u)+conj(v) r u.
    methods
        function obj=StiffnessForm(varargin)
            obj@mdemat.common.fem.BilinearForm(varargin{:});
        end
    end
    methods (Access=protected)
        function A=localMatrix(obj,geometry,xi,w,cellId)
            [T,U]=obj.tabulatePair(xi,cellId,1);
            nt=obj.Test.NLocalDofs;nu=obj.Trial.NLocalDofs;d=obj.Test.NDims;nq=numel(w);
            if obj.Test.Element.ValueShape~=1||obj.Trial.Element.ValueShape~=1,error('mdemat:fem:ValueShape','Stiffness requires scalar fields.');end
            n=d;tv=reshape(T.Gradients,nt,d,nq);uv=reshape(U.Gradients,nu,d,nq);shape=[d,d];
            C=obj.coefficientValues(geometry,xi,n,cellId,shape);
            A=obj.integratePair(tv,uv,C,geometry,w);
            % Only the exact built-in declares that a numeric scalar zero
            % has no reaction stage. Derived methods and callbacks retain
            % their real stage calls even if their result happens to vanish.
            if strcmp(class(obj),'mdemat.common.fem.StiffnessForm')&& ...
                    isnumeric(obj.Reaction)&&isscalar(obj.Reaction)&&obj.Reaction==0
                return
            end
            R=obj.reactionValues(geometry,xi,cellId);
            A=A+obj.integratePair(reshape(T.Values,nt,1,nq),reshape(U.Values,nu,1,nq),R,geometry,w);
        end
    end
end
