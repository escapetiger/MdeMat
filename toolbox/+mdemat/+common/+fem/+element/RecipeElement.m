classdef (Abstract) RecipeElement < mdemat.common.fem.Element
    %RECIPEELEMENT Ciarlet element (K,P,N) with physical canonical duals.
    %   Concrete scalar families supply their immutable numeric recipe. The
    %   actual owner supplies candidate, dual and mapped-basis stages.
    methods
        function obj=RecipeElement(recipe)
            obj@mdemat.common.fem.Element(recipe);
        end
    end
    methods (Access=protected)
        function validateCellGeometry(~,~)
            % Method-specific capabilities are implemented by concrete families.
        end
        function C=constraintMatrix(obj,~)
            C=zeros(0,size(obj.Recipe.Coefficients,3));
        end
        function [v,g,h]=referenceCandidates(obj,xi,order)
            [v,g,h]=mdemat.common.fem.polynomialTabulation( ...
                obj.Recipe.Exponents,obj.Recipe.Coefficients,xi,order);
        end
        function M=candidateMap(obj,~)
            M=eye(obj.ValueShape);
        end
    end
end
