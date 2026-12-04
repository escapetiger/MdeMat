classdef (Abstract) HdivElement < mdemat.common.fem.element.RecipeElement
    %HDIVELEMENT Integral normal-flux family with signed contravariant Piola.
    %   v(F(xi))=J*vhat(xi)/det(J), including orientation reversal.
    methods
        function obj=HdivElement(recipe)
            if string(recipe.Conformity)~="Hdiv"||string(recipe.MappingKind)~="contravariantPiola"
                error('mdemat:fem:ElementFamily','H(div) requires its normal-flux/Piola recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
    methods (Access=protected)
        function M=candidateMap(~,geometry)
            M=geometry.Jacobian/det(geometry.Jacobian);
        end
    end
end
