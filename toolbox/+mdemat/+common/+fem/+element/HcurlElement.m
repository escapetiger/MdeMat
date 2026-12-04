classdef (Abstract) HcurlElement < mdemat.common.fem.element.RecipeElement
    %HCURLELEMENT Tangential-moment family with covariant Piola.
    %   v(F(xi))=J^(-T)*vhat(xi), preserving tangential circulation.
    methods
        function obj=HcurlElement(recipe)
            if string(recipe.Conformity)~="Hcurl"||string(recipe.MappingKind)~="covariantPiola"
                error('mdemat:fem:ElementFamily','H(curl) requires its circulation/Piola recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
    methods (Access=protected)
        function M=candidateMap(obj,geometry)
            M=geometry.Jacobian.'\eye(obj.NDims);
        end
    end
end
