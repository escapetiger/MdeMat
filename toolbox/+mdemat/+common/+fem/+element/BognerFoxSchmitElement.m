classdef BognerFoxSchmitElement < mdemat.common.fem.element.RecipeElement
    %BOGNERFOXSCHMITELEMENT Concrete BognerFoxSchmit element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=BognerFoxSchmitElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=bognerFoxSchmitRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="BognerFoxSchmit"
                error('mdemat:fem:ElementFamily','A BognerFoxSchmitElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
    methods (Access=protected)
        function validateCellGeometry(~,geometry)
            J=geometry.Jacobian;tolerance=100*eps*norm(J,inf);
            if any(sum(abs(J)>tolerance,1)~=1)||any(sum(abs(J)>tolerance,2)~=1)
                error('mdemat:fem:GeometryCapability','Bogner-Fox-Schmit requires axis-aligned rectangles.');
            end
        end
    end
end
