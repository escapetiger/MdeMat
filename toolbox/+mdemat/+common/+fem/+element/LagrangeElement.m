classdef LagrangeElement < mdemat.common.fem.element.RecipeElement
    %LAGRANGEELEMENT Concrete Lagrange element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=LagrangeElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=lagrangeRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="Lagrange"
                error('mdemat:fem:ElementFamily','A LagrangeElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
end
