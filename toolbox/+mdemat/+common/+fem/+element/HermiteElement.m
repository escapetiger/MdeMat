classdef HermiteElement < mdemat.common.fem.element.RecipeElement
    %HERMITEELEMENT Concrete Hermite element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=HermiteElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=hermiteRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="Hermite"
                error('mdemat:fem:ElementFamily','A HermiteElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
end
