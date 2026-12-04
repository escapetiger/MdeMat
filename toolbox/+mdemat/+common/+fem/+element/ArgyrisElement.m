classdef ArgyrisElement < mdemat.common.fem.element.RecipeElement
    %ARGYRISELEMENT Concrete Argyris element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=ArgyrisElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=argyrisRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="Argyris"
                error('mdemat:fem:ElementFamily','A ArgyrisElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
end
