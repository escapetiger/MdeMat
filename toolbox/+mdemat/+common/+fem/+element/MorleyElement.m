classdef MorleyElement < mdemat.common.fem.element.RecipeElement
    %MORLEYELEMENT Concrete Morley element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=MorleyElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=morleyRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="Morley"
                error('mdemat:fem:ElementFamily','A MorleyElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
end
