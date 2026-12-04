classdef CrouzeixRaviartElement < mdemat.common.fem.element.RecipeElement
    %CROUZEIXRAVIARTELEMENT Concrete CrouzeixRaviart element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=CrouzeixRaviartElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=crouzeixRaviartRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="CrouzeixRaviart"
                error('mdemat:fem:ElementFamily','A CrouzeixRaviartElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
end
