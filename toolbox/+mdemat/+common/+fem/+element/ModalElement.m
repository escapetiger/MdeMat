classdef ModalElement < mdemat.common.fem.element.RecipeElement
    %MODALELEMENT Concrete Modal element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=ModalElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=modalRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="Modal"
                error('mdemat:fem:ElementFamily','A ModalElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
end
