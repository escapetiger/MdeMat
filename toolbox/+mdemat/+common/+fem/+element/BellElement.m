classdef BellElement < mdemat.common.fem.element.RecipeElement
    %BELLELEMENT Concrete Bell element with physical-dual stages.
    %   Degree and dual variants are constructor parameters, not extra classes.
    methods
        function obj=BellElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=bellRecipe(varargin{:});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="Bell"
                error('mdemat:fem:ElementFamily','A BellElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.RecipeElement(recipe);
        end
    end
    methods (Access=protected)
        function C=constraintMatrix(obj,geometry)
            C=obj.bellTraceConstraints(geometry);
        end
    end
end
