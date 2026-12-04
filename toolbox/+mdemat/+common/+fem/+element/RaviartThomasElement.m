classdef RaviartThomasElement < mdemat.common.fem.element.HdivElement
    %RAVIARTTHOMASELEMENT Concrete RaviartThomas integral-moment element.
    methods
        function obj=RaviartThomasElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=mdemat.common.fem.internal.vectorElementRecipe(varargin{1},"RaviartThomas",varargin{2});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="RaviartThomas"
                error('mdemat:fem:ElementFamily','A RaviartThomasElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.HdivElement(recipe);
        end
    end
end
