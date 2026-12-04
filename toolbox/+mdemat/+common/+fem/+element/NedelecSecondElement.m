classdef NedelecSecondElement < mdemat.common.fem.element.HcurlElement
    %NEDELECSECONDELEMENT Concrete NedelecSecond integral-moment element.
    methods
        function obj=NedelecSecondElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=mdemat.common.fem.internal.vectorElementRecipe(varargin{1},"NedelecSecond",varargin{2});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="NedelecSecond"
                error('mdemat:fem:ElementFamily','A NedelecSecondElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.HcurlElement(recipe);
        end
    end
end
