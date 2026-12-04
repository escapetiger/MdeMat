classdef NedelecFirstElement < mdemat.common.fem.element.HcurlElement
    %NEDELECFIRSTELEMENT Concrete NedelecFirst integral-moment element.
    methods
        function obj=NedelecFirstElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=mdemat.common.fem.internal.vectorElementRecipe(varargin{1},"NedelecFirst",varargin{2});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="NedelecFirst"
                error('mdemat:fem:ElementFamily','A NedelecFirstElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.HcurlElement(recipe);
        end
    end
end
