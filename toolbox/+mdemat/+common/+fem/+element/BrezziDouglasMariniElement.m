classdef BrezziDouglasMariniElement < mdemat.common.fem.element.HdivElement
    %BREZZIDOUGLASMARINIELEMENT Concrete BrezziDouglasMarini integral-moment element.
    methods
        function obj=BrezziDouglasMariniElement(varargin)
            if numel(varargin)==1&&isstruct(varargin{1})
                recipe=varargin{1};
            else
                recipe=mdemat.common.fem.internal.vectorElementRecipe(varargin{1},"BrezziDouglasMarini",varargin{2});
            end
            if ~isfield(recipe,'Family')||string(recipe.Family)~="BrezziDouglasMarini"
                error('mdemat:fem:ElementFamily','A BrezziDouglasMariniElement requires its own mathematical recipe.');
            end
            obj@mdemat.common.fem.element.HdivElement(recipe);
        end
    end
end
