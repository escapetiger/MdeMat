classdef ExpansionElement < mdemat.common.fem.Element
    %EXPANSIONELEMENT Explicit scalar reference basis and coefficient pairings.
    methods
        function obj=ExpansionElement(varargin)
            obj@mdemat.common.fem.Element(varargin{:});
            if ~isempty(obj.Recipe),error('mdemat:fem:ElementFamily','An expansion needs an explicit basis.');end
        end
    end
end
