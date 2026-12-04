classdef Polytope
    % POLYTOPE Value description of vertices and complete facet connectivity.
    %   Vertices are d-by-nv; Faces contains indices of each facet. This
    %   description does not promise convexity or an arbitrary volume method.
    %   common.geometry.classifyPolytope performs convex-domain queries.
    properties (SetAccess = private)
        Vertices
        Faces
    end
    properties (Dependent)
        NDims
        NFaces
    end
    methods

        function obj = Polytope(v, f)
            assert(isfloat(v) && isreal(v) && ismatrix(v) && ...
                   size(v, 1) >= 1 && size(v, 2) >= size(v, 1) + 1 && all(isfinite(v), 'all'), ...
                   'mdemat:data:geometry:Polytope:InvalidInput', 'Require finite d-by-nv vertices.');
            assert(iscell(f) && isvector(f) && ~isempty(f), ...
                   'mdemat:data:geometry:Polytope:InvalidInput', 'Provide explicit facet index lists.');
            for k = 1:numel(f)
                idx = f{k};
                assert(isnumeric(idx) && isreal(idx) && isvector(idx) && ...
                       numel(idx) >= size(v, 1) && all(isfinite(idx)) && ...
                       all(idx == fix(idx)) && all(idx >= 1 & idx <= size(v, 2)) && ...
                       numel(unique(idx)) == numel(idx), ...
                       'mdemat:data:geometry:Polytope:InvalidInput', 'Invalid facet vertex indices.');
                f{k} = double(idx(:).');
            end
            obj.Vertices = double(v);
            obj.Faces = f(:).';
        end

        function d = get.NDims(obj)
            d = size(obj.Vertices, 1);
        end

        function n = get.NFaces(obj)
            n = numel(obj.Faces);
        end

    end
end
