classdef MultiIndexer
    %MULTIINDEXER Fixed one-based tensor index map, in F or C order.
    %   MultiIndexer(shape=s,style='F') is a value with immutable shape and
    %   strides. F order varies axis 1 fastest; C order varies the last axis
    %   fastest. Explicit expansion has a configurable working-byte budget.
    properties (SetAccess = private)
        Shape
        Style
    end
    properties (Dependent)
        NDims
    end
    properties (Constant)
        ValidPads = {'empty', 'wrap', 'edge', 'reflect', 'symmetric'}
    end
    properties (Access = private)
        Strides
        Count
    end
    methods
        function obj = MultiIndexer(options)
            arguments
                options.shape (1, :) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBePositive} = []
                options.style {mustBeMember(options.style, {'F', 'C'})} = 'F'
            end
            shape = exactIndexValues(options.shape, ...
                'mdemat:data:index:MultiIndexer:CapacityExceeded');
            assert(~isempty(shape), 'mdemat:data:index:MultiIndexer:MissingShape', ...
                'A nonempty shape is required at construction.');
            count = 1;
            for axis = 1:numel(shape)
                assert(shape(axis) <= floor(flintmax/count), ...
                    'mdemat:data:index:MultiIndexer:CapacityExceeded', ...
                    'Shape products must be exactly representable integers.');
                count = count*shape(axis);
            end
            obj.Shape = shape;
            obj.Style = char(options.style);
            obj.Count = count;
            obj.Strides = ones(size(shape));
            if strcmp(obj.Style, 'F')
                obj.Strides(2:end) = cumprod(shape(1:end-1));
            else
                obj.Strides(1:end-1) = fliplr(cumprod(fliplr(shape(2:end))));
            end
        end

        function count = get.NDims(obj)
            count = numel(obj.Shape);
        end

        function multi = generate(obj, options)
            %GENERATE Return ordered index rows; no allocation before budget check.
            arguments
                obj mdemat.data.index.MultiIndexer
                options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
            end
            assert(obj.Count <= floor(options.maxBytes/(32*obj.NDims)), ...
                'mdemat:data:index:MultiIndexer:CapacityExceeded', ...
                'Estimated index expansion exceeds maxBytes.');
            multi = obj.linearToMulti((1:obj.Count).');
        end

        function linear = multiToLinear(obj, multi, options)
            %MULTITOLINEAR Convert rows; empty padding returns zero outside.
            %   reflect excludes boundary repetition; symmetric includes it.
            %   A singleton reflected axis always maps to its only entry.
            arguments
                obj mdemat.data.index.MultiIndexer
                multi {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger}
                options.pad {mustBeMember(options.pad, ...
                    {'empty', 'wrap', 'edge', 'reflect', 'symmetric'})} = 'empty'
            end
            assert(ismatrix(multi) && size(multi, 2) == obj.NDims, ...
                'mdemat:data:index:MultiIndexer:InvalidInput', ...
                'Index rows must have NDims finite exactly representable entries.');
            multi = exactIndexValues(multi, 'mdemat:data:index:MultiIndexer:InvalidInput');
            switch char(options.pad)
                case 'wrap'
                    multi = mod(multi, obj.Shape);
                    multi = multi+(multi == 0).*obj.Shape;
                case 'edge'
                    multi = max(1, min(multi, obj.Shape));
                case 'reflect'
                    singleton = obj.Shape == 1;
                    multi(:, singleton) = 1;
                    axes = ~singleton;
                    period = 2*(obj.Shape(axes)-1);
                    assert(all(period <= flintmax), ...
                        'mdemat:data:index:MultiIndexer:CapacityExceeded', ...
                        'Reflection periods must be exactly representable.');
                    reduced = mod(mod(multi(:, axes), period)-1, period);
                    multi(:, axes) = min(reduced, period-reduced)+1;
                case 'symmetric'
                    period = 2*obj.Shape;
                    assert(all(period <= flintmax), ...
                        'mdemat:data:index:MultiIndexer:CapacityExceeded', ...
                        'Symmetric periods must be exactly representable.');
                    reduced = mod(mod(multi, period)-1, period);
                    multi = min(reduced, period-1-reduced)+1;
            end
            valid = all(multi >= 1 & multi <= obj.Shape, 2);
            linear = zeros(size(multi, 1), 1);
            linear(valid) = (multi(valid, :)-1)*obj.Strides(:)+1;
        end

        function multi = linearToMulti(obj, linear)
            %LINEARTOMULTI Return one row per index, preserving input order.
            arguments
                obj mdemat.data.index.MultiIndexer
                linear {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBePositive}
            end
            linear = exactIndexValues(linear, 'mdemat:data:index:MultiIndexer:IndexOutOfBounds');
            assert(all(linear(:) <= obj.Count), ...
                'mdemat:data:index:MultiIndexer:IndexOutOfBounds', ...
                'Linear indices must lie between one and prod(Shape).');
            multi = mod(floor((double(linear(:))-1)./obj.Strides), obj.Shape)+1;
        end

        function multi = factorToMulti(obj, factors, options)
            %FACTORTOMULTI Form ordered Cartesian rows from explicit vectors.
            arguments
                obj mdemat.data.index.MultiIndexer
                factors cell
                options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
            end
            assert(isvector(factors) && numel(factors) == obj.NDims, ...
                'mdemat:data:index:MultiIndexer:DimensionMismatch', ...
                'Specify one numeric factor vector per axis.');
            factors = reshape(factors, 1, []);
            counts = zeros(1, obj.NDims);
            for axis = 1:obj.NDims
                factor = factors{axis};
                assert(isnumeric(factor) && isreal(factor) && ...
                    (isvector(factor) || isempty(factor)) && ...
                    all(isfinite(factor(:)) & factor(:) == fix(factor(:))), ...
                    'mdemat:data:index:MultiIndexer:InvalidInput', ...
                    'Factor entries must be finite integer vectors.');
                factors{axis} = exactIndexValues(factor, ...
                    'mdemat:data:index:MultiIndexer:InvalidInput');
                counts(axis) = numel(factor);
            end
            if any(counts == 0)
                multi = zeros(0, obj.NDims);
                return;
            end
            positions = mdemat.data.index.MultiIndexer(shape=counts, style=obj.Style);
            rows = positions.generate(maxBytes=options.maxBytes);
            multi = zeros(size(rows));
            for axis = 1:obj.NDims
                factor = factors{axis};
                selected = factor(rows(:, axis));
                multi(:, axis) = selected(:);
            end
        end
    end
end

function values = exactIndexValues(values, identifier)
% Validate integer storage before conversion: uint64 can exceed flintmax by
% one while round-to-nearest double would hide that invalid input.
if isa(values, 'uint64')
    valid = all(values(:) <= uint64(flintmax));
elseif isa(values, 'int64')
    bound = int64(flintmax);
    valid = all(values(:) >= -bound & values(:) <= bound);
else
    valid = all(abs(double(values(:))) <= flintmax);
end
assert(valid, identifier, 'Indices must be exactly representable double integers.');
values = double(values);
end
