classdef SeparableFunction < mdemat.data.function.Function
    %SEPARABLEFUNCTION Ordered products of scalar modes from factor mappings.
    %   factors is a nonempty row cell (or an object array) of Functions.
    %   Dense mode rows follow kron(factor1,...,factorN), last factor fastest.
    %   P/Q use one-based F-ordered index sets: P uses
    %   total degree < min(factor mode counts), Q uses the corresponding box.
    %   Numeric points share a sampling axis. Cell points form a Cartesian
    %   grid, with the last factor's points fastest. Structure is read-only.
    properties (SetAccess = private)
        Factors
        PatternKind
        ModeIndices
        MaxOutputBytes
    end
    properties (Dependent)
        NFactors
        NFactorCodims
        IsSparse
    end
    methods
        function obj = SeparableFunction(options)
            arguments
                options.factors = {}
                options.pattern {mustBeMember(options.pattern, {'', 'P', 'Q'})} = ''
                options.maxOutputBytes (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = 256*1024^2
            end
            factors = options.factors;
            if isa(factors, 'mdemat.data.function.Function')
                factors = arrayfun(@(i) factors(i), 1:numel(factors), 'UniformOutput', false);
            end
            valid = iscell(factors) && ~isempty(factors) && isvector(factors) && ...
                all(cellfun(@(f) isa(f, 'mdemat.data.function.Function') && isscalar(f), factors));
            assert(valid, 'mdemat:common:approximation:SeparableFunction:InvalidFactor', ...
                'Specify a nonempty vector of scalar Function factors.');
            factors = reshape(factors, 1, []);
            nDims = sum(cellfun(@(f) f.NDims, factors));
            counts = cellfun(@(f) f.NCodims, factors);
            count = numel(factors);
            if any(counts == 0)
                modes = zeros(0, count);
            else
                switch char(options.pattern)
                    case 'P'
                        modes = mdemat.data.index.sumBoundedIndices(count, count+min(counts)-1);
                    case 'Q'
                        modes = mdemat.data.index.boxIndices(count, min(counts));
                    otherwise
                        modes = mdemat.data.index.boxIndices(count, counts, style='C');
                end
            end
            obj@mdemat.data.function.Function(nDims=nDims, nCodims=size(modes, 1));
            obj.Factors = factors;
            obj.PatternKind = char(options.pattern);
            obj.ModeIndices = modes;
            obj.MaxOutputBytes = options.maxOutputBytes;
        end

        function values = eval(obj, points)
            %EVAL Evaluate numeric batches or a Cartesian cell of point batches.
            if ~iscell(points)
                values = eval@mdemat.data.function.Function(obj, points);
                return;
            end
            values = obj.evaluateFactors(points, zeros(1, obj.NDims));
        end

        function values = diff(obj, points, order)
            %DIFF Differentiate in the concatenated input-coordinate order.
            if ~iscell(points)
                values = diff@mdemat.data.function.Function(obj, points, order);
                return;
            end
            valid = isnumeric(order) && isreal(order) && isvector(order) && ...
                numel(order) == obj.NDims && ...
                all(isfinite(order(:)) & order(:) >= 0 & order(:) == fix(order(:))) && ...
                all(order(:) <= flintmax);
            assert(valid, 'mdemat:data:function:Function:InvalidInput', ...
                'Derivative orders must be finite nonnegative integer entries.');
            values = obj.evaluateFactors(points, double(order(:).'));
        end

        function count = get.NFactors(obj)
            count = numel(obj.Factors);
        end
        function counts = get.NFactorCodims(obj)
            counts = cellfun(@(factor) factor.NCodims, obj.Factors);
        end
        function value = get.IsSparse(obj)
            value = ~isempty(obj.PatternKind);
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            values = obj.evaluateFactors(points, zeros(1, obj.NDims));
        end
        function values = diffImpl(obj, points, order)
            values = obj.evaluateFactors(points, order);
        end
    end
    methods (Access = private)
        function values = evaluateFactors(obj, points, order)
            cartesian = iscell(points);
            pointCounts = zeros(1, obj.NFactors);
            if cartesian
                assert(isvector(points) && numel(points) == obj.NFactors, ...
                    'mdemat:common:approximation:SeparableFunction:InvalidInput', ...
                    'Cell points must contain one batch per factor.');
                % Validate every sampling shape before evaluating any factor.
                % Function permits d-by-s1-by-... inputs, so size(batch,2)
                % alone is not the number of points in a Cartesian factor.
                for index = 1:obj.NFactors
                    batch = points{index};
                    factor = obj.Factors{index};
                    assert(isfloat(batch) && size(batch, 1) == factor.NDims, ...
                        'mdemat:data:function:Function:InvalidInput', ...
                        'Each factor requires single/double points with its NDims rows.');
                    pointCounts(index) = numel(batch)/factor.NDims;
                end
                outputCount = 1;
                if any(pointCounts == 0), outputCount = 0; end
                for count = pointCounts
                    if outputCount > 0 && outputCount > flintmax/count
                        error('mdemat:approximation:OutputBudget', 'Cartesian point count exceeds exact integer capacity.');
                    end
                    outputCount = outputCount*count;
                end
            else
                outputCount = size(points, 2);
                pointCounts(:) = outputCount;
            end
            if outputCount > 0 && obj.NCodims > flintmax/outputCount
                error('mdemat:approximation:OutputBudget', ...
                    'Separable output element count exceeds exact integer capacity.');
            end
            % Sixteen bytes cover a complex double output element. This is
            % an output budget, excluding the factor evaluation workspaces.
            if obj.NCodims > 0 && outputCount > obj.MaxOutputBytes/(16*obj.NCodims)
                error('mdemat:approximation:OutputBudget', ...
                    'Separable output exceeds maxOutputBytes; split point batches or explicitly raise the budget.');
            end
            if outputCount == 0 || obj.NCodims == 0
                values = zeros(obj.NCodims, outputCount);
                return;
            end
            factors = cell(1, obj.NFactors);
            firstAxis = 1;
            for index = 1:obj.NFactors
                factor = obj.Factors{index};
                axes = firstAxis+(0:factor.NDims-1);
                if cartesian
                    batch = points{index};
                else
                    batch = points(axes, :);
                end
                factors{index} = reshape(factor.diff(batch, order(axes)), ...
                    factor.NCodims, pointCounts(index));
                firstAxis = firstAxis+factor.NDims;
            end
            if ~obj.IsSparse
                if cartesian
                    values = mdemat.utils.array.kronecker(factors);
                else
                    values = mdemat.utils.array.khatrirao(factors);
                end
            else
                for index = 1:obj.NFactors
                    factors{index} = factors{index}(obj.ModeIndices(:, index), :);
                end
                if cartesian
                    factors = cellfun(@transpose, factors, 'UniformOutput', false);
                    values = mdemat.utils.array.khatrirao(factors).';
                else
                    values = factors{1};
                    for index = 2:obj.NFactors
                        values = values.*factors{index};
                    end
                end
            end
            obj.checkOutput(values, outputCount);
        end
    end
end
