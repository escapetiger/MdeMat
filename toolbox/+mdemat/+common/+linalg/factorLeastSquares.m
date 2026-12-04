function factor = factorLeastSquares(matrix)
%FACTORLEASTSQUARES Full-column-rank equilibrated QR without normal equations.
% Column scaling preserves a tall least-squares objective; row scaling is
% applied only to square equations. The returned plain factor has no cache.
arguments
    matrix (:,:) {mustBeNumeric,mustBeFinite,mustBeNonempty}
end
    if ~isfloat(matrix),error('mdemat:linalg:MatrixType','QR requires a floating-point matrix.');end
    if size(matrix, 1) < size(matrix, 2)
        error('mdemat:linalg:UnderdeterminedSystem', ...
            'The fitting functionals must not underdetermine the coefficients.');
    end
    % Column scaling preserves the least-squares objective while
    % avoiding a rank decision based on the units of each mode.
    columnScale = max(max(abs(real(matrix)), [], 1), max(abs(imag(matrix)), [], 1));
    if any(columnScale == 0)
        error('mdemat:linalg:RankDeficient', 'An operator column is identically zero.');
    end
    balanced = matrix./columnScale;
    rowScale = ones(size(matrix, 1), 1, 'like', real(matrix));
    if size(matrix, 1) == size(matrix, 2)
        % Row equilibration is equivalent for square equations;
        % applying it to a tall design would change its LS metric.
        rowScale = max(max(abs(real(balanced)), [], 2), max(abs(imag(balanced)), [], 2));
        if any(rowScale == 0)
            error('mdemat:linalg:RankDeficient', 'An operator row is identically zero.');
        end
        balanced = balanced./rowScale;
    end
    [q, r, permutation] = qr(balanced, 0);
    diagonal = abs(diag(r));
    threshold = max(size(matrix))*eps(class(matrix))*norm(r, inf);
    if any(diagonal <= threshold) || numel(diagonal) ~= size(matrix, 2)
        error('mdemat:linalg:RankDeficient', 'The equilibrated operator lacks full column rank.');
    end
    factor = struct('Q', q, 'R', r, 'Permutation', permutation, ...
        'Rows', size(matrix, 1), 'ColumnScale', columnScale, 'RowScale', rowScale);
end
