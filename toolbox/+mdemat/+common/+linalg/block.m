function S = block(As, Ms, Ns, options)
% BLOCK Constructs a block matrix from a 2D cell array of matrices.
%
%   S = block(As) infers the block dimensions and returns a block matrix
%   from a cell array of matrices.
%
%   S = block(As, Ms, Ns) returns a block matrix from a cell array of
%   matrices with specified row and column dimensions.
%
%   Each nonempty cell in @a As corresponds to a block in @a S. The
%   function automatically detects whether to create sparse or dense
%   output based on input matrix types. When @a Ms and @a Ns are not
%   provided, dimensions are inferred from the first nonempty block in
%   each row and column. Storage="sparse" or "dense" explicitly chooses the
%   global representation while retaining shape/type and storage-budget checks.
%   Sparse MaxBytes includes the final CSC payload, global COO buffers,
%   largest simultaneous block find/index/offset buffers, and axis arrays.
%   If that bound exceeds MaxBytes, all-sparse inputs may use row concatenation
%   after checking retained row CSCs plus the final CSC and temporary zeros.
%   Payloads use the actual floating class and complex storage. Inputs,
%   array headers and undocumented native allocator workspace are excluded;
%   this conservative preflight is not a guarantee of process peak memory.

arguments
    As cell
    Ms = []
    Ns = []
    options.MaxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 2^30
    options.Storage (1,1) string {mustBeMember(options.Storage,["auto","sparse","dense"])} = "auto"
end
validateattributes(As,{'cell'},{'2d'});
[nBlockRows, nBlockCols] = size(As);
if nargin < 2,Ms=[];end
if nargin < 3,Ns=[];end
if xor(isempty(Ms),isempty(Ns))
    error('mdemat:linalg:BlockSizes','Supply both row and column sizes, or neither.');
end

if nargin < 2 || isempty(Ms) || isempty(Ns)
    Ms = zeros(nBlockRows, 1);
    Ns = zeros(nBlockCols, 1);
    
    for iRow = 1:nBlockRows
        found = false;
        for jCol = 1:nBlockCols
            if ~isempty(As{iRow, jCol})
                Ms(iRow) = size(As{iRow, jCol}, 1);
                found = true;
                break;
            end
        end
        
        assert(all(found, 'all'), 'mdemat:common:linalg:block:EmptyBlockRow', ...
            ['Block row %d has no nonempty blocks.' ...
            ' Provide Ms explicitly.'], iRow);
    end
    
    for jCol = 1:nBlockCols
        found = false;
        for iRow = 1:nBlockRows
            if ~isempty(As{iRow, jCol})
                Ns(jCol) = size(As{iRow, jCol}, 2);
                found = true;
                break;
            end
        end
        
        assert(all(found, 'all'), 'mdemat:common:linalg:block:EmptyBlockColumn', ...
            ['Block column %d has no nonempty blocks.' ...
            ' Provide Ns explicitly.'], jCol);
    end
else
    assert(all(numel(Ms) == nBlockRows, 'all'), ...
        'mdemat:common:linalg:block:InvalidRowSizes', ...
        'Length of Ms must equal the number of block rows (%d).', ...
        nBlockRows);
    
    assert(all(numel(Ns) == nBlockCols, 'all'), ...
        'mdemat:common:linalg:block:InvalidColumnSizes', ...
        'Length of Ns must equal the number of block columns (%d).', ...
        nBlockCols);
    
    validateattributes(Ms,{'numeric'},{'real','finite','vector','integer','nonnegative'});
    validateattributes(Ns,{'numeric'},{'real','finite','vector','integer','nonnegative'});
    Ms = double(Ms(:));
    Ns = double(Ns(:));
end

for iRow = 1:nBlockRows
    for jCol = 1:nBlockCols
        if ~isempty(As{iRow, jCol})
            [rowCount, colCount] = size(As{iRow, jCol});
            
            assert(all(rowCount == Ms(iRow), 'all'), ...
                'mdemat:common:linalg:block:RowSizeMismatch', ...
                'Block (%d,%d) has %d rows; expected %d.', ...
                iRow, jCol, rowCount, Ms(iRow));
            
            assert(all(colCount == Ns(jCol), 'all'), ...
                'mdemat:common:linalg:block:ColumnSizeMismatch', ...
                'Block (%d,%d) has %d columns; expected %d.', ...
                iRow, jCol, colCount, Ns(jCol));
        end
    end
end

if ~all(cellfun(@(a) isnumeric(a) && ismatrix(a),As),'all')
    error('mdemat:linalg:Blocks','All blocks must be numeric matrices.');
end
classes=unique(cellfun(@class,As(~cellfun(@isempty,As)),'UniformOutput',false));
if numel(classes)>1,error('mdemat:linalg:BlockType','Nonempty block types must agree; convert mixed inputs explicitly.');end
prototype=0;nonempty=find(~cellfun(@isempty,As),1);
if ~isempty(nonempty),prototype=full(As{nonempty}(1));end
totalRows = sum(Ms);
totalCols = sum(Ns);
if totalRows>flintmax || totalCols>flintmax
    error('mdemat:linalg:BlockCapacity','Block axes exceed exact index capacity.');
end
rowOffsets = [0; cumsum(Ms)];
colOffsets = [0; cumsum(Ns)];

useSparse = options.Storage == "sparse";
if options.Storage == "auto"
    useSparse = true;
    for iRow = 1:nBlockRows
        for jCol = 1:nBlockCols
            if ~isempty(As{iRow, jCol}) && ~issparse(As{iRow, jCol})
                useSparse = false;
                break;
            end
        end
        if ~useSparse
            break;
        end
    end
end

if useSparse
    if ~isa(prototype,'double') && ~isa(prototype,'single')
        error('mdemat:linalg:BlockType','Sparse block storage requires single or double values.');
    end
    totalNnz = 0;
    largestBlockNnz = 0;
    complexValues = false;
    for iRow = 1:nBlockRows
        for jCol = 1:nBlockCols
            if ~isempty(As{iRow, jCol})
                blockNnz = nnz(As{iRow, jCol});
                totalNnz = totalNnz + blockNnz;
                largestBlockNnz = max(largestBlockNnz,blockNnz);
                complexValues = complexValues || ~isreal(As{iRow, jCol});
            end
        end
    end

    componentBytes = 8;
    if isa(prototype,'single'),componentBytes = 4;end
    valueBytes = componentBytes*(1+double(complexValues));
    % CSC values/row indices/pointers coexist with the global COO buffers.
    % A block find returns two double indices and its values; indexRange
    % and one shifted-index expression can coexist with those three arrays.
    % Sizes and cumulative offsets are included even when sizes were supplied.
    axisBytes = 8*(2*(nBlockRows+nBlockCols)+2);
    outputBytes = (8+valueBytes)*max(1,totalNnz)+8*(totalCols+1);
    cooBytes = outputBytes+(16+valueBytes)*totalNnz+ ...
        (32+valueBytes)*largestBlockNnz+axisBytes;
    if cooBytes>options.MaxBytes
        if all(cellfun(@(value) isempty(value) || issparse(value),As),'all')
            S = concatenateSparseBlocks(As,Ms,Ns,prototype,options.MaxBytes,totalNnz,cooBytes,axisBytes);
            return;
        end
        error('mdemat:linalg:BlockCapacity', ...
            'Sparse COO estimate %g bytes exceeds budget %g (size %g-by-%g, nnz %g); row-CSC fallback requires all nonempty blocks sparse.', ...
            cooBytes,options.MaxBytes,totalRows,totalCols,totalNnz);
    end
    rowIndices = zeros(totalNnz, 1);
    colIndices = zeros(totalNnz, 1);
    if complexValues,prototype = complex(prototype);end
    values = zeros(totalNnz, 1, 'like',prototype);
    nnzPos = 1;

    for iRow = 1:nBlockRows
        for jCol = 1:nBlockCols
            if ~isempty(As{iRow, jCol})
                block = As{iRow, jCol};
                [blockRows, blockCols, blockVals] = find(block);
                nValues = numel(blockVals);
                if nValues > 0
                    indexRange = nnzPos:(nnzPos + nValues - 1);
                    rowIndices(indexRange) = blockRows + rowOffsets(iRow);
                    colIndices(indexRange) = blockCols + colOffsets(jCol);
                    values(indexRange) = blockVals;
                    nnzPos = nnzPos + nValues;
                    % Release payloads before the next find/CSC construction.
                    % Zero-entry find results have no payload to release.
                    blockRows = []; blockCols = [];
                    blockVals = []; indexRange = [];
                end
            end
        end
    end

    S = sparse(rowIndices, colIndices, values, totalRows, totalCols);
else
    if 16*totalRows*totalCols>options.MaxBytes
        error('mdemat:linalg:BlockCapacity','Dense construction exceeds its declared storage budget.');
    end
    % The output strategy is dense even when the first nonempty block is sparse.
    S = zeros(totalRows, totalCols, 'like',prototype);
    for iRow = 1:nBlockRows
        for jCol = 1:nBlockCols
            if ~isempty(As{iRow, jCol})
                block = As{iRow, jCol};
                if issparse(block)
                    block = full(block);
                end
                rowRange = (rowOffsets(iRow) + 1):rowOffsets(iRow + 1);
                colRange = (colOffsets(jCol) + 1):colOffsets(jCol + 1);
                S(rowRange, colRange) = block;
            end
        end
    end
end
end

function S = concatenateSparseBlocks(blocks,rowSizes,columnSizes,prototype,maxBytes,totalNnz,cooBytes,axisBytes)
% Retained row CSCs and the final CSC may coexist; include both payloads.
complexValues = any(cellfun(@(value) ~isempty(value) && ~isreal(value),blocks),'all');
componentBytes = 8;
if isa(prototype,'single'),componentBytes = 4;end
entryBytes = 8+componentBytes*(1+double(complexValues));
rowCapacity = zeros(numel(rowSizes),1);
zeroScratch = zeros(numel(rowSizes),1);
for row = 1:numel(rowSizes)
    for column = 1:numel(columnSizes)
        value = blocks{row,column};
        if isempty(value)
            rowCapacity(row) = rowCapacity(row)+1;
            zeroScratch(row) = zeroScratch(row)+entryBytes+8*(columnSizes(column)+1);
        else
            rowCapacity(row) = rowCapacity(row)+max(1,nzmax(value));
        end
    end
end
rowBytes = entryBytes*max(1,rowCapacity)+8*(sum(columnSizes)+1);
maxZeroScratch = 0;
if ~isempty(zeroScratch),maxZeroScratch = max(zeroScratch);end
% The concatenated output cannot require more reserved entries than all
% retained row capacities. Empty CSCs still reserve at least one entry.
outputCapacity = max(1,sum(max(1,rowCapacity)));
outputBytes = entryBytes*outputCapacity+8*(sum(columnSizes)+1);
% Three numeric estimate vectors, row cell pointers and one pieces slice.
bookkeepingBytes = 3*8*numel(rowSizes)+8*(numel(rowSizes)+numel(columnSizes));
scratchBytes = sum(rowBytes)+outputBytes+maxZeroScratch+axisBytes+bookkeepingBytes;
if scratchBytes>maxBytes
    error('mdemat:linalg:BlockCapacity', ...
        'Sparse row-CSC estimate %g bytes exceeds budget %g (COO estimate %g, size %g-by-%g, nnz %g).', ...
        scratchBytes,maxBytes,cooBytes, ...
        sum(rowSizes),sum(columnSizes),totalNnz);
end
% Match sparse(COO)'s normalization of an explicit zero imaginary part.
% Scan one stored-value vector at a time before retaining any row CSCs;
% its values plus imaginary components fit within the row-CSC estimate.
hasImaginaryValues = false;
if complexValues
    for index = 1:numel(blocks)
        if isempty(blocks{index}) || isreal(blocks{index}),continue;end
        storedValues = nonzeros(blocks{index});
        imaginaryValues = imag(storedValues);
        hasImaginaryValues = any(imaginaryValues);
        clear storedValues imaginaryValues
        if hasImaginaryValues,break;end
    end
end
rows = cell(numel(rowSizes),1);
for row = 1:numel(rowSizes)
    pieces = blocks(row,:);
    for column = 1:numel(columnSizes)
        if isempty(pieces{column})
            pieces{column} = sparse([],[],zeros(0,1,'like',prototype), ...
                rowSizes(row),columnSizes(column));
        end
    end
    if isempty(pieces)
        rows{row} = sparse([],[],zeros(0,1,'like',prototype),rowSizes(row),0);
    else
        rows{row} = horzcat(pieces{:});
    end
    clear pieces
end
if isempty(rows)
    S = sparse([],[],zeros(0,1,'like',prototype),0,sum(columnSizes));
else
    S = vertcat(rows{:});
end
clear rows
if complexValues && ~hasImaginaryValues
    S = real(S);
end
end
