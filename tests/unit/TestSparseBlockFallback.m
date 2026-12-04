classdef TestSparseBlockFallback < matlab.unittest.TestCase
    % Independent block values and assembly payloads; no peak-memory claim.
    methods (Test)
        function realDoubleFallbackMeetsTheExactCscBoundary(test)
            blocks = diagonalBlocks('double');
            expected = denseOracle(blocks,[200;200],[200;200]);
            % Two row CSCs:2*(16*599+8*401)=25584; final CSC:22376.
            % Sizes/offsets80 and numeric/cell bookkeeping80 give48120.
            % The COO path requires22376+24*1198+40*399+80=67168.
            value = mdemat.common.linalg.block(blocks,MaxBytes=48120);
            test.verifyTrue(issparse(value));
            test.verifyEqual(full(value),expected);
            test.verifyEqual(nnz(value),1198);
            failure = capturedFailure(@()mdemat.common.linalg.block(blocks,MaxBytes=48119));
            test.verifyEqual(failure.identifier,'mdemat:linalg:BlockCapacity');
            for token = ["48120","48119","67168","400","1198"]
                test.verifyTrue(contains(string(failure.message),token),char(token));
            end
        end

        function floatingComplexAndSinglePayloadsUseTheirOwnCscBoundaries(test)
            % row CSCs + final CSC +160 bytes axes/bookkeeping. Real single
            % entries cost12 bytes, complex single16, complex double24.
            specifications = {'single',false,38536; 'single',true,48120; 'double',true,67288};
            for index = 1:size(specifications,1)
                type = specifications{index,1};
                blocks = diagonalBlocks(type);
                if specifications{index,2}
                    blocks = cellfun(@(value)(1+1i)*value,blocks,'UniformOutput',false);
                end
                budget = specifications{index,3};
                value = mdemat.common.linalg.block(blocks,MaxBytes=budget);
                test.verifyClass(value,type);
                test.verifyTrue(issparse(value));
                test.verifyEqual(full(value),denseOracle(blocks,[200;200],[200;200]));
                test.verifyEqual(isreal(value),~specifications{index,2});
                test.verifyError(@()mdemat.common.linalg.block(blocks,MaxBytes=budget-1), ...
                    'mdemat:linalg:BlockCapacity');
            end
        end

        function explicitZeroImaginaryStorageMatchesTheOrdinaryCooPath(test)
            for type = {'double','single'}
                blocks = diagonalBlocks(type{1});
                blocks = cellfun(@(value)complex(value,zeros(size(value),'like',value)), ...
                    blocks,'UniformOutput',false);
                % Native sparse may normalize an explicit all-zero imaginary
                % part. Compare its actual representation with the ordinary
                % accepted COO path, rather than inventing a new type policy.
                complexStorage = any(cellfun(@(value)~isreal(value),blocks),'all');
                if strcmp(type{1},'single'),bytes = 12+4*complexStorage;
                else,bytes = 16+8*complexStorage;end
                budget = 2*(bytes*599+8*401)+bytes*1198+8*401+160;
                control = mdemat.common.linalg.block(blocks);
                value = mdemat.common.linalg.block(blocks,MaxBytes=budget);
                test.verifyClass(value,type{1});
                test.verifyTrue(issparse(value));
                expected = denseOracle(blocks,[200;200],[200;200]);
                if isreal(control),expected=real(expected);end
                test.verifyEqual(full(value),expected);
                test.verifyEqual(value,control);
                test.verifyEqual(isreal(value),isreal(control));
            end
        end

        function implicitHolesAndZeroAxesUseExplicitBlockDimensions(test)
            diagonal = speye(200);
            blocks = {diagonal,[],2*diagonal; [],[],[]; 3*diagonal,[],4*diagonal};
            rows = [200;0;200]; columns = [200;0;200];
            % Rows9624+3256+9624; output16*805+8*401=16088;
            % temporary zeros3272; axes112; numeric/cell bookkeeping120.
            value = mdemat.common.linalg.block(blocks,rows,columns,MaxBytes=42096);
            test.verifyTrue(issparse(value));
            test.verifyEqual(size(value),[400,400]);
            test.verifyEqual(full(value),[eye(200),2*eye(200);3*eye(200),4*eye(200)]);
            test.verifyError(@()mdemat.common.linalg.block(blocks,rows,columns,MaxBytes=42095), ...
                'mdemat:linalg:BlockCapacity');
            empty = mdemat.common.linalg.block(cell(2,2),[3;0],[0;4]);
            test.verifyTrue(issparse(empty));test.verifyEqual(size(empty),[3,4]);
            test.verifyEqual(nnz(empty),0);
            test.verifyError(@()mdemat.common.linalg.block(cell(2,2),[3;0],[0;4],MaxBytes=1), ...
                'mdemat:linalg:BlockCapacity');
            empty = mdemat.common.linalg.block(cell(0,0));
            test.verifyTrue(issparse(empty));test.verifyEqual(size(empty),[0,0]);
        end

        function reservedInputCapacityIsIncludedBeforeCreatingRows(test)
            blocks = reservedBlocks();
            test.assertGreaterThan(nzmax(blocks{1,1}),nnz(blocks{1,1}));
            % Fully populated2x2 block grid: no new zero placeholders.
            % Row and output CSCs each carry the reserved input capacities,
            % with two row pointer arrays, one output pointer array and160
            % bytes for axes and numeric/cell bookkeeping.
            budget = 2*16*sum(cellfun(@nzmax,blocks),'all')+3*8*401+160;
            test.assertLessThan(budget,67168);
            value = mdemat.common.linalg.block(blocks,MaxBytes=budget);
            test.verifyTrue(issparse(value));
            test.verifyEqual(full(value),denseOracle(blocks,[200;200],[200;200]));
            test.verifyError(@()mdemat.common.linalg.block(blocks,MaxBytes=budget-1), ...
                'mdemat:linalg:BlockCapacity');
        end

        function mixedSparseSelectionIncludesOutputAndBlockScratch(test)
            blocks = {speye(4),ones(4,1);ones(1,4),2};
            % Output256 + global triplets312 + largest block scratch160
            % + sizes/offsets80. The former global-only bound was464.
            test.verifyError(@()mdemat.common.linalg.block(blocks,Storage="sparse",MaxBytes=807), ...
                'mdemat:linalg:BlockCapacity');
            value = mdemat.common.linalg.block(blocks,Storage="sparse",MaxBytes=808);
            test.verifyTrue(issparse(value));
            test.verifyEqual(full(value),[eye(4),ones(4,1);ones(1,4),2]);
            test.verifyFalse(issparse(mdemat.common.linalg.block(blocks)));
        end

        function largeDenseBlockCountsFindAndIndexScratchByPayloadClass(test)
            % One dense block prevents the lower-workspace all-sparse path.
            % Its8192 entries keep the global triplets, block find buffers,
            % indexRange and shifted indices relevant to the declared bound.
            for type = {'double','single'}
                for makeComplex = [false,true]
                    source = cast(reshape(1:8192,128,64),type{1});
                    if makeComplex,source = complex(source,-source);end
                    componentBytes = 8;
                    if strcmp(type{1},'single'),componentBytes = 4;end
                    valueBytes = componentBytes*(1+makeComplex);
                    % Independent storage oracle: output CSC, global COO,
                    % find/range/offset scratch, two size and offset axes.
                    outputBytes = (8+valueBytes)*8192+8*65;
                    tripletBytes = (16+valueBytes)*8192;
                    blockScratchBytes = (32+valueBytes)*8192;
                    budget = outputBytes+tripletBytes+blockScratchBytes+48;
                    test.verifyError(@()mdemat.common.linalg.block({source}, ...
                        Storage="sparse",MaxBytes=budget-1),'mdemat:linalg:BlockCapacity');
                    value = mdemat.common.linalg.block({source},Storage="sparse",MaxBytes=budget);
                    test.verifyTrue(issparse(value));
                    test.verifyClass(value,type{1});
                    test.verifyEqual(full(value),source);
                end
            end
        end

        function unsupportedTypesAndShapesStillFailBeforeAssembly(test)
            test.verifyError(@()mdemat.common.linalg.block({sparse(true(2))},MaxBytes=1), ...
                'mdemat:linalg:Blocks');
            test.verifyError(@()mdemat.common.linalg.block({speye(2),single(speye(2))},MaxBytes=1), ...
                'mdemat:linalg:BlockType');
            test.verifyError(@()mdemat.common.linalg.block({speye(2)},3,2,MaxBytes=1), ...
                'mdemat:common:linalg:block:RowSizeMismatch');
        end
    end
end

function blocks = diagonalBlocks(type)
blocks = {spdiags([ones(200,1),2*ones(200,1)],[0,1],200,200),speye(200); ...
    3*speye(200),spdiags([4*ones(200,1),ones(200,1)],[-1,0],200,200)};
if strcmp(type,'single'),blocks=cellfun(@single,blocks,'UniformOutput',false);end
end

function blocks = reservedBlocks()
blocks = cell(2,2);
for row=1:2
    for column=1:2
        if row==column,capacity=420;else,capacity=220;end
        value=spalloc(200,200,capacity);
        value(1:201:40000)=1;
        if row==1 && column==1
            value(201:201:39999)=2;
        elseif row==2 && column==2
            value(2:201:39998)=4;
        else
            value(1:201:40000)=row+column;
        end
        blocks{row,column}=value;
    end
end
end

function expected = denseOracle(blocks,rowSizes,columnSizes)
% Direct index placement is independent of native sparse concatenation.
first=find(~cellfun(@isempty,blocks),1);
expected=zeros(sum(rowSizes),sum(columnSizes),'like',full(blocks{first}(1)));
rowOffset=0;
for row=1:numel(rowSizes)
    columnOffset=0;
    for column=1:numel(columnSizes)
        if ~isempty(blocks{row,column})
            expected(rowOffset+(1:rowSizes(row)),columnOffset+(1:columnSizes(column)))=full(blocks{row,column});
        end
        columnOffset=columnOffset+columnSizes(column);
    end
    rowOffset=rowOffset+rowSizes(row);
end
end

function failure = capturedFailure(callback)
failure=MException('probe:ExpectedFailure','The expected budget error was not thrown.');
try
    callback();
catch exception
    failure=exception;
end
end
