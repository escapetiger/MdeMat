classdef TestRecordReferencePolicies < matlab.unittest.TestCase
    % Independent schema-1 fixtures for exact references and selective MAT loading.
    properties
        Folder
    end
    methods (TestMethodSetup)
        function temporaryOutput(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
        end
    end
    methods (Test)
        function exactNamesAndAliasesKeepTheirOrderAndChargeUniqueBytes(testCase)
            tree = cellTree({arrayNode('n01'),arrayNode('n1'),arrayNode('n01')});
            arrays = struct('n1',11,'n01',22);
            for extension = [".mat",".json"]
                file = fullfile(testCase.Folder,"aliases"+extension);
                writeFixture(file,tree,arrays);
                value = mdemat.utils.io.readRecord(file,limits=struct('MaxTotalBytes',16));
                testCase.verifyEqual(value,{22,11,22});
                testCase.verifyError(@()mdemat.utils.io.readRecord(file, ...
                    limits=struct('MaxTotalBytes',8)),'mdemat:io:ResourceLimit');
            end
        end

        function repeatedReferencesRetainEveryLeafValidation(testCase)
            malformed = struct('kind','char','variable','n1');
            tree = cellTree({arrayNode('n1'),malformed});
            file = fullfile(testCase.Folder,'repeat-type.mat');
            writeFixture(file,tree,struct('n1',42));
            testCase.verifyError(@()mdemat.utils.io.readRecord(file),'mdemat:io:InvalidRecord');
            malformed = arrayNode('n1');
            malformed.extra = 1;
            writeFixture(file,cellTree({arrayNode('n1'),malformed}),struct('n1',42));
            testCase.verifyError(@()mdemat.utils.io.readRecord(file),'mdemat:io:InvalidRecord');
            writeFixture(file,cellTree({arrayNode('n1'),arrayNode('n01')}),struct('n1',42));
            testCase.verifyError(@()mdemat.utils.io.readRecord(file),'mdemat:io:InvalidRecord');
        end

        function unusedPrimitiveStaysOutsideReferencedByteBudget(testCase)
            file = fullfile(testCase.Folder,'unused.mat');
            arrays = struct('n1',7,'n900000',zeros(1,10000));
            writeFixture(file,arrayNode('n1'),arrays);
            testCase.verifyEqual(mdemat.utils.io.readRecord(file, ...
                limits=struct('MaxTotalBytes',8)),7);
            % Unused descriptors still receive the header per-array checks.
            testCase.verifyError(@()mdemat.utils.io.readRecord(file, ...
                limits=struct('MaxArrayBytes',1024)),'mdemat:io:ResourceLimit');
        end

        function unusedOpaquePayloadIsRejectedBeforeAnyReconstruction(testCase)
            file = fullfile(testCase.Folder,'opaque-unused.mat');
            writeFixture(file,arrayNode('n1'),struct('n1',7,'n2',@sin));
            testCase.verifyError(@()mdemat.utils.io.readRecord(file),'mdemat:io:InvalidRecord');
        end

        function manifestOnlyStringsNeedNoPrimitivePayload(testCase)
            tree = struct('kind','string','shape',[1,2], ...
                'text',{{'alpha',''}},'missing',[false,true]);
            for extension = [".mat",".json"]
                file = fullfile(testCase.Folder,"inline"+extension);
                writeFixture(file,tree,struct());
                testCase.verifyEqual(mdemat.utils.io.readRecord(file),["alpha",missing]);
            end
        end

        function manyDistinctIndependentPrimitiveNamesRoundTrip(testCase)
            count = 256;
            arrays = struct();
            nodes = cell(1,count);
            expected = cell(1,count);
            for index = 1:count
                name = sprintf('n%04d',count-index+1);
                arrays.(name) = int32(index);
                nodes{index} = arrayNode(name);
                expected{index} = int32(index);
            end
            file = fullfile(testCase.Folder,'many-independent.mat');
            writeFixture(file,cellTree(nodes),arrays);
            testCase.verifyEqual(mdemat.utils.io.readRecord(file),expected);
        end
    end
end

function node = arrayNode(name)
node = struct('kind','array','variable',name);
end

function tree = cellTree(items)
tree = struct('kind','cell','shape',[1,numel(items)],'items',{items});
end

function writeFixture(file,tree,arrays)
% No production writer: fixtures make the schema-1 reference grammar explicit.
envelope = struct('format','mdemat.numericRecord','schemaVersion',1,'tree',tree);
[~,~,extension] = fileparts(file);
if strcmp(extension,'.mat')
    arrays.manifest = unicode2native(jsonencode(envelope),'UTF-8');
    save(file,'-struct','arrays','-v7');
else
    descriptions = struct();
    names = fieldnames(arrays);
    for index = 1:numel(names)
        value = arrays.(names{index});
        descriptions.(names{index}) = struct('type',class(value),'shape',size(value), ...
            'sparse',false,'complex',false, ...
            'real',matlab.net.base64encode(typecast(value(:),'uint8')));
    end
    envelope.arrays = descriptions;
    stream = fopen(file,'w','n','UTF-8');
    if stream < 0,error('mdemat:test:FixtureWrite','Cannot write independent fixture.');end
    guard = onCleanup(@()fclose(stream));
    fwrite(stream,unicode2native(jsonencode(envelope),'UTF-8'),'uint8');
end
end
