function mergePlasmaResults(inputDir, outputDir, groupBy, options)
% MERGEPLASMARESULTS Merge verified table exports by a declared study parameter.
%   Explicit input/output directories are required. Current *_manifest.json
%   exports carry exact values and scientific identity; raw historical CSV
%   names remain an import compatibility path when no manifests are present.
%
%   mergePlasmaResults(inputDir, outputDir, groupBy) scans @a inputDir for CSV
%   files matching the pattern LDI_FDGHS2_<metric>_epsilon<eps>_tau0<tau>.csv,
%   groups them by the specified parameter @a groupBy, and writes merged
%   tables to @a outputDir.
%
%   The merged tables vertically concatenate all data from files sharing the
%   same grouping parameter value, with additional columns for varying parameters.
%   Files within tau0 groups use descending epsilon; epsilon groups use
%   ascending tau0; metric groups use ascending [epsilon,tau0]. Source row
%   order and parameter spelling in output names are retained. Decimal and
%   scientific numeric parameter names are accepted. Existing merged files
%   are refused unless overwrite=true is explicitly supplied.
%
% See also:
%   readtable, writetable

    arguments
        inputDir (1,1) string
        outputDir (1,1) string
        groupBy (1,1) string {mustBeMember(groupBy, ["tau0", "epsilon", "metric"])} = "tau0"
        options.overwrite (1,1) logical
        options.configFile (1,1) string
    end

    % Positional arguments keep their established call syntax. Their
    % presence, including an explicitly supplied default group, is retained.
    options.inputDir=inputDir;options.outputDir=outputDir;
    if nargin>=3,options.groupBy=groupBy;end
    [options,~]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
    inputDir=options.inputDir;outputDir=options.outputDir;groupBy=options.groupBy;

    manifests = dir(fullfile(inputDir, '*_manifest.json'));
    if ~isempty(manifests)
        mergeManifests(inputDir,outputDir,groupBy,manifests,options.overwrite);
        return;
    end

    csvFiles = dir(fullfile(inputDir, '*.csv'));
    if isempty(csvFiles)
        warning('No CSV files found in %s', inputDir);
        return;
    end

    fileInfos = parseFileNames({csvFiles.name}');
    if isempty(fileInfos)
        warning('mdemat:examples:NoMergeResults','No matching study results in %s.',inputDir);
        return;
    end
    if ~isfolder(outputDir), mkdir(outputDir); end

    switch groupBy
        case "tau0"
            mergeByTau0(fileInfos, inputDir, outputDir, options.overwrite);
        case "epsilon"
            mergeByEpsilon(fileInfos, inputDir, outputDir, options.overwrite);
        case "metric"
            mergeByMetric(fileInfos, inputDir, outputDir, options.overwrite);
    end

    fprintf('Merged results written to: %s\n', outputDir);
end

function fileInfos = parseFileNames(fileNames)
% PARSEFILENAMES Parse parameter values from file names.

    nFiles = numel(fileNames);
    fileInfos = struct('fileName', cell(nFiles, 1), ...
                       'metric', cell(nFiles, 1), ...
                       'epsilon', cell(nFiles, 1), ...
                       'tau0', cell(nFiles, 1), ...
                       'epsilonStr', cell(nFiles, 1), ...
                       'tau0Str', cell(nFiles, 1));

    number = '[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?';
    pattern = ['^LDI_FDGHS2_(\w+)_epsilon(', number, ')_tau0(', number, ')\.csv$'];

    for i = 1:nFiles
        tokens = regexp(fileNames{i}, pattern, 'tokens', 'once');
        if ~isempty(tokens)
            fileInfos(i).fileName = fileNames{i};
            fileInfos(i).metric = tokens{1};
            fileInfos(i).epsilonStr = tokens{2};
            fileInfos(i).tau0Str = tokens{3};
            fileInfos(i).epsilon = str2double(tokens{2});
            fileInfos(i).tau0 = str2double(tokens{3});
        end
    end

    validIdx = ~cellfun(@isempty, {fileInfos.fileName});
    fileInfos = fileInfos(validIdx);
end

function mergeByTau0(fileInfos, inputDir, outputDir, overwrite)
% MERGEBYTAU0 Merge files with the same tau0 value vertically.

    uniqueTau0 = unique([fileInfos.tau0]);
    uniqueMetrics = unique({fileInfos.metric});

    for iTau = 1:numel(uniqueTau0)
        tau0Val = uniqueTau0(iTau);
        tau0Str = fileInfos(find([fileInfos.tau0] == tau0Val, 1)).tau0Str;

        for iMetric = 1:numel(uniqueMetrics)
            metricName = uniqueMetrics{iMetric};

            idx = ([fileInfos.tau0] == tau0Val) & ...
                  strcmp({fileInfos.metric}, metricName);
            subset = fileInfos(idx);

            if isempty(subset)
                continue;
            end

            [~, sortIdx] = sort([subset.epsilon], 'descend');
            subset = subset(sortIdx);

            allTables = cell(numel(subset), 1);
            for iFile = 1:numel(subset)
                filePath = fullfile(inputDir, subset(iFile).fileName);
                data = readtable(filePath);
                nRows = height(data);
                data.epsilon = repmat(subset(iFile).epsilon, nRows, 1);
                data = movevars(data, 'epsilon', 'Before', 1);
                allTables{iFile} = data;
            end

            mergedTable = vertcat(allTables{:});

            outFileName = sprintf('LDI_FDGHS2_%s_tau0%s_merged.csv', ...
                                  metricName, tau0Str);
            writeMergedTable(mergedTable, fullfile(outputDir, outFileName), overwrite);
            fprintf('  Created: %s\n', outFileName);
        end
    end
end

function mergeByEpsilon(fileInfos, inputDir, outputDir, overwrite)
% MERGEBYEPSILON Merge files with the same epsilon value vertically.

    uniqueEps = unique([fileInfos.epsilon]);
    uniqueMetrics = unique({fileInfos.metric});

    for iEps = 1:numel(uniqueEps)
        epsVal = uniqueEps(iEps);
        epsStr = fileInfos(find([fileInfos.epsilon] == epsVal, 1)).epsilonStr;

        for iMetric = 1:numel(uniqueMetrics)
            metricName = uniqueMetrics{iMetric};

            idx = ([fileInfos.epsilon] == epsVal) & ...
                  strcmp({fileInfos.metric}, metricName);
            subset = fileInfos(idx);

            if isempty(subset)
                continue;
            end

            [~, sortIdx] = sort([subset.tau0]);
            subset = subset(sortIdx);

            allTables = cell(numel(subset), 1);
            for iFile = 1:numel(subset)
                filePath = fullfile(inputDir, subset(iFile).fileName);
                data = readtable(filePath);
                nRows = height(data);
                data.tau0 = repmat(subset(iFile).tau0, nRows, 1);
                data = movevars(data, 'tau0', 'Before', 1);
                allTables{iFile} = data;
            end

            mergedTable = vertcat(allTables{:});

            outFileName = sprintf('LDI_FDGHS2_%s_epsilon%s_merged.csv', ...
                                  metricName, epsStr);
            writeMergedTable(mergedTable, fullfile(outputDir, outFileName), overwrite);
            fprintf('  Created: %s\n', outFileName);
        end
    end
end

function mergeByMetric(fileInfos, inputDir, outputDir, overwrite)
% MERGEBYMETRIC Merge files with the same metric type vertically.

    uniqueMetrics = unique({fileInfos.metric});

    for iMetric = 1:numel(uniqueMetrics)
        metricName = uniqueMetrics{iMetric};

        idx = strcmp({fileInfos.metric}, metricName);
        subset = fileInfos(idx);

        if isempty(subset)
            continue;
        end

        [~, sortIdx] = sortrows([[subset.epsilon]', [subset.tau0]']);
        subset = subset(sortIdx);

        allTables = cell(numel(subset), 1);
        for iFile = 1:numel(subset)
            filePath = fullfile(inputDir, subset(iFile).fileName);
            data = readtable(filePath);
            nRows = height(data);
            data.epsilon = repmat(subset(iFile).epsilon, nRows, 1);
            data.tau0 = repmat(subset(iFile).tau0, nRows, 1);
            data = movevars(data, {'epsilon', 'tau0'}, 'Before', 1);
            allTables{iFile} = data;
        end

        mergedTable = vertcat(allTables{:});

        outFileName = sprintf('LDI_FDGHS2_%s_all_merged.csv', metricName);
        writeMergedTable(mergedTable, fullfile(outputDir, outFileName), overwrite);
        fprintf('  Created: %s\n', outFileName);
    end
end

function writeMergedTable(data, file, overwrite)
    assert(overwrite || ~isfile(file), 'mdemat:examples:FileExists', ...
        'Merged output already exists: %s. Set overwrite=true to replace it.', file);
    writetable(data, file);
end

function mergeManifests(inputDir,outputDir,groupBy,manifests,overwrite)
    entries=struct('Metric',{},'Epsilon',{},'Tau0',{},'Table',{},'Source',{});
    for file=1:numel(manifests)
        source=fullfile(inputDir,manifests(file).name);
        [tables,manifest]=mdemat.utils.io.readTables(source);
        if istable(tables), tables=struct('Table',tables); end
        names=fieldnames(tables);
        for index=1:numel(names)
            name=names{index}; value=tables.(name);
            identity=manifest.Metadata;
            if isstruct(value.Properties.UserData) && isscalar(value.Properties.UserData)
                fields=fieldnames(value.Properties.UserData);
                for field=1:numel(fields)
                    identity.(fields{field})=value.Properties.UserData.(fields{field});
                end
            end
            if ~isfield(identity,'Epsilon') || ~isfield(identity,'Tau0'), continue; end
            epsilon=identity.Epsilon; tau0=identity.Tau0;
            assert(isnumeric(epsilon) && isscalar(epsilon) && isfinite(epsilon) && epsilon>0 && ...
                isnumeric(tau0) && isscalar(tau0) && ~isnan(tau0) && tau0>0, ...
                'mdemat:examples:MergeIdentity','Epsilon and Tau0 must be scalar positive study parameters.');
            entries(end+1)=struct('Metric',name,'Epsilon',epsilon,'Tau0',tau0, ...
                'Table',value,'Source',source); %#ok<AGROW>
        end
    end
    if isempty(entries)
        warning('mdemat:examples:NoMergeResults','No exports declare scalar Epsilon and Tau0; nothing was written.');
        return;
    end
    keys=cell(1,numel(entries));
    for index=1:numel(entries)
        switch groupBy
            case 'tau0', suffix=sprintf('tau0%.17g',entries(index).Tau0);
            case 'epsilon', suffix=sprintf('epsilon%.17g',entries(index).Epsilon);
            otherwise, suffix='all';
        end
        keys{index}=[entries(index).Metric,'_',suffix];
    end
    groups=unique(keys,'stable');
    outputs=cell(1,numel(groups)); prefixes=cell(1,numel(groups));
    for group=1:numel(groups)
        subset=entries(strcmp(keys,groups{group}));
        switch groupBy
            case 'tau0', [~,order]=sort([subset.Epsilon],'descend');
            case 'epsilon', [~,order]=sort([subset.Tau0]);
            otherwise, [~,order]=sortrows([[subset.Epsilon].',[subset.Tau0].']);
        end
        subset=subset(order); pieces=cell(1,numel(subset)); identities=cell(1,numel(subset));
        for index=1:numel(subset)
            value=subset(index).Table;
            assert(~any(ismember(value.Properties.VariableNames,{'epsilon','tau0','SourceManifest'})), ...
                'mdemat:examples:MergeColumns','Source table already contains merge parameter columns.');
            identities{index}=struct('File',subset(index).Source,'UserData',{value.Properties.UserData}, ...
                'Rows',height(value),'Epsilon',subset(index).Epsilon,'Tau0',subset(index).Tau0);
            value.Properties.UserData=[];
            value.Properties.RowNames={};
            parameters=table(repmat(subset(index).Epsilon,height(value),1), ...
                repmat(subset(index).Tau0,height(value),1), ...
                repmat(string(subset(index).Source),height(value),1), ...
                'VariableNames',{'epsilon','tau0','SourceManifest'});
            pieces{index}=[parameters,value];
        end
        value=vertcat(pieces{:});
        value.Properties.UserData=struct('Study','plasma/mergePlasmaResults','GroupBy',char(groupBy), ...
            'Metric',subset(1).Metric,'Sources',{identities}, ...
            'RowOrder','sorted source blocks; each source row order retained');
        outputs{group}=value;
        prefixes{group}=regexprep(['merged_',groups{group}],'[^A-Za-z0-9_-]','_');
        if ~overwrite
            assert(isempty(dir(fullfile(outputDir,[prefixes{group},'_*']))), ...
                'mdemat:examples:FileExists','Merged output exists; enable Overwrite explicitly.');
        end
    end
    for group=1:numel(groups)
        mdemat.utils.io.writeTables(outputDir,outputs{group},prefix=prefixes{group}, ...
            metadata=outputs{group}.Properties.UserData,overwrite=overwrite,createDirectory=true);
    end
end
