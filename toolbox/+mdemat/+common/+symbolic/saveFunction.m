function saveFunction(symbolic,fileName,options)
%SAVEFUNCTION Atomically save a trusted author definition and compile settings.
%   Live handles are never saved as truth. loadFunction recompiles definitions.
arguments
    symbolic (1,1) mdemat.data.function.SymbolicFunction
    fileName {mustBeTextScalar}
    options.compiled=[]
    options.overwrite (1,1) logical=false
    options.createDirectory (1,1) logical=false
end
compiled=options.compiled; settings=[];
if ~isempty(compiled)
    expected={'Schema';'SourceIdentity';'VariableNames';'ExpressionText';'DerivativeOrders';'Handles'};
    valid=isstruct(compiled) && isscalar(compiled) && isequal(sort(fieldnames(compiled)),sort(expected));
    if valid
        source=compiled.SourceIdentity; current=symbolic.DefinitionIdentity;
        valid=isstruct(source) && isscalar(source) && ...
            isequal(sort(fieldnames(source)),sort([fieldnames(current);{'DerivativeOrders';'MaxHandles'}]));
        if valid
            orders=compiled.DerivativeOrders; budget=source.MaxHandles;
            valid=isnumeric(orders) && isreal(orders) && isrow(orders) && ~isempty(orders) && ...
                all(isfinite(orders)) && all(orders==0:numel(orders)-1) && ...
                isnumeric(budget) && isreal(budget) && isscalar(budget) && isfinite(budget) && ...
                budget>=max(1,symbolic.NCodims)*numel(orders) && budget==fix(budget) && ...
                isequal(source.DerivativeOrders,orders);
            if valid
                settings=struct('maxDerivativeOrder',orders(end),'maxHandles',budget);
                source=rmfield(source,{'DerivativeOrders','MaxHandles'});
                valid=isequal(source,current) && isequal(compiled.VariableNames,current.VariableNames) && ...
                    isequal(compiled.ExpressionText,current.ExpressionText) && ...
                    iscell(compiled.Handles) && isequal(size(compiled.Handles),[symbolic.NCodims,numel(orders)]) && ...
                    isequal(compiled.Schema,'mdemat.symbolic.compiled.v1');
            end
        end
    end
    if ~valid, error('mdemat:symbolic:StaleCompilation','Compiled record does not belong to this current definition.'); end
end

fileName=metadataFile(fileName);
if ~java.io.File(fileName).isAbsolute(), fileName=fullfile(pwd,fileName); end
if isfile(fileName) && ~options.overwrite, error('mdemat:symbolic:FileExists','Refusing to overwrite %s.',fileName); end
directory=fileparts(fileName);
if ~isfolder(directory)
    if ~options.createDirectory, error('mdemat:symbolic:MissingDirectory','Create the output directory or opt in explicitly.'); end
    [ok,message]=mkdir(directory); if ~ok, error('mdemat:symbolic:Directory','%s',message); end
end
metadata=struct('schemaVersion',3,'ownerClass',class(symbolic),'nDims',symbolic.NDims, ...
    'nCodims',symbolic.NCodims,'variables',symbolic.Variables,'expressions',symbolic.Expressions, ...
    'compileSettings',settings,'definitionIdentity',symbolic.DefinitionIdentity);
staged=[tempname(directory),'.mat']; cleanup=onCleanup(@() removeFile(staged));
save(staged,'metadata');
if isfile(fileName) && ~options.overwrite, error('mdemat:symbolic:FileExists','Refusing to overwrite %s.',fileName); end
moveOptions=javaArray('java.nio.file.CopyOption',double(options.overwrite));
if options.overwrite, moveOptions(1)=javaMethod('valueOf','java.nio.file.StandardCopyOption','REPLACE_EXISTING'); end
javaMethod('move','java.nio.file.Files',java.io.File(staged).toPath(),java.io.File(fileName).toPath(),moveOptions);
end
function file=metadataFile(file)
file=char(file); [~,~,extension]=fileparts(file);
if isempty(extension), file=[file,'.mat'];
elseif ~strcmpi(extension,'.mat'), error('mdemat:symbolic:Extension','Symbolic authoring metadata uses .mat files.'); end
end
function removeFile(file)
if isfile(file), delete(file); end
end
