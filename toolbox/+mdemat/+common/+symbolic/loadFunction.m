function [symbolic,compiled,report]=loadFunction(prototype,fileName,options)
%LOADFUNCTION Validate a complete trusted author candidate, then recompile it.
%   Metadata versions 1/2 remain readable. Their saved handles only declare
%   derivative capacity; no saved handle is called or treated as live truth.
arguments
    prototype (1,1) mdemat.data.function.SymbolicFunction
    fileName {mustBeTextScalar}
    options.maxHandles (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}=100000
end
fileName=char(fileName); [~,~,extension]=fileparts(fileName);
if isempty(extension), fileName=[fileName,'.mat'];
elseif ~strcmpi(extension,'.mat'), error('mdemat:symbolic:Extension','Symbolic authoring metadata uses .mat files.'); end
if ~isfile(fileName), error('mdemat:common:symbolic:SymbolicFunction:FileNotFound','File not found: %s.',fileName); end
input=load(fileName,'metadata');
if ~isfield(input,'metadata') || ~isstruct(input.metadata) || ~isscalar(input.metadata) || ...
        ~all(isfield(input.metadata,{'variables','expressions','nDims','nCodims'}))
    error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Invalid symbolic metadata.');
end
metadata=input.metadata;
version=1; if isfield(metadata,'schemaVersion'), version=metadata.schemaVersion; end
if ~isnumeric(version) || ~isscalar(version) || ~ismember(version,[1,2,3])
    error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Unsupported author metadata version.');
end
candidate=mdemat.data.function.SymbolicFunction(metadata.variables);
candidate.Expressions=metadata.expressions;
if ~isnumeric(metadata.nDims) || ~isscalar(metadata.nDims) || ...
        ~isnumeric(metadata.nCodims) || ~isscalar(metadata.nCodims) || ...
        metadata.nDims~=candidate.NDims || metadata.nCodims~=candidate.NCodims
    error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Inconsistent symbolic dimensions.');
end
if ~strcmp(class(prototype),'mdemat.data.function.SymbolicFunction')
    if ~isequal(prototype.Variables,candidate.Variables) || ~isequal(prototype.Expressions,candidate.Expressions) || ...
            isfield(metadata,'ownerClass') && ~strcmp(metadata.ownerClass,class(prototype))
        error('mdemat:symbolic:StructuralIdentity','Saved definition must match this exact fixed-basis prototype.');
    end
    candidate=prototype;
elseif version==3 && isfield(metadata,'ownerClass') && ~strcmp(metadata.ownerClass,class(prototype))
    error('mdemat:symbolic:StructuralIdentity','Use a matching fixed-basis prototype for this author file.');
end
compiled=[]; report=struct('Status','definition-only','HandleCount',0,'MaxHandles',options.maxHandles,'DerivativeOrders',[]);
if version==3
    if ~all(isfield(metadata,{'compileSettings','definitionIdentity'})) || ~isequal(candidate.DefinitionIdentity,metadata.definitionIdentity)
        error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Definition identity does not match the saved author metadata.');
    end
    if ~isequal(sort(fieldnames(metadata)),sort({'schemaVersion';'ownerClass';'nDims';'nCodims';'variables';'expressions';'compileSettings';'definitionIdentity'}))
        error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Unexpected author metadata fields.');
    end
    settings=metadata.compileSettings;
    if ~isempty(settings)
        if ~isstruct(settings) || ~isscalar(settings) || ~isequal(sort(fieldnames(settings)),{'maxDerivativeOrder';'maxHandles'})
            error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Invalid compilation settings.');
        end
        if ~isnumeric(settings.maxHandles) || ~isreal(settings.maxHandles) || ~isscalar(settings.maxHandles) || ...
                ~isfinite(settings.maxHandles) || settings.maxHandles<1 || settings.maxHandles~=fix(settings.maxHandles)
            error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Invalid saved compilation budget.');
        end
        [compiled,report]=mdemat.common.symbolic.compileFunction(candidate,settings.maxDerivativeOrder, ...
            maxHandles=min(options.maxHandles,settings.maxHandles));
    end
elseif isfield(metadata,'handles') && ~isempty(metadata.handles)
    if ~iscell(metadata.handles) || size(metadata.handles,1)~=candidate.NCodims
        error('mdemat:common:symbolic:SymbolicFunction:InvalidFile','Invalid compiled-handle layout.');
    end
    [compiled,report]=mdemat.common.symbolic.compileFunction(candidate,size(metadata.handles,2)-1,maxHandles=options.maxHandles);
end
symbolic=candidate;
end
