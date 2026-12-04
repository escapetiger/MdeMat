function report = buildNativeKernels()
%BUILDNATIVEKERNELS Build optional host MEX kernels without changing the path.
%   The portable MATLAB implementation remains available. A working selected
%   C compiler is required only for this explicit build operation. No compiler
%   installation, global setup, fast-math or parallel runtime is requested.
root=fileparts(fileparts(mfilename('fullpath')));
folder=fullfile(root,'toolbox','+mdemat','+common','+fdm','private');
source=fullfile(folder,'stencilApplyMex.c');
compiler=mex.getCompilerConfigurations('C','Selected');
if isempty(compiler)
    error('mdemat:build:NativeCompiler','Select a supported C compiler with mex -setup C before building native kernels.');
end
name=lower(string(compiler.Name));
flags={};
if any(contains(name,["mingw","gcc","clang"]))
    flags={'CFLAGS=$CFLAGS -fno-fast-math -ffp-contract=off'};
elseif contains(name,"microsoft")
    flags={'COMPFLAGS=$COMPFLAGS /fp:precise'};
end
mex('-R2018a','-O',flags{:},'-outdir',folder,source);
binary=fullfile(folder,['stencilApplyMex.',mexext]);
assert(isfile(binary),'mdemat:build:NativeOutput','The requested native kernel was not produced.');
report=struct('Schema','MdeMat.nativeBuild','Version','1.0.0','Passed',true, ...
    'Release',version('-release'),'Computer',computer,'Extension',mexext, ...
    'Compiler',compiler.Name,'CompilerVersion',compiler.Version, ...
    'Source','toolbox/+mdemat/+common/+fdm/private/stencilApplyMex.c', ...
    'SourceSHA256',digest(source),'Binary',strrep(binary(numel(root)+2:end),'\','/'), ...
    'BinarySHA256',digest(binary),'ComplexAPI','interleaved R2018a', ...
    'FloatingPointFlags',{flags},'FastMath',false,'PersistentNativeMemory',false,'ExternalParallelRuntime',false);
writeBuildEvidence(fullfile(root,'outputs','checks','native-build.json'),report);
writeBuildEvidence(fullfile(folder,'stencilApplyMex.mexbuild.json'),report);
end

function value=digest(file)
fid=fopen(file,'rb');assert(fid>=0,'mdemat:build:NativeRead','Cannot read native source or binary.');
guard=onCleanup(@()fclose(fid));
bytes=fread(fid,Inf,'*uint8');
hash=java.security.MessageDigest.getInstance('SHA-256');hash.update(typecast(bytes,'int8'));
value=lower(reshape(dec2hex(typecast(hash.digest(),'uint8'),2).',1,[]));
end
