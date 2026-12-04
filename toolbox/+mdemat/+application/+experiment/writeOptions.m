function file=writeOptions(file,values,options)
%WRITEOPTIONS Write a reusable plain options preset for configFile.
% This writes numerical/physical options only, not a GUI session or checkpoint.
arguments
    file (1,1) string
    values (1,1) struct
    options.overwrite (1,1) logical = false
end
assert(~isfile(file)||options.overwrite,'mdemat:experiment:OptionsFileExists', ...
    'Options file already exists; choose overwrite=true explicitly.');
[directory,~,extension]=fileparts(file);
assert(strcmpi(extension,'.json'),'mdemat:experiment:ConfigurationFormat','Options exports use .json.');
if strlength(directory)==0,directory=string(pwd);end
assert(isfolder(directory),'mdemat:experiment:ConfigurationFile','The output directory must already exist.');
text=mdemat.application.experiment.formatOptionsJSON(values,prettyPrint=true);
bytes=unicode2native(char(text),'UTF-8');
assert(numel(bytes)<=1024^2,'mdemat:experiment:ConfigurationFile','An options preset must not exceed 1 MiB.');
temporary=string(tempname(directory));guard=onCleanup(@()removeTemporary(temporary)); %#ok<NASGU>
stream=fopen(temporary,'wb');assert(stream>=0,'mdemat:experiment:ConfigurationFile','Cannot write the options preset.');
streamGuard=onCleanup(@()fclose(stream));
assert(fwrite(stream,bytes,'uint8')==numel(bytes),'mdemat:experiment:ConfigurationFile','The options preset write was incomplete.');
clear streamGuard
assert(~isfile(file)||options.overwrite,'mdemat:experiment:OptionsFileExists', ...
    'An options file appeared during export; overwrite was not requested.');
if options.overwrite,[ok,message]=movefile(temporary,file,'f');else,[ok,message]=movefile(temporary,file);end
assert(ok,'mdemat:experiment:ConfigurationFile','Cannot install the options preset: %s',message);
[~,attributes]=fileattrib(file);file=string(attributes.Name);
end
function removeTemporary(file)
if isfile(file),delete(file);end
end
