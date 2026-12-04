function writeWorkerMessage(file,message,options)
%WRITEWORKERMESSAGE Replace an owned IPC value only after a complete write.
% Readers may observe the previous file or a short missing-file interval on
% platforms whose rename cannot replace an open file. They never read a
% partially written MAT payload. No live MATLAB objects enter this protocol.
arguments
    file
    message
    options.compress (1,1) logical = true
end
assert(mdemat.utils.base.isPlainValue(message),'mdemat:experiment:WorkerProtocol', ...
    'Worker messages contain plain numeric and metadata values only.');
directory=fileparts(file);assert(isfolder(directory),'mdemat:experiment:WorkerDirectory','The owned worker directory no longer exists.');
temporary=[tempname(directory),'.mat'];guard=onCleanup(@()removeTemporary(temporary));
storage=whos('message');
version='-v7';if storage.bytes>1024^3,version='-v7.3';end
if options.compress,save(temporary,'message',version);
else,save(temporary,'message',version,'-nocompression');end
% Windows can briefly deny replacement while the other MATLAB process is
% loading the previous complete record. Save once, then retry only the
% atomic publication. Never unlink the last accepted record to force it.
clock=tic;attempt=1;
[ok,reason,code]=movefile(temporary,file,'f');
while ~ok&&ispc&&toc(clock)<1&&isfile(temporary)&&isfolder(directory)
    pause(min(.01*2^(attempt-1),.08));attempt=attempt+1;
    [ok,reason,code]=movefile(temporary,file,'f');
end
assert(ok,'mdemat:experiment:WorkerWrite', ...
    'Cannot replace worker IPC message: %s (%s; %d publication attempts).',reason,code,attempt);
end

function removeTemporary(file)
if isfile(file),delete(file);end
end
