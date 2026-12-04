function odeBoundary(method,time,index,value,report,capture)
%ODEBOUNDARY Publish a real committed manual-method step, then test stopping.
% Representation is explicit: Value.U is the accepted state, Trajectory and
% Times (when provided) contain accepted points only, never padded future data.
control=mdemat.common.execution.currentControl();
if isempty(control),return;end
event=struct('Kind','accepted','Time',time,'Index',index,'Method',string(method));
if nargin<6,capture=[];end
control.boundary(event,value,report,capture);
if nargin>=6&&control.StopRequested,control.replaceSnapshot(capture(),event);end
control.throwIfStopped();
end
