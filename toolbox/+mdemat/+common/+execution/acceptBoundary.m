function acceptBoundary(event,value,report)
%ACCEPTBOUNDARY Publish a committed result, then honor a scoped stop request.
% Call after numerical validation, history/figure updates and resource release;
% never call between stages of an uncommitted step. Without a control this
% function creates no observations and changes no numerical behavior.
if nargin<3,report=struct();end
control=mdemat.common.execution.currentControl();
if isempty(control),return;end
control.boundary(event,value,report);control.throwIfStopped();
end
