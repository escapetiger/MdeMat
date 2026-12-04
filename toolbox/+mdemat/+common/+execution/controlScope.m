function scope=controlScope(control)
%CONTROLSCOPE Bind one cooperative control until this resource is cleared.
arguments
    control (1,1) mdemat.common.execution.RunControl
end
token=runControlRegistry('bind',control);
scope=onCleanup(@()runControlRegistry('release',token));
end
