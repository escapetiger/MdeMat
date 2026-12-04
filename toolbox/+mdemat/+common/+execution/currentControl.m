function control=currentControl()
%CURRENTCONTROL Return the optional caller-owned execution control.
control=runControlRegistry('get');
end
