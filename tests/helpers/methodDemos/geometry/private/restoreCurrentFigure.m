function restoreCurrentFigure(original)
%RESTORECURRENTFIGURE Restore selection without creating or deleting windows.
if isempty(original) || isgraphics(original,'figure')
    set(groot,'CurrentFigure',original);
end
end
