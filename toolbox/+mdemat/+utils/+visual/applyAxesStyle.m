function applyAxesStyle(axes,style)
%APPLYAXESSTYLE Apply one value style to explicit scientific axes.
% Fonts, grid and box are shared by command-line and GUI figures. This
% function does not change data, scales, limits, camera, labels, CurrentFigure
% or root defaults. Explicit plotStyle overrides remain local to the caller.
arguments
    axes {mustBeA(axes,'matlab.graphics.axis.Axes')}
    style (1,1) struct = mdemat.utils.visual.plotStyle()
end
if isempty(axes)||any(~isgraphics(axes,'axes'))
    error('mdemat:tools:visual:InvalidAxes','Supply live explicit axes.');
end
required={'FontSize','AxisLabelFontSize','TitleFontSize','LegendFontSize'};
if ~all(isfield(style,required))
    error('mdemat:tools:visual:InvalidStyle','Supply a plotStyle font value record.');
end
sizes=[style.FontSize,style.AxisLabelFontSize,style.TitleFontSize,style.LegendFontSize];
validateattributes(sizes,{'numeric'},{'real','finite','positive','numel',4});
for ax=reshape(axes,1,[])
    % Empty labels/titles still use MATLAB's automatic font-size modes.
    % Keep their ratios consistent when a caller later resets FontSize or
    % creates a title, rather than reverting to MATLAB's 1.1 multiplier.
    ax.TitleFontSizeMultiplier=style.TitleFontSize/style.FontSize;
    ax.LabelFontSizeMultiplier=style.AxisLabelFontSize/style.FontSize;
    ax.FontSize=style.FontSize;
    ax.XLabel.FontSize=style.AxisLabelFontSize;
    ax.YLabel.FontSize=style.AxisLabelFontSize;
    ax.ZLabel.FontSize=style.AxisLabelFontSize;
    ax.Title.FontSize=style.TitleFontSize;
    ax.XGrid='on';ax.YGrid='on';ax.ZGrid='on';ax.Box='on';
    if ~isempty(ax.Legend)&&isgraphics(ax.Legend)
        ax.Legend.FontSize=style.LegendFontSize;
    end
end
end
