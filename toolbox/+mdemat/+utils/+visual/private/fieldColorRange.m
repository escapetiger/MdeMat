function limits=fieldColorRange(range,style)
%FIELDCOLORRANGE Finite padded limits, including constant and extreme fields.
% Graphics limits use double precision even for single-valued samples.
range=double(range);
if style.SymmetricColorLimits&&range(1)<0&&range(2)>0
    limits=[-max(abs(range)),max(abs(range))];return
end
scale=max(abs(range));width=range(2)-range(1);
if ~isfinite(width),width=scale;end
padding=style.ColorPadding*width;
if padding==0
    % Constant extreme fields need a representable interval. A fixed 0.1
    % vanishes beside 1e308; one local spacing still survives realmax clamps.
    padding=max([style.ColorPadding*scale,eps(scale),0.1]);
end
limits=[max(-realmax,range(1)-padding),min(realmax,range(2)+padding)];
end
