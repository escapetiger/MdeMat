function scale=residualScale(problem,count)
%RESIDUALSCALE Positive physical equation units, explicit or absolute-unit default.
scale=ones(count,1);
if isfield(problem,'ResidualScale')&&~isempty(problem.ResidualScale)
    scale=problem.ResidualScale;
    if ~isnumeric(scale)||~isreal(scale)||~isvector(scale)|| ...
            ~ismember(numel(scale),[1,count])||any(~isfinite(scale)|scale<=0,'all')
        error('mdemat:dae:InvalidResidualScale','ResidualScale must have one positive finite real unit per equation or be scalar.');
    end
    scale=scale(:);if isscalar(scale),scale=repmat(scale,count,1);end
end
end
