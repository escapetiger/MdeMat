function tracker = progressTracker(settings,varargin)
%PROGRESSTRACKER Construct an actual ProgressMonitor observation owner.
%   This convenience constructor owns no separate closure state. Subclass
%   ProgressMonitor to specialize real sampling/output/report operations.
tracker=mdemat.utils.analyze.ProgressMonitor(settings,varargin{:});
end
