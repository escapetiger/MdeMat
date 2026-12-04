function result = ganapolCylinderIsotropicStudy(options)
arguments
    options.plot (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.smoke (1,1) logical = false
    options.research (1,1) struct = struct()
    options.verbose (1,1) logical = false
end
[study,options] = ganapolStudyControls(options);
figureHandle = [];
started = tic;
oldPath = path;
pathGuard = onCleanup(@() path(oldPath));
addpath(fullfile(fileparts(mfilename('fullpath')), 'utils'));

%% Simulation settings
c = 0.1:0.2:0.1;        % c=c_s+c_f,
                        % c_s is a ratio of scattering c.s. to total c.s.
                        % c_f is a ratio of fission c.s. to total c.s.,
                        % where 'c.s.' represents 'cross section'.
n = 30;                 % number of quadrature points
fs = [1 0.5 0.3 0.2];   % interaction probability
L = 2;                  % sptial length
N1 = 10; N2 = 20;      % number of grid points
x0 = 5e-2;              % middle point
x1 = linspace(0,x0,N1); % grid points in [0,x0]
x2 = linspace(x0,L,N2); % grid points in [x0,L] 
x = [x1 x2];            % all grid points

x = x(1:min(numel(x), study.MaxPoints));

%% Solve by inverse Fourier transform
phi0 = zeros(numel(c),numel(x));
for j = 1:numel(c)
    if options.Verbose,fprintf('Beam source test in cylinderical geometry with c=%.1f\n',c(j));end
    for i = 1:numel(x)
        if options.Verbose,fprintf('=> draw at x=%.4f\n',x(i));end
        phi0(j,i) = ganapolReference(x(i), Geometry="cylinder", ...
            ScatteringRatio=c(j), Phase=fs, AngularPoints=n, FourierOrder=10);
    end
end

if options.Plot
%% Visulization
figureHandle = mdemat.utils.visual.createFigure(name='Ganapol transport reference', makeCurrent=true);
semilogy(x(2:end),phi0(1,2:end),'-', ...
    'LineWidth',1,'DisplayName',sprintf('c=%.1f',c(1))); 
hold on;
for j = 2:numel(c)
    semilogy(x(2:end),phi0(j,2:end),'--', ...
        'LineWidth',1,'DisplayName',sprintf('c=%.1f',c(j)));
end
hold off;
title('Beam source','FontSize',16);
xlabel('$r$','Interpreter','latex','FontSize',14);
ylabel('Scalar Flux','FontSize',14);
xlim([-1/2 L+1/2]);
ylim([1e-3 1e2]);   
legend('Location','best');
end

result = struct('Points', x, 'Flux', phi0, 'ScatteringRatio', c, ...
    'Phase', fs, 'AngularPoints', n, 'FourierOrder', 10);
result = ganapolStudyResult("ganapolCylinderIsotropicStudy",options,result, ...
    scanParameter="ScatteringRatio",geometry="cylinder",source="isotropic", ...
    duration=toc(started),visualization=figureHandle);

end
