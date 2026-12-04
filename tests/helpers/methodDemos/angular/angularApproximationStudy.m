function result = angularApproximationStudy(options)
%==========================================================================
% FileName: angularApproximationStudy
% Author: Yi CAI
% Description:
%   Angular function approximation comparison on S^1 (2DT topology
%   reduction). Evaluates the representation quality of pure modal (P_N),
%   pure nodal (S_N), and hybrid (P_N + S_N) velocity bases for four
%   representative test functions: smooth, single beam, two beams, mixed.
%
%   R = angularApproximationStudy(research=struct('study', ...
%       struct('referencePoints',192)), plot=false) runs without files.
%   Defaults retain all original study cases, sweeps and profile parameters.
%   Returned Details.theta/exactValues and *Values use the one-coordinate S^1 chart;
%   values have axes case-by-configuration-by-reference-point.
%   Continuous nodal reconstructions explicitly use Gaussian chart kernels
%   exp(-(epsilon*(theta-theta_j))^2), epsilon=1/h, h=2*pi/n. This Euclidean
%   chart extension is not a wrapped periodic kernel or the PDE's default
%   native-ordinate extension. Kernel/shape/chart identity is returned/saved.
%==========================================================================


arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,"notApplicable")} = "notApplicable"
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.plot (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.smoke (1,1) logical = false
    options.research (1,1) struct = struct()
end
defaults = struct('ReferencePoints',1024,'ModalOrders',[2,3,4,5,6,7,8,9,10,12], ...
    'NodalDofs',[4,6,8,12,16,20,24,32], ...
    'HybridConfigurations',[2,4;2,8;3,6;3,10;4,8;5,8;5,12;6,12;8,8;8,16], ...
    'Kappa',15,'Verbose',true);
options = radiationAngularOptions(options,defaults);
if options.Smoke
    options.ReferencePoints = min(options.ReferencePoints,192);
    options.ModalOrders = options.ModalOrders(1:min(2,numel(options.ModalOrders)));
    options.NodalDofs = options.NodalDofs(1:min(2,numel(options.NodalDofs)));
    options.HybridConfigurations = options.HybridConfigurations(1:min(2,size(options.HybridConfigurations,1)),:);
end

%% CONFIGURATION

nDims  = 2;          % physical dimensions of velocity space
reduc  = 'topology'; % dimension reduction type (2D sphere → S^1)
kappa  = options.Kappa;         % beam concentration (larger = narrower beam)
N_ref  = options.ReferencePoints;       % fine reference grid on S^1
outDir = options.OutputDirectory;
writeOutput = options.Write;
if writeOutput
    outDir = mdemat.utils.environment.outputDirectory('radiation_angularApproximationStudy', outDir);
end
if writeOutput
    assert(options.Overwrite || ~isfile(fullfile(outDir, 'results.mat')), ...
        'MdeMat:AngularStudy:FileExists', 'The output results.mat already exists.');
    if ~isfolder(outDir), mkdir(outDir); end
end

%% REFERENCE GRID

theta_ref = (0:N_ref-1) * (2*pi / N_ref);   % 1 × N_ref, equispaced in [0, 2*pi)
V_ref     = theta_ref;                    % 1 × N_ref, basis chart coordinates

%% TEST FUNCTIONS ON S^1  (all defined as f(theta) with theta in [0, 2*pi))

E   = 1 / (2*pi);   % isotropic equilibrium density: int f dtheta = 1 → E = 1/(2*pi)
th0 = pi / 6;        % beam 1 peak angle
th1 = 5*pi / 6;      % beam 2 peak angle

% Von Mises kernel: exp(kap*(cos(theta - theta0) - 1)) / Z
%   Z = 2*pi * besseli(0,kap,1)  [scaled Bessel avoids numerical overflow]
%   Integral over [0, 2*pi): 1   (normalized angular distribution)
vmNorm   = @(kap)       2*pi * besseli(0, kap, 1);
vonMises = @(th, th0, kap) exp(kap * (cos(th - th0) - 1)) / vmNorm(kap);

% Test 1: Smooth (Fourier polynomial up to degree 2)
%   int f dtheta = 1;  few Fourier modes → modal converges exponentially
fSmooth = @(th) E * (1 + 0.5*cos(th) + 0.3*cos(2*th) + 0.2*sin(th));

% Test 2: Single narrow Gaussian beam at theta = pi/6
%   int f dtheta = 1;  modal suffers Gibbs oscillations for large kappa
fBeam = @(th) vonMises(th, th0, kappa);

% Test 3: Two narrow Gaussian beams at theta = pi/6 and 5*pi/6 (equal weight)
%   int f dtheta = 1;  needs both angular resolution and smoothness handling
fTwoBeam = @(th) 0.5 * vonMises(th, th0, kappa) + 0.5 * vonMises(th, th1, kappa);

% Test 4: Smooth background + localized beam — the key benchmark for hybrid
%   Modal captures the smooth part; nodal resolves the beam residual
fMixed = @(th) E + 0.3*E*cos(th) + 0.2*E*cos(2*th) + 0.5 * vonMises(th, th0, kappa);

testFuns  = {fSmooth, fBeam, fTwoBeam, fMixed};
testNames = {'Smooth', 'Single Beam', 'Two Beams', 'Mixed'};
nTests    = numel(testFuns);

%% DOF CONFIGURATIONS

% Modal: nu = Fourier order, NDofs = 2*nu - 1
%   nu=1 → 1 DOF (constant), nu=2 → 3 DOFs, nu=k → 2k-1 DOFs
nuList     = options.ModalOrders;
nDofsModal = 2*nuList - 1;

% Nodal: nv equispaced RBF nodes on S^1, NDofs = nv
nvList     = options.NodalDofs;
nDofsNodal = nvList;

% Hybrid: (nu_macro, nv_micro) pairs
%   Total DOFs = (2*nu - 1) + nv_micro
%   Modal part captures smooth low-frequency content
%   Nodal part captures residual high-frequency / localized features
hybridCfg = options.HybridConfigurations;
nDofsHybrid = (2*hybridCfg(:,1) - 1) + hybridCfg(:,2);

%% COMPUTE APPROXIMATION ERRORS

errModal  = zeros(nTests, length(nuList));
errNodal  = zeros(nTests, length(nvList));
errHybrid = zeros(nTests, size(hybridCfg, 1));
exactValues = zeros(nTests, N_ref);
modalValues = zeros(nTests, numel(nuList), N_ref);
nodalValues = zeros(nTests, numel(nvList), N_ref);
hybridValues = zeros(nTests, size(hybridCfg, 1), N_ref);

for it = 1:nTests
    fTest   = testFuns{it};
    f_exact = fTest(theta_ref);                         % 1 × N_ref
    f_norm  = l2norm(f_exact, N_ref);

    exactValues(it, :) = f_exact;
    if options.Verbose
        fprintf('Test %d/%d: %s\n', it, nTests, testNames{it});
    end

    % Modal sweep
    for im = 1:length(nuList)
        nu   = nuList(im);
        elem = mdemat.common.spm.angularSpace(nDims, nu, reduction=reduc);
        C    = fitModal(elem, fTest);
        f_h  = elem.eval(V_ref, C);
        modalValues(it, im, :) = reshape(f_h, 1, 1, []);
        errModal(it, im) = l2norm(f_h - f_exact, N_ref) / f_norm;
    end

    % Nodal sweep
    for in_ = 1:length(nvList)
        nv   = nvList(in_);
        elem = continuousNodal(nv);
        C    = fitNodal(elem, fTest);
        f_h  = elem.eval(V_ref, C);
        nodalValues(it, in_, :) = reshape(f_h, 1, 1, []);
        errNodal(it, in_) = l2norm(f_h - f_exact, N_ref) / f_norm;
    end

    % Hybrid sweep
    for ih = 1:size(hybridCfg, 1)
        nu_m   = hybridCfg(ih, 1);
        nv_n   = hybridCfg(ih, 2);
        macElem = mdemat.common.spm.angularSpace(nDims, nu_m, reduction=reduc);
        micElem = continuousNodal(nv_n);
        [C_mac, C_mic] = fitHybrid(macElem, micElem, fTest);
        f_h = macElem.eval(V_ref, C_mac) + micElem.eval(V_ref, C_mic);
        hybridValues(it, ih, :) = reshape(f_h, 1, 1, []);
        errHybrid(it, ih) = l2norm(f_h - f_exact, N_ref) / f_norm;
    end
end

%% PROFILE PLOTS (fixed DOF count ~15)
%
%   Purpose: visualise approximation quality at the same DOF budget.
%   Modal:  nu = 8  → 15 DOFs  (Fourier modes 0 … 7)
%   Nodal:  nv = 16 → 16 DOFs  (16 equispaced RBF nodes)
%   Hybrid: nu = 4, nv = 8 → 7 + 8 = 15 DOFs

if options.MakePlots
    nu_prof = 8;   % modal order for profile plot
    nv_prof = 16;  % nodal count for profile plot
    nu_h    = 4;   % hybrid macro order (7 DOFs)
    nv_h    = 8;   % hybrid micro count (8 DOFs)

    styleOptions = mdemat.utils.visual.plotStyle();
    colors   = styleOptions.Palette;

    for it = 1:nTests
        fTest   = testFuns{it};
        f_exact = fTest(theta_ref);

        % Modal approximation
        elemM = mdemat.common.spm.angularSpace(nDims, nu_prof, reduction=reduc);
        f_m   = elemM.eval(V_ref, fitModal(elemM, fTest));

        % Nodal approximation
        elemN = continuousNodal(nv_prof);
        f_n   = elemN.eval(V_ref, fitNodal(elemN, fTest));

        % Hybrid approximation
        elemMac = mdemat.common.spm.angularSpace(nDims, nu_h, reduction=reduc);
        elemMic = continuousNodal(nv_h);
        [C_mac, C_mic] = fitHybrid(elemMac, elemMic, fTest);
        f_h = elemMac.eval(V_ref, C_mac) + elemMic.eval(V_ref, C_mic);

        fig = mdemat.utils.visual.createFigure(name=string(testNames{it}), makeCurrent=true);
        ax = axes('Parent',fig); % One new axes per owned figure.
        hold(ax, 'on');

        plot(ax, theta_ref, f_exact, '-',  'Color', colors{1}, 'LineWidth', 2.0, ...
            'DisplayName', 'Exact');
        plot(ax, theta_ref, f_m,     '--', 'Color', colors{2}, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('Modal P_{%d}  (%d DOF)', nu_prof-1, 2*nu_prof-1));
        plot(ax, theta_ref, f_n,     ':',  'Color', colors{3}, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('Nodal S_{%d}  (%d DOF)', nv_prof, nv_prof));
        plot(ax, theta_ref, f_h,     '-.', 'Color', colors{4}, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('Hybrid P_{%d}+S_{%d}  (%d DOF)', ...
                                   nu_h-1, nv_h, 2*nu_h-1+nv_h));

        xlim(ax, [0, 2*pi]);
        xticks(ax, 0:pi/4:2*pi);
        xticklabels(ax, {'0','\pi/4','\pi/2','3\pi/4','\pi','5\pi/4','3\pi/2','7\pi/4','2\pi'});
        xl = xlabel(ax, '\theta');
        yl = ylabel(ax, 'f(\theta)');
        legend(ax, 'show', 'FontSize', styleOptions.LegendFontSize, 'Location', 'best');
        set(ax, 'FontSize', styleOptions.FontSize);
        set(xl, 'FontSize', styleOptions.AxisLabelFontSize);
        set(yl, 'FontSize', styleOptions.AxisLabelFontSize);
        box(ax, 'on');

        fname = fullfile(outDir, sprintf('profile_%s.pdf', lower(strrep(testNames{it}, ' ', '_'))));
        if writeOutput
            assert(options.Overwrite || ~isfile(fname), 'MdeMat:AngularStudy:FileExists', ...
                'An output figure already exists: %s.', fname);
            exportgraphics(ax, fname, 'ContentType', 'vector');
            if options.Verbose, fprintf('  Saved: %s\n', fname); end
        end
    end

    %% CONVERGENCE PLOTS (relative L2 error vs total angular DOFs)

    for it = 1:nTests
        fig = mdemat.utils.visual.createFigure(name="Convergence: "+string(testNames{it}), makeCurrent=true);
        ax = axes('Parent',fig); % One new axes per owned figure.
        hold(ax, 'on');

        semilogy(ax, nDofsModal,  errModal(it,:),  'o-', ...
                 'Color', colors{2}, 'LineWidth', 1.5, 'MarkerSize', 7, ...
                 'DisplayName', 'Modal P_N');
        semilogy(ax, nDofsNodal,  errNodal(it,:),  's-', ...
                 'Color', colors{3}, 'LineWidth', 1.5, 'MarkerSize', 7, ...
                 'DisplayName', 'Nodal S_N');
        semilogy(ax, nDofsHybrid, errHybrid(it,:), '^-', ...
                 'Color', colors{4}, 'LineWidth', 1.5, 'MarkerSize', 7, ...
                 'DisplayName', 'Hybrid P_N+S_N');

        xl = xlabel(ax, 'Total angular DOFs');
        yl = ylabel(ax, 'Relative L^2 error');
        legend(ax, 'show', 'FontSize', styleOptions.LegendFontSize, 'Location', 'best');
        grid(ax, 'on');
        set(ax, 'FontSize', styleOptions.FontSize, 'YScale', 'log');
        set(xl, 'FontSize', styleOptions.AxisLabelFontSize);
        set(yl, 'FontSize', styleOptions.AxisLabelFontSize);
        box(ax, 'on');

        fname = fullfile(outDir, sprintf('convergence_%s.pdf', lower(strrep(testNames{it}, ' ', '_'))));
        if writeOutput
            assert(options.Overwrite || ~isfile(fname), 'MdeMat:AngularStudy:FileExists', ...
                'An output figure already exists: %s.', fname);
            exportgraphics(ax, fname, 'ContentType', 'vector');
            if options.Verbose, fprintf('  Saved: %s\n', fname); end
        end
    end

end

%% SAVE NUMERICAL RESULTS

results.schemaVersion = 1;
results.theta = theta_ref;
results.exactValues = exactValues;
results.modalValues = modalValues;
results.nodalValues = nodalValues;
results.hybridValues = hybridValues;
results.testNames  = testNames;
results.nuList     = nuList;
results.nDofsModal = nDofsModal;
results.nvList     = nvList;
results.nDofsNodal = nDofsNodal;
results.hybridCfg  = hybridCfg;
results.nDofsHybrid = nDofsHybrid;
results.errModal   = errModal;
results.errNodal   = errNodal;
results.errHybrid  = errHybrid;
results.kappa      = kappa;
results.representation = struct('Chart','theta in [0,2*pi)', ...
    'Kernel','gaussian','Distance','Euclidean chart difference; not wrapped', ...
    'ShapePolicy','epsilon=1/h; h=2*pi/n', ...
    'NodalSpacing',2*pi./nvList,'NodalEpsilon',nvList/(2*pi), ...
    'HybridSpacing',2*pi./hybridCfg(:,2),'HybridEpsilon',hybridCfg(:,2)/(2*pi), ...
    'Profile',struct('ModalOrder',8,'NodalDofs',16,'NodalEpsilon',16/(2*pi), ...
        'HybridModalOrder',4,'HybridNodalDofs',8,'HybridEpsilon',8/(2*pi)));
errorTables = struct();
    for index = 1:nTests
        key = matlab.lang.makeValidName(lower(testNames{index}));
        errorTables.([key, '_modal']) = table(nuList(:), nDofsModal(:), errModal(index, :).', ...
            'VariableNames', {'Order', 'Dofs', 'RelativeL2Error'});
        errorTables.([key, '_nodal']) = table(nvList(:), errNodal(index, :).', ...
            'VariableNames', {'Dofs', 'RelativeL2Error'});
        errorTables.([key, '_hybrid']) = table(hybridCfg(:, 1), hybridCfg(:, 2), ...
            nDofsHybrid(:), errHybrid(index, :).', ...
            'VariableNames', {'ModalOrder', 'NodalDofs', 'Dofs', 'RelativeL2Error'});
    end
manifest = struct();
if writeOutput
    metadata = struct('Study', 'radiation/angularApproximationStudy', ...
        'Reference', 'analytic angular profiles sampled on a uniform S1 chart', ...
        'ReferencePoints', N_ref, 'Kappa', kappa, 'Metric', 'relative discrete angular L2', ...
        'Representation',results.representation);
    manifest = mdemat.custom.execution.writeStudyTables(outDir, errorTables, prefix="errors", ...
        metadata=metadata, overwrite=options.Overwrite);
end
result = mdemat.common.execution.exampleResult("radiation","angularApproximationStudy","notApplicable", ...
    tables=errorTables,manifest=manifest,details=results, ...
    visualization=setdiff(findall(groot,'Type','figure'),options.BeforeFigures));
if writeOutput
    results = result;
    save(fullfile(outDir, 'results.mat'), 'results');
    if options.Verbose, fprintf('\nResults saved to %s\n', outDir); end
end

%% LOCAL FUNCTIONS


end

function element = continuousNodal(count)
% Explicit continuous extension for this approximation experiment only.
element = mdemat.custom.kinetic.angularSamples(2,count, ...
    reduction='topology',kernel='gaussian',epsilon=count/(2*pi));
end

function C = fitModal(elem, fTheta)
% FITMODAL L2-project fTheta(theta) onto modal (Fourier) basis.
%
%   fTheta is a function handle f(theta) with theta in [0, 2*pi).
%   Element quadrature nodes already contain the one-coordinate angle chart.
%   The quadrature carries the factory normalization, including 1/E.
%
%   C = M^{-1} * B * W * f   (Galerkin L2 projection)

    V      = elem.Projection.Nodes;              % 1 × Nq (angle chart)
    w      = elem.Projection.Weights;            % 1 × Nq  (weights, includes 1/E)
    theta  = mod(V, 2*pi);                    % 1 × Nq
    f      = fTheta(theta);                  % 1 × Nq
    B      = elem.Basis.eval(V); % NDofs × Nq
    rhs    = conj(B) * (w(:) .* f(:));             % NDofs × 1
    C      = elem.Mass \ rhs;   % NDofs × 1
end

function C = fitNodal(elem, fTheta)
% FITNODAL Fit fTheta(theta) at nodal (RBF) points via interpolation.
%
%   fTheta is a function handle f(theta) with theta in [0, 2*pi).
%   Solves the RBF system D*C = f at the equispaced nodal angles.

    V      = elem.Projection.Nodes;              % 1 × Nn (angle chart)
    theta  = mod(V, 2*pi);                    % 1 × Nn
    f      = fTheta(theta);                  % 1 × Nn
    C      = elem.fitSamples(f(:));                 % Nn × 1
end

function [C_mac, C_mic] = fitHybrid(macElem, micElem, fTheta)
% FITHYBRID Decompose fTheta into modal macro part u and nodal residual g.
%
%   fTheta is a function handle f(theta) with theta in [0, 2*pi).
%
%   Step 1: L2-project f onto the modal (macro) space → C_mac
%   Step 2: Evaluate residual r = f - u at the nodal (micro) angles
%   Step 3: Fit the residual with the nodal RBF basis → C_mic
%
%   Reconstruction:  f(theta) ≈ u(theta) + g(theta)
%
%   NOTE: This function defines the hybrid coupling styleOptions.
%   To modify the decomposition, edit this function and the reconstruction
%   in the calling code (macElem.eval + micElem.eval).

    % Step 1: modal projection of f(theta)
    C_mac = fitModal(macElem, fTheta);

    % Step 2–3: nodal fit of residual at micro nodal angles
    V_n   = micElem.Projection.Nodes;                  % 1 × Nn (angle chart)
    th_n  = mod(V_n, 2*pi);                      % 1 × Nn
    f_n   = fTheta(th_n);                          % 1 × Nn  (exact)
    u_n   = macElem.eval(V_n, C_mac);              % 1 × Nn  (modal part)
    g_n   = f_n - u_n;                             % 1 × Nn  (residual)
    C_mic = micElem.fitSamples(g_n(:));                   % Nn × 1
end

function n = l2norm(f, N)
% L2NORM Approximate L2 norm on [0, 2*pi) using trapezoidal quadrature.
%
%   n = sqrt( (2*pi/N) * sum(f.^2) )

    n = sqrt(sum(abs(f).^2) * (2*pi / N));
end
