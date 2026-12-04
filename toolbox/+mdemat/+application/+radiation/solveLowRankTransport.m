function [solution, report] = solveLowRankTransport(initial, velocities, weights, interval, step, options)
%SOLVELOWRANKTRANSPORT Periodic slab transport with isotropic scattering.
%   F(i,j) is a cell average at spatial cell i and velocity j. The equation is
%   F_t + v F_x = Scattering*(<F>-F), <F>=F*w/sum(w).
%   Space uses conservative first-order upwind differences. Time uses either
%   fixed-rank projector splitting or adaptive Euler/compression. The latter
%   requires step*(max(abs(v))/dx+Scattering)<=1 before compression; positivity
%   of a compressed representation is not guaranteed. See the mathematics
%   documentation for the distinction between time, space and rank errors.
arguments
    initial mdemat.data.lowrank.MatrixFactors
    velocities (1, :) double {mustBeFinite, mustBeReal}
    weights (:, 1) double {mustBePositive, mustBeFinite, mustBeReal}
    interval (1, 2) double {mustBeFinite}
    step (1, 1) double {mustBePositive, mustBeFinite}
    options.Domain (1, 2) double {mustBeFinite} = [0, 1]
    options.Scattering (1, 1) double {mustBeNonnegative, mustBeFinite} = 0
    options.Method (1, 1) string {mustBeMember(options.Method, ["fixed", "adaptive"])} = "adaptive"
    options.RelativeTolerance (1, 1) double {mustBeNonnegative, mustBeFinite} = 1e-8
    options.MaxRank (1, 1) double {mustBePositive, mustBeInteger} = min(initial.Shape)
    options.PreserveMass (1, 1) logical = true
    options.integrator = []
end
parameters=namedargs2cell(options);
solver=mdemat.application.radiation.LowRankTransportSolver(parameters{:});
[solution,report]=solver.solve(initial,velocities,weights,interval,step);
end
