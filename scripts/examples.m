clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

Lref = 2048;  % 'Exact' solution for convergence test
beta = [-1.0, -0.8, -0.2, 0.0, 0.2, 0.8, 1.0];

build_operators(Lref, 'verbose', true, 'store', true);

%% Simple shear
Pe = logspace(-2,4,100);

svals = zeros(2, length(beta), length(Pe));
chivals = zeros(length(beta), length(Pe));
qvals = zeros(length(Pe), 6);
for idx = 1:length(beta)
    fprintf('%d', idx)
    res = fp_steady([0,0;1,0], 1.0, beta(idx), 'rates', Pe, 'Lmax', Lref);
    Qxy = res.Q(:, [1 3 2 6 5 4]);    % [xx yy zz xy yz zx] with y <-> z
    [Sy, Sz, Sx, S, R, ExtChi, ExtTheta] = order_parameters(Qxy);
    svals(1, idx, :) = S;
    svals(2, idx, :) = R;
    chivals(idx, :) = ExtChi;
end
save(dataPath+"example_simple-shear.mat", 'Pe', 'beta', 'svals', 'chivals', 'qvals');


%% Planar extension
Pe = logspace(-2,4,100);

svals = zeros(2, length(beta), length(Pe));
chivals = zeros(length(beta), length(Pe));
qvals = zeros(length(Pe), 6);
for idx = 1:length(beta)
    fprintf('%d', idx)
    res = fp_steady([1,0;0,-1], 1.0, beta(idx), 'rates', Pe, 'Lmax', Lref);
    Qxy = res.Q(:, [1 3 2 6 5 4]);    % [xx yy zz xy yz zx] with y <-> z
    [Sy, Sz, Sx, S, R, ExtChi, ExtTheta] = order_parameters(Qxy);
    svals(1, idx, :) = S;
    svals(2, idx, :) = R;
    chivals(idx, :) = ExtChi;
end
save(dataPath+"example_planar-extension.mat", 'Pe', 'beta', 'svals', 'chivals', 'qvals');

