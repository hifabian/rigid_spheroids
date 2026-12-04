clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

Lref = 512;  % 'Exact' solution for convergence test
beta = [-1.0, -0.8, -0.2, 0.0, 0.2, 0.8, 1.0];

build_matrix(Lref, 'verbose', true, 'store', true);

%% Simple shear
Pe = logspace(-2,4,100);

svals = zeros(2, length(beta), length(Pe));
chivals = zeros(length(beta), length(Pe));
qvals = zeros(length(Pe), 6);
for idx = 1:length(beta)
    display(idx)
    for jdx = 1:length(Pe)
        psiref = solve_steady(Lref, beta(idx), Pe(jdx), 0.0, 0.0, 'Ladaptive', true);
        Q = order_matrix(psiref);
        [Sy, Sz, Sx, S, R, ExtChi, ExtTheta] = order_parameters(Q);
        svals(1, idx,jdx) = S;
        svals(2, idx,jdx) = R;
        chivals(idx,jdx) = ExtChi;
        qvals(jdx,:) = stress_tensor(psiref, Pe(jdx), [[0,1,0];[0,0,0];[0,0,0]]);
    end
end
save(dataPath+"example_simple-shear.mat", 'Pe', 'beta', 'svals', 'chivals', 'qvals');


%% Planar extension
Pe = logspace(-2,4,100);

svals = zeros(2, length(beta), length(Pe));
chivals = zeros(length(beta), length(Pe));
qvals = zeros(length(Pe), 6);
for idx = 1:length(beta)
    display(idx)
    for jdx = 1:length(Pe)
        psiref = solve_steady(Lref, beta(idx), 0.0, 0.0, Pe(jdx), 'Ladaptive', true);
        Q = order_matrix(psiref);
        [Sy, Sz, Sx, S, R, ExtChi, ExtTheta] = order_parameters(Q);
        svals(1, idx,jdx) = S;
        svals(2, idx,jdx) = R;
        chivals(idx,jdx) = ExtChi;
        qvals(jdx,:) = stress_tensor(psiref, Pe(jdx), [[1,0,0];[0,-1,0];[0,0,0]]);
    end
end
save(dataPath+"example_planar-extension.mat", 'Pe', 'beta', 'svals', 'chivals', 'qvals');

