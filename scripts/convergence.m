clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

Lref = 2048;  % 'Exact' solution for convergence test
beta = 1.0;

ops = build_operators(Lref, 'store', true);

%% Simple shear 2D
Pe = [1e1, 1e3, 1e5];
l = 2:4:1002;

flow = FlowInterface([0,0;1,0], ops);

errs = zeros(length(Pe), length(l));
errsl2 = zeros(length(Pe), length(l));
for i = 1:length(Pe)
    psiref = solve_steady(flow, 1/Pe(i), beta, 'Lmax', Lref);
    npsiref = norm(psiref);  % orthonormality!
    npsirefl2 = norm(psiref(2:6));

    for j = 1:length(l)
        psi = solve_steady(flow, 1/Pe(i), beta, 'Lmax', l(j));
        psi(end+1:length(psiref)) = 0;
        errs(i, j) = norm(psi-psiref) / npsiref;
        errsl2(i, j) = norm(psi(2:6)-psiref(2:6)) / npsirefl2;
    end
end
save(dataPath+"convergence_shear.mat", 'l', 'errs', 'errsl2');


%% Planar extension 2D
Pe = [1e0, 1e2, 1e4];
l = 2:4:1002;

flow = FlowInterface([1,0;0,-1], ops);

errs = zeros(length(Pe), length(l));
errsl2 = zeros(length(Pe), length(l));
for i = 1:length(Pe)
    psiref = solve_steady(flow, 1/Pe(i), beta, 'Lmax', Lref);
    npsiref = norm(psiref);  % orthonormality!
    npsirefl2 = norm(psiref(2:6));

    for j = 1:length(l)
        psi = solve_steady(flow, 1/Pe(i), beta, 'Lmax', l(j));
        psi(end+1:length(psiref)) = 0;
        errs(i, j) = norm(psi-psiref) / npsiref;
        errsl2(i, j) = norm(psi(2:6)-psiref(2:6)) / npsirefl2;
    end
end
save(dataPath+"convergence_extension.mat", 'l', 'errs', 'errsl2');

