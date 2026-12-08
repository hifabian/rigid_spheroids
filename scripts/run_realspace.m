clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');
run('src/constants.m');

%% Setup
% Dummy, though beta IS affected
lmean = 350e-9;  % Length distribution mean
dmean = 5e-9;    % Mean diameter of rods
rp   = lmean/dmean;              % (0: disk, 1: sphere, +infty: rod)
beta = (rp.^2 - 1)./(rp.^2 + 1); % (-1: disk, 0: sphere, 1: rod)

% Peclet numbers
Pe = [1e0, 1e1, 1e2];
Dr_mean = 3*kB*Temp*log(rp)/(pi*eta*lmean^3);
sxy = Dr_mean*Pe;

% Grid
Nchi   = 2^8;
Ntheta = Nchi/2;
Lrecon = 512;
threshold = 1e-8;

dchi      = 2*pi / Nchi;
dtheta    = 1*pi / Ntheta;
chiList   = (0:Nchi) * dchi;
thetaList = (0:Ntheta) * dtheta;

[THETA, CHI] = meshgrid(thetaList, chiList);

ops = build_operators(512, 'store', false, 'verbose', true);

%% Compute
for i = 1:length(sxy) % simple shear
    Du = [0,0,0;sxy(i),0,0;0,0,0];
    flow = FlowInterface(Du, ops);
    psi = solve_steady(flow, Dr_mean, beta, 'Ladaptive', false);
    result.psiReal = to_real_space(psi, THETA, CHI, ...
        Lrecon, threshold);
    result.theta = THETA;
    result.chi = CHI;
    save(dataPath+"shear_mono_realspace_"+Pe(i)+"_" ...
        +num2str(beta, '%.2f')+".mat", 'result');
end