clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');
run('src/constants.m');

%% Setup
lmean = 480.9e-9;    % Length distribution mean
dmean = 5.6e-9;      % Mean diameter of rods
lsigma = lmean*0.5;  % Length distribution standard deviation

rp   = lmean/dmean;              % (0: disk, 1: sphere, +infty: rod)
beta = (rp.^2 - 1)./(rp.^2 + 1); % (-1: disk, 0: sphere, 1: rod)

lmin = max(lmean - 6*lsigma,lmean/rp);
lmax = lmean + 10*lsigma;

% Distributions
normal = makedist('Normal', 'mu', lmean, 'sigma', lsigma);
lognormal = makedist('Lognormal', ...
    'mu', log(lmean^2/sqrt(lsigma^2+lmean^2)), ...
    'sigma', sqrt(log(lsigma^2/lmean^2+1)));

%% Simple shear information
Pe = 10.0;
Dr_mean = 3*kB*Temp*log(rp)/(pi*eta*lmean^3);
Du0 = [0,1;0,0];
Du = [0,0;0,0];

% Monodisperse
init_mono = fp_steady(Du0, Dr_mean, beta, 'rates', Dr_mean*Pe, ...
    'verbose', true, 'Ladaptive', true, 'Lmax', 1024, 'threshold', 1e-4, ...
    'psi', true);
result = fp_unsteady(Du, init_mono, (0:0.1:10.0)/Dr_mean);
save(dataPath+"shear_mono_unsteady_"+lmean+"_"+num2str(beta, '%.2f') ...
    +"_"+num2str(Pe, '%.2f')+".mat", 'result');

% Polydisperse
distributions = {lognormal, normal};
for i = 1:length(distributions)
    [lv, fv] = build_quadrature('bounded', @(x) pdf(distributions{i}, x), ...
        lmin, lmax, 30);

    rp_j   = lv / dmean;
    beta_j = (rp_j.^2 - 1) ./ (rp_j.^2 + 1);
    Dr     = 3*kB*Temp*log(rp_j) ./ (pi*eta*lv.^3);

    init_poly = fp_steady(Du0, Dr, beta_j, 'rates', Dr_mean*Pe, 'weights', fv, ...
        'verbose', true, 'Ladaptive', true, 'Lmax', 1024, 'threshold', 1e-4, ...
        'psi', true);
    result = fp_unsteady(Du, init_poly, (0:0.1:100.0)/Dr_mean);
    save(dataPath+"shear_poly_"+distributions{i}.DistributionName ...
        +"_unsteady_"+lmean+"_"+num2str(beta, '%.2f') ...
        +"_"+num2str(Pe, '%.2f')+".mat", 'result');
end