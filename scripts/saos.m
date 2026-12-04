clc
clear
close all

addpath(genpath('src/'));
run('src/config.m');
run('src/constants.m');

%% Setup
lmean = 480.9e-9;  % Length distribution mean
dmean = 5.6e-9;    % Mean diameter of rods
lsigma = lmean*0.5;  % Length distribution standard deviation

rp   = lmean/dmean;           % (0: disk, 1: sphere, +infty: rod)
beta = (rp.^2 - 1)/(rp.^2 + 1); % (-1: disk, 0: sphere, 1: rod)

lmin = max(lmean - 5*lsigma,lmean/rp);
lmax = lmean + 10*lsigma;
Nl = 1e2+1;

lv = linspace(lmin, lmax, Nl);

% Distributions
normal = makedist('Normal', 'mu', lmean, 'sigma', lsigma);
lognormal = makedist('Lognormal', ...
    'mu', log(lmean^2/sqrt(lsigma^2+lmean^2)), ...
    'sigma', sqrt(log(lsigma^2/lmean^2+1)));

%% Shear information
Pe = 1.0;
Dr_mean = 3*kB*Temp*log(rp)/(pi*eta*lmean^3);
freq = 10.0;
sr = @(t) Dr_mean*Pe*cos(2*pi*freq*t);
er = 0;
wr = 0;

% Monodisperse
init_mono = fp_init(sr(0), er, wr, lmean, 1.0, beta, 'verbose', true, ...
    'Ladaptive', true, 'Lmax', 256);
result = fp_unsteady(init_mono, 10.0/Dr_mean, sr, 0.0, 0.0, ...
    'dt', 1e-5/Dr_mean);