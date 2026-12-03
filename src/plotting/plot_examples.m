%% plot_simple_shear.m
% 2x2 figure: s and chi for simple shear (left column) and planar extension (right column).
% Same layout as before; panel labels (a)-(d) are now axes titles, so tiledlayout
% reserves space for them and no manual annotation positions are needed.

clc; clear; close all;
addpath(genpath('src/'));
run('src/config.m');                 % defines dataPath, outputPath

%% Settings
W        = 6.1;                      % figure width  [in]
H        = 2.8;                      % figure height [in]
axFS     = 8;                        % tick label font size
lblFS    = 10;                       % axis label font size
legFS    = 9;                        % legend font size
panelFS  = 12;                       % (a)-(d) font size
lw       = 1.0;                      % line width

%% Data
simple = load(dataPath + "example_simple-shear.mat");
planar = load(dataPath + "example_planar-extension.mat");

% Only beta >= 0 for s (s is symmetric in beta_r), sorted 1.0, 0.8, 0.2, 0.0
posS = nonnegBeta(simple.beta);
posP = nonnegBeta(planar.beta);
negS = find(simple.beta < 0);        % beta < 0, used for the second chi panel

% One colour per |beta_r|, identical in all panels (MATLAB default order)
bPos    = simple.beta(posS);
cols    = lines(numel(bPos));
colorOf = @(b) cols(find(abs(bPos - abs(b)) < 1e-9, 1), :);

%% Figure and layout
fig = figure(1); clf
fig.Units         = 'inches';
fig.Position      = [1 1 W H];
fig.PaperUnits    = 'inches';
fig.PaperSize     = [W H];
fig.PaperPosition = [0 0 W H];

tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
topPad = 0.12 / H;                      % inches reserved above the top row for (a), (b)
tl.OuterPosition = [0 0 1 1 - topPad];

panelPos = [0.0 1.0];  
ax = gobjects(4, 1);
for k = 1:4
    ax(k) = nexttile(tl);
    hold(ax(k), 'on');
    set(ax(k), 'Box', 'on', 'Layer', 'top', 'LineWidth', 0.75, ...
        'FontSize', axFS, 'TickLabelInterpreter', 'latex', 'XScale', 'log');
    ax(k).Toolbar.Visible = 'off';

    panelPos = [-0.1 1.02];            % [x y] of the (a)-(d) labels, in axes-normalized units
    
    % in the axes loop, replacing the title(...) block
    title(ax(k), sprintf('(%c)', 'a' + k - 1), ...
        'Interpreter', 'none', 'FontName', 'Helvetica');
    ax(k).TitleFontWeight          = 'normal';
    ax(k).TitleFontSizeMultiplier  = panelFS / axFS;
    ax(k).Title.Units              = 'normalized';
    ax(k).Title.VerticalAlignment   = 'bottom';
    ax(k).Title.Position           = [panelPos 0];
end

%% (a) simple shear: s
plotBranch(ax(1), simple.Pe, simple.beta, posS, ...
    @(i) squeeze(simple.svals(1, i, :)), colorOf, lw, true);

%% (b) planar extension: s
plotBranch(ax(2), planar.Pe, planar.beta, posP, ...
    @(i) squeeze(planar.svals(1, i, :)), colorOf, lw, true);

%% (c) simple shear: chi for beta >= 0
plotBranch(ax(3), simple.Pe, simple.beta, posS, ...
    @(i) simple.chivals(i, :), colorOf, lw, false);

%% (d) simple shear: chi for beta < 0 (shifted by pi/2)
plotBranch(ax(4), simple.Pe, simple.beta, negS, ...
    @(i) simple.chivals(i, :), colorOf, lw, false);

%% Axes limits, ticks, labels
ylim(ax(1), [-0.05 1]);              % linked to ax(2)
setAngleAxis(ax(3), 0,    {'$0$', '$\frac{\pi}{8}$',  '$\frac{\pi}{4}$'});
setAngleAxis(ax(4), pi/2, {'$\frac{\pi}{2}$', '$\frac{5\pi}{8}$', '$\frac{3\pi}{4}$'});

ylabel(ax(1), '$s$',   'FontSize', lblFS, 'Interpreter', 'latex');
ylabel(ax(3), '$\chi$', 'FontSize', lblFS, 'Interpreter', 'latex');
xlabel(ax(3), '$\mathit{Pe}$', 'FontSize', lblFS, 'Interpreter', 'latex');
xlabel(ax(4), '$\mathit{Pe}$', 'FontSize', lblFS, 'Interpreter', 'latex');
set(ax(1:2), 'XTickLabel', []);      % x tick labels only on the bottom row

linkaxes(ax([1 2]), 'y');
linkaxes(ax([1 3]), 'x');
linkaxes(ax([2 4]), 'x');

%% Legends
loc = {'northwest', 'northwest', 'northeast', 'northeast'};
for k = 1:4
    lgd = legend(ax(k), 'show', 'Interpreter', 'latex', ...
        'Location', loc{k}, 'FontSize', legFS);
    lgd.ItemTokenSize = [10 1];
end

%% Export
print(fig, outputPath + "example_quasi-planar.pdf", '-dpdf', '-painters');


%% ---------------------------------------------------------------- helpers
function idx = nonnegBeta(beta)
% Indices of beta >= 0, ordered from largest to smallest beta.
idx = find(beta >= 0);
[~, o] = sort(beta(idx), 'descend');
idx = idx(o);
end

function plotBranch(ax, Pe, beta, idx, getY, colorOf, lw, useSign)
% Plot one curve per entry of idx. getY(i) returns the data for beta(i).
for i = idx(:).'
    b = beta(i);
    if b == 0
        lbl = '$\beta_r = 0.0$';
    elseif useSign
        lbl = sprintf('$\\beta_r = \\pm %.1f$', b);
    else
        lbl = sprintf('$\\beta_r = %.1f$', b);
    end
    plot(ax, Pe, getY(i), 'LineWidth', lw, 'LineStyle', '-', ...
        'Color', colorOf(b), 'DisplayName', lbl);
end
end

function setAngleAxis(ax, shift, labels)
% y axis spanning [shift, shift + pi/4] with ticks at multiples of pi/8.
pad = 0.03;
ylim(ax, shift + [-pad, pi/4 + pad]);
yticks(ax, shift + [0 pi/8 pi/4]);
yticklabels(ax, labels);
end