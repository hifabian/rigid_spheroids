ops = build_operators(16, "store", false, "alwaysread", false);


figure('Color','w','Position',[100 100 900 450]);
tiledlayout(2,5,'TileSpacing','compact','Padding','compact');

M = {eye(numel(ops.L2)), spdiags(ops.L2,0,numel(ops.L2),numel(ops.L2)), ...
     ops.iL{1}, ops.iL{2}, ops.iL{3}, ...
     ops.S{1}, ops.S{2}, ops.S{3}, ops.S{4}, ops.S{5}};
titles = {'$\mathbf{I}$','$\mathbf{L^2}$', ...
    '$\mathbf{L_x}$','$\mathbf{L_y}$','$\mathbf{L_z}$', ...
    '$\mathbf{S_{2,-2}}$','$\mathbf{S_{2,-1}}$','$\mathbf{S_{2,0}}$', ...
    '$\mathbf{S_{2,1}}$','$\mathbf{S_{2,2}}$'};


for i = 1:10
    ax = nexttile();
    spy(M{i},'k',8);
    title(titles{i},'Interpreter','latex','FontSize',24);
    %set(gca,'FontSize',11,'Box','on');
    ax.XTick = [];
    ax.YTick = [];
end

exportgraphics(gcf,'outputs/sparse_matrices.pdf','ContentType','vector');