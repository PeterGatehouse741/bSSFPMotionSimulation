function [figs, names] = plot_surfaces(R, SIM)
% Surface figures over the cardiac cycle: Mz and subslice signal |Mxy|, one
% figure each per sequence. Rotate and zoom them with the MATLAB figure tools.

% subslice centres (mm)
dz = SIM.fullzrange*1000 / SIM.zfact;
zmm = -SIM.fullzrange*500 + dz/2 + (0:SIM.zfact-1)*dz;

field = {'mz', 'mxy'};
tag   = {'Mz', 'SI'};
label = {'Mz (vs. M0)', 'subslice SI (vs. M0)'};
zmax  = [1, 0.35];

n = 0;
for q = 1:2
    for k = 1:numel(R)
        n = n + 1;
        data = single(R(k).(field{q}))';          % [subslice x TR]
        x = (0:size(data,2)-1) / size(data,2);    % fraction of the R-R interval

        names{n} = sprintf('%s_%s', strrep(strrep(R(k).name, ' mm', 'mm'), ' ', '_'), tag{q});
        figs(n) = figure('Color','w', 'Name',names{n}, ...
            'Position',[60+30*n 400-30*n 700 520]);
        ax = axes(figs(n));
        surf(ax, x, zmm, data, 'FaceColor','interp', 'EdgeColor','none')
        colormap(ax, parula)
        clim(ax, [0 zmax(q)])   % fixed color range: Mz 0-1, signal 0-0.35
        colorbar(ax)            % shows the color scale next to the plot
        view(ax, -50, 50)
        axis(ax, [0 1 -SIM.fullzrange*500 SIM.fullzrange*500 0 max(zmax(q), max(data(:)))])
        yticks(ax, -SIM.fullzrange*500:5:SIM.fullzrange*500)
        xlabel(ax, 'R-R interval')
        ylabel(ax, 'z offset (mm)')
        zlabel(ax, label{q})
        title(ax, sprintf('%s: %s', R(k).name, label{q}))
        set(ax, 'Color',[0.8 0.8 0.8], 'FontSize',13)
        grid(ax, 'on')
    end
end
end
