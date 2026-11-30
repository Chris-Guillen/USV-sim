function save_fig(fig, folder, name)
%SAVE_FIG  Save a figure as a 150-dpi PNG in folder/name.png.
%   save_fig(gcf, figdir, '01_pole_zero')
%   Same settings for everyone, so the report's figures match.
if ~exist(folder, 'dir'), mkdir(folder); end
print(fig, fullfile(folder, [name '.png']), '-dpng', '-r150');
end
