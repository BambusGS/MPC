function save_fig(fig, file)
% SAVE_FIG  Save a figure as PNG (works in MATLAB and Octave).
    folder = fileparts(file);
    if ~isempty(folder) && ~exist(folder, 'dir'), mkdir(folder); end
    print(fig, file, '-dpng', '-r150');
end
