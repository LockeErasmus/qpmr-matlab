
%% Add project source to path (robust)
thisFile = mfilename('fullpath');
thisDir  = fileparts(thisFile);
srcDir   = fullfile(thisDir, '..', '..', 'src');
generatedDir = fullfile(thisDir, '_generated');
if ~isfolder(generatedDir)
    mkdir(generatedDir);
end

addpath(genpath(srcDir))

%% Settings to export figure to match LaTex document
col_width = 252;
line_width = 252 * 2;

fontsize_axis_label = 8;
fontsize_axis_tick = 8;

small_height = 250;

%% Settings to match proper styling of figures
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', fontsize_axis_label);
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.0);
set(groot, 'defaultAxesTitleFontSizeMultiplier', 1.0);
set(groot, 'defaultTextFontSize', fontsize_axis_label);
set(groot, 'defaultLegendFontSize', fontsize_axis_label);


