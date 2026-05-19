%% Example 04: Interesting delay difference quation
% This script demonstrates rootfinding capibilities of QPmR algorithm on
% delay difference equation with non-commensurate delays

%% Housekeeping
clearvars
close all
clc

%% Add project source to path (robust)
thisFile = mfilename('fullpath');
thisDir  = fileparts(thisFile);
srcDir   = fullfile(thisDir, '..', 'src');
addpath(genpath(srcDir))

%%
D = [0, sqrt(2), 1.6, sqrt(5), 1231/112];
P = [[1]
     [1]
     [1]
     [1]
     [1]];

%% Run the algorithm with region heuristic
region = [];
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'verbose', true);

%% Run the algorithm on much larger vertical strip
region = [-1, 1, 0, 300];
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'verbose', true);
