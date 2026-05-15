%% Example 02: Complicated retarded quasi-polynomial
% This script demonstrates rootfinding capibilities of QPmR algorithm on
% comlicated retarded quasi-polynomial - Example 2 from original V2 article:
%
% Vyhlidal, T. and Zitek, P. (2014). QPmR-Quasi-polynomial root-finder:
% Algorithm update and examples Editors: Vyhídal T., Lafay J.F., Sipahi R.,
% Sringer 2014.

%% Housekeeping
clearvars
close all
clc

%% Add project source to path (robust)
thisFile = mfilename('fullpath');
thisDir  = fileparts(thisFile);
srcDir   = fullfile(thisDir, '..', 'src');
addpath(genpath(srcDir))

%% Quasi-polynomial matrix-vector representation
D = [24.99, 23.35, 19.9, 18.52, 13.32, 10.33, 8.52, 4.61, 0.0];
P = [[51.7, 0,    0,     0,    0,    0,     0,   0,   0]
     [1.5,  -0.1, 0.04,  0.03, 0,    0,     0,   0,   0]
     [0,    0,    0,     0.5,  0,    0,     0,   0,   0]
     [0,    25.2, 0,     -0.9, 0.2,  0.15,  0,   0,   0]
     [7.2,  -1.4, 0,     0,    0.1,  0,     0.8, 0,   0]
     [0,    19.3, 2.1,   0,    -8.7, 0,     0,   0,   0]
     [0,    6.7,  0,     0,    0,    -1.1,  0,   1,   0]
     [29.1, 0,    0,     0,    0,    0,     0,   0,   0]
     [0,    -1.8, 0.001, 0,    0,    -12.8, 0,   1.7, 0.2]];

%% Run the algorithm
region = []; % original region was [-4.5, 3, 0, 100]
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true);
