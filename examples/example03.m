%% Example 03: Complicated neutral quasi-polynomial
% This script demonstrates rootfinding capibilities of QPmR algorithm on
% comlicated neutral quasi-polynomial - Example 3 from original V2 article:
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
D = [0.0, 1.5, 2.2, 4.3, 6.3];
P = [[2.1, 5,    0,   0.2, 1  ]
     [0,   -2.1, 0,   0,   0.5]
     [0,   0,    3.2, 0,   0.3]
     [0,   0,    1.2, 0,   0  ]
     [3,   0,    0,   0,   0  ]];

%% Run the algorithm
region = []; % original region was [-2, 7, 0, 9]
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true);
