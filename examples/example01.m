%% Example 01: Simple retarded quasi-polynomial
% This script demonstrates rootfinding capibilities of QPmR algorithm on
% simple retarded quasi-polynomial
%   h(s) = s + exp(-s)
%
% This Example is Example 1 from original V2 article:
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
P = [[0, 1];
     [1, 0]];
D = [0; 1];

%% Run the algorithm
region = []; % original region was [-10, 2, 0, 30]
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true);
