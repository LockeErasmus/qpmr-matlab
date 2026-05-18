%% Example 10: Demonstration of multiplicity heuristic
% This script demonstrates the use of multiplicity heuristic on a simple
% quasi-polynomial with multiple roots.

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
P = [[1. 0. 0. 0.]
     [0. 3. 0. 0.]
     [0. 0. 3. 0.]
     [0. 0. 0. 1.]];
D = [0 1 2 3];

%% Run the algorithm with multiplicity heuristic to test
region = [-5, 5, 0, 25]
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'powerOrder', 'descending', 'verbose', true, ...
    'useMultiplicityHeuristic', true)
