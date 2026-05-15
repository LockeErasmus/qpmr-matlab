%% Example 00: Introductory example 
% This script demonstrates rootfinding capibilities of QPmR algorithm on
% simple neutral quasi-polynomial
%
%   h(s) = (1 + exp(-s)) * (s + exp(-s))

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
P = [[1, 0];
     [1, 1];
     [0, 1]]; % descending order of coefficients
D = [0, 1, 2];

%% Run the algorithm
[R, Y] = QPmR([], P, D, -1, -1, 1, 'verbose', true);
