%% Example 13: Polynomial (no delays) with automatic region selection
% This script demonstrates QPmR on a plain polynomial, i.e. a
% quasi-polynomial with a single zero delay
%   h(s) = s^2 + 0.2 s + 1
%
% With Region = [], the region is set from the Cauchy bound
%   |s| < 1 + max|a_i|   (a_i ... coefficients normalized by leading one)
% and the spectrum distribution diagram reduces to a single point
% (0, degree). Results are validated against MATLAB `roots`.

%% Housekeeping
clearvars
close all
clc

%% Add project source to path (robust)
thisFile = mfilename('fullpath');
thisDir  = fileparts(thisFile);
srcDir   = fullfile(thisDir, '..', 'src');
addpath(genpath(srcDir))

%% Polynomial matrix-vector representation
P = [1 0.2 1];
D = 0;

%% Run the algorithm
region = []; % determined automatically via Cauchy bound
[R, Y] = QPmR(region, P, D, -1, -1, 1, 'verbose', true);

%% Validate against MATLAB `roots` (region covers Im(s) >= 0 only)
R_ref = roots(P);
R_ref = R_ref(imag(R_ref) >= 0);
fprintf('Max distance to MATLAB roots: %g\n', max(abs(sort(R) - sort(R_ref))));
