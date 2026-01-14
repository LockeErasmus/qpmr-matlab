


clear all;
close all;

P = [[1, 0]; [1, 1]; [0, 1]];
D = [0, 1, 2];

[R, Y] = QPmR([], P, D, -1, -1, 1, 'verbose', true);

%% For comparison run QPmR V2
[R, Y] = QPmR_v1([], P, D, -1, -1, 1, 'verbose', true);