clear all;
close all;


P = [[0, 1];
     [1, 0]];
D = [0; 1];
region = [-10, 2, 0, 30];
region = [];

QPmR(region, P, D, -1, 0.02, 1, 'powerOrder', 'ascending', 'verbose', true)