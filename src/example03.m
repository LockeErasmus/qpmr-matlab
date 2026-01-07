clear all;
close all;

delays = [0.0, 1.5, 2.2, 4.3, 6.3];
coefs = [[2.1, 5, 0, 0.2, 1],
          [0, -2.1, 0, 0, 0.5],
          [0, 0, 3.2, 0, 0.3],
          [0, 0, 1.2, 0, 0,],
          [3, 0, 0, 0, 0]];

region = [-6, 2, 0, 200];
% region = [-20, 2, 0, 5000];
region = [];

region = [-9, 9, 0, 150];
region = [-10, 10, 0, 500]; % 87
region = [-8, 8, 0, 300]; % 87

z = QPmR(region, coefs, delays, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true, 'maxGridSize', 16*1000*1000);




%% Build string
% Extract real and imaginary parts
x = (real(z) - region(1)) / ( region(2) - region(1));
y = (imag(z) - region(3)) / ( region(4) - region(3));
str = '';
for k = 1:length(z)
    str = [str, sprintf('{%.5f/%.5f},', x(k), y(k))];
end
str