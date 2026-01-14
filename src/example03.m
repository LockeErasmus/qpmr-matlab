clear all;
close all;

% definition of quasi-polynomial
% IMPORTANT: I prefer ascending order of coefficients, i.e. coefs(1,1)
% corresponds to first polynomial coefficient associated with s^0
delays = [0.0, 1.5, 2.2, 4.3, 6.3];
coefs = [[2.1, 5,    0,   0.2, 1  ]
         [0,   -2.1, 0,   0,   0.5]
         [0,   0,    3.2, 0,   0.3]
         [0,   0,    1.2, 0,   0  ]
         [3,   0,    0,   0,   0  ]];

%% First, run via region heuristic
region = []; % empty region definition triggers region heuristic
[R, Y] = QPmR(region, coefs, delays, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true);


%% Manualy select region and maxGridSize on which "nice" solution tree is obtained for demonstrative purposes
region = [-8, 8, 0, 300]; % 87
z = QPmR(region, coefs, delays, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true, 'maxGridSize', 16*1000*1000);

% Extract real and imaginary parts and build string directly used in tikz scheme in article
x = (real(z) - region(1)) / ( region(2) - region(1));
y = (imag(z) - region(3)) / ( region(4) - region(3));
str = '';
for k = 1:length(z)
   str = [str, sprintf('{%.5f/%.5f},', x(k), y(k))];
end