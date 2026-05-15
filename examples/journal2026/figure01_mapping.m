%% This script generates the figure 1 - Mapping
clear all;
close all;

run journal2026_settings.m

%% Quasi-polynomial matrix-vector representation
D = [0.0, 1.5, 2.2, 4.3, 6.3];
P = [[2.1, 5,    0,   0.2, 1  ]
     [0,   -2.1, 0,   0,   0.5]
     [0,   0,    3.2, 0,   0.3]
     [0,   0,    1.2, 0,   0  ]
     [3,   0,    0,   0,   0  ]];

%% Run the algorithm
region = []; % original region was [-2, 7, 0, 9]
[R, Y] = QPmR(region, P, D, 'powerOrder', 'ascending', 'verbose', true);

%% Create custom mapping over selected region
region = [-5, 0.5, 0.1, 10];
region = [-1.5, 1.5, 0.2, 2.7]; % good one, but small as per Tomas
region = [-5.5, 3.5, 0.2, 2.7]; % view(45, 70); zlim([-2, 2]);
region = [-5.5, 3.5, -0.05, 2.7]; % view(45, 70); zlim([-2, 2]);
func = Y.function;
ds = 0.01;

% Create maps
bmin=region(1); bmax=region(2);
wmin=region(3); wmax=region(4);
beta = bmin:ds:bmax;
omega = wmin:ds:wmax;

% Map the quasipolynomial and obtain real 0-level contours
fval_grid = func(1j*omega(:) + beta);

%% Plot quasi-polynomial maps
fig = figure();
fig.Units = "points";
fig.Position = [0 0 col_width 125];

hold on;
box on;

C = contourc(beta, omega, real(fval_grid), [0, 0]);
k = 1;

while k < size(C,2)
    level = C(1,k);
    npts  = C(2,k);

    x_cont = C(1, k+1 : k+npts);
    y_cont = C(2, k+1 : k+npts);
    I_Rcontour_sing = sign(imag(func(x_cont + 1j*y_cont)));

    plot3(x_cont, y_cont, x_cont*0.0, 'b-');
    plot3(x_cont, y_cont, I_Rcontour_sing, 'r-');
    
    % find switches - omit duplicate handling, etc -> does not matter here
    idx = find(diff(I_Rcontour_sing) ~= 0);    
    scatter3(x_cont(idx), y_cont(idx), x_cont(idx)*0, 10, 'k', 'filled')
    k = k + npts + 1;
end

% plot rectangle
rectx = [region(1) region(2) region(2) region(1) region(1)];
recty = [region(3) region(3) region(4) region(4) region(3)];
rectz = ones(size(rectx));
plot3(rectx, recty, rectz*0, 'Color', [0.5 0.5 0.5], 'LineStyle', '--');

xl = xlabel('$\Re(s)$');
yl = ylabel('$\Im(s)$');
zlabel('$I_R|I_R|^{-1}$');

zlim([-5, 5]);
view(45, 45);

xlim([region(1), region(2)]);
ylim([region(3), region(4)]);
zlim([-2, 2])
view(45, 70);

xticklabels([])
yticklabels([])
zticklabels([])

exportgraphics(gcf, fullfile(generatedDir, 'mapping.pdf'), 'ContentType', 'vector');
