%% This script solves Example 02 and generates Figures 8 and 9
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
[R, Y] = QPmR(region, P, D, -1, -1, 0, 'powerOrder', 'ascending', 'verbose', true);

%% Plots for the 2025 Journal article
% Unpack results
region = Y.region;
func = Y.function;
ds = 0.1; % note that now each node can have different ds, for ploting I select such ds that maps are "nice"
segments = Y.ctx('segments');

alphas = Y.ctx('alphas');
degrees = Y.ctx('degrees');
mask = Y.ctx('mask');

% Create maps -> separate function ??
bmin=region(1)-3*ds; bmax=region(2)+3*ds; % expand real bounds
wmin=region(3)-3*ds; wmax=region(4)+3*ds; % expand imag bounds
beta = bmin:ds:bmax;
omega = wmin:ds:wmax;

% Map the quasipolynomial and obtain real 0-level contours
fval_grid = func(1j*omega(:) + beta);

%% Plot: Delay distribution diagram
fig = figure();
fig.Units = "points";
fig.Position = [0 0 col_width 88.2000];

hold on;
grid on;

plot(alphas(mask), degrees(mask), 'b');
scatter(alphas, degrees, 15, 'MarkerFaceColor', 'b', ...
                             'MarkerEdgeColor', 'b', ...
                             'LineWidth', 0.5);
xlabel('$\vartheta_i$');
ylabel('$m_i$');

exportgraphics(gcf, fullfile(generatedDir, 'example_01_spectrum_distribution_diagram.pdf'), 'ContentType', 'vector');

%% Plot: roots, chains and neutral strip bounds
fig = figure();
fig.Units = "points";
fig.Position = [0 0 col_width 235];

hold on;
grid on;
box on;

im_vec = linspace(0.01, region(4), 1000);
for j = 1:length(segments)
    if any(strcmp(segments(j).type, {'retarded', 'advanced'}))
        segments(j)
        w = segments(j).unique_abs_w;
        mu = segments(j).mu;
        for i=1:length(w)
            plot( -mu * log(im_vec ./ w(i) ), im_vec, 'r');
        end
    else % neutral -> plot bounds for vertical strip
        xline(segments(j).upper_bound, 'b');
        xline(segments(j).lower_bound, 'b');
    end
end
plot(real(R), imag(R), 'ko', 'MarkerFaceColor', [0 0 0], 'MarkerSize', 2);
xlabel('$\Re(s)$');
ylabel('$\Im(s)$');

axis([region(1), 2, region(3), region(4)])

ax = gca;
ax.Units = 'points';
ax.Position = [40, 35, 190, 190]; 
ax.PositionConstraint = 'innerposition';

exportgraphics(gcf, fullfile(generatedDir, 'example_01_roots.pdf'), 'ContentType', 'vector');
