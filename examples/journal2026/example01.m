%% This script solves Example 01 and generates Figures 5, 6 and 7
clear all;
close all;

run journal2026_settings.m

%% Quasi-polynomial matrix-vector representation
P = [[1, 0];
     [1, 1];
     [0, 1]]; % descending order of coefficients
D = [0, 1, 2];

%% Run the algorithm
[R, Y] = QPmR([], P, D, 'verbose', true);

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
fig.Position = [0 0 252 88.2000];
hold on;
grid on;
% box on;

plot(alphas(mask), degrees(mask), 'b');
scatter(alphas, degrees, 15, 'MarkerFaceColor', 'b', ...
                             'MarkerEdgeColor', 'b', ...
                             'LineWidth', 0.5);
xlabel('$\vartheta_i$');
ylabel('$m_i$');

exportgraphics(gcf, fullfile(generatedDir, 'example_00_spectrum_distribution_diagram.pdf'), 'ContentType', 'vector');

%% Plot: roots, exponential asymptotes and neutral strip bounds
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

axis(region)

ax = gca;
ax.Units = 'points';
ax.Position = [40, 35, 190, 190]; 
ax.PositionConstraint = 'innerposition';

exportgraphics(gcf, fullfile(generatedDir, 'example_00_roots.pdf'), 'ContentType', 'vector');

%% Plot Quasi-polynomial maps
fig = figure();
fig.Units = "points";
fig.Position = [0 0 col_width 235];

hold on;
grid on;
box on;

[Ci,Hi]=contour(beta,omega, imag(fval_grid), [0, 0], 'r-');
hold on;
[Cr,Hr]=contour(beta,omega, real(fval_grid), [0, 0], 'b-');
plot(real(R), imag(R), 'ko', 'MarkerFaceColor', [0 0 0], 'MarkerSize', 2);

xlabel('$\Re(s)$', 'interpreter', 'latex');
ylabel('$\Im(s)$', 'interpreter', 'latex');

axis([-4, 1, 0, 31]); % automatic region heuristic aims at 100 zeros -> to see maps, smaller region is needed or its mess

ax = gca;
ax.TickLabelInterpreter = 'latex';
ax.Units = 'points';
ax.Position = [40, 35, 190, 190];
ax.PositionConstraint = 'innerposition';

exportgraphics(gcf, fullfile(generatedDir, 'example_00_maps.pdf'), 'ContentType', 'vector');
