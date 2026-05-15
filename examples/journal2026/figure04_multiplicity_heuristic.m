%% This script generates the figure 4 - Multiplicity heuristic
clear all;
close all;

run journal2026_settings.m

%% Quasi-polynomial matrix-vector representation
% Option 1: m=2
P = [[1, 0, 0];
     [0, 2, 0];
     [0, 0, 1]]; % descending order of coefficients
D = [0, 1, 2];

% Option 2: m=3 (use this one, more interesting as degree is 3)
P = [[1. 0. 0. 0.]
     [0. 3. 0. 0.]
     [0. 0. 3. 0.]
     [0. 0. 0. 1.]];
D = [0 1 2 3];

%% Run the algorithm with multiplicity heuristic to test
region = [-5, 5, 0, 25]
[R, Y] = QPmR(region, P, D, -1, -1, 0, 'powerOrder', 'descending', 'verbose', true, ...
    'useMultiplicityHeuristic', true);
Y % Observe Y and .multiplicity specifically, expected to see [3, 3, ...]

%% Visualize around one zero (Article figure)

func = Y.function;
ds = 0.1047;
bmin=region(1); bmax=region(2);
wmin=region(3); wmax=region(4);
beta = bmin:ds:bmax;
omega = wmin:ds:wmax;

% Map the quasipolynomial and obtain real 0-level contours
fval_grid = func(1j*omega(:) + beta);

%% Plot: quasi-polynomial maps with clustering and roots
fig = figure();
fig.Units = "points";
fig.Position = [100 100 0.7*col_width 0.7*235];

hold on;
grid on;
box on;

C = contour(beta, omega, real(fval_grid), [0, 0], 'b');
CI = contour(beta, omega, imag(fval_grid), [0, 0], 'r');

k = 1;
s0 = -0.318185410766199 + 1.337154800200863i;
roots0 = [];
while k < size(C,2)
    level = C(1,k);
    npts  = C(2,k);

    x_cont = C(1, k+1 : k+npts);
    y_cont = C(2, k+1 : k+npts);
    I_Rcontour_sing = sign(imag(func(x_cont + 1j*y_cont)));
    
    % find switches - omit duplicate handling, etc -> does not matter here
    idx = find(diff(I_Rcontour_sing) ~= 0);
    plot(x_cont(idx), y_cont(idx), 'ko', ...
             'MarkerFaceColor', [0 0 0], 'MarkerSize', 5);
    
    if size(x_cont(idx), 2) == 1
    theta = linspace(0,2*pi,200);
    xc = x_cont(idx) + 2*ds*cos(theta);
    yc = y_cont(idx) + 2*ds*sin(theta);
    
    r0 = x_cont(idx) + y_cont(idx) * 1j;
    if abs(r0 - s0) <= 10*ds
        roots0 = [roots0, r0];
    end
    
    fill(xc, yc, [0.5 0.5 0.5], 'FaceAlpha',0.3, 'EdgeColor','none');    
    end
    k = k + npts + 1;
end

temp = roots0(1);
roots0(1) = roots0(2);
roots0(2) = temp;

r0_mean_re = mean(real(roots0));
r0_mean_im = mean(imag(roots0));
plot(r0_mean_re, r0_mean_im, 'kx', ...
             'MarkerFaceColor', [0 0 0], 'MarkerSize', 10);

xl = xlabel('$\Re(s)$');
yl = ylabel('$\Im(s)$');

xlim([-1., .3]);
ylim([0.7, 2.]);

exportgraphics(gcf, fullfile(generatedDir, 'multiplicity_heuristic.pdf'), 'ContentType', 'vector');
