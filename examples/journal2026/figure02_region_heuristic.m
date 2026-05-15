%% This script generates the figure 2 - Region heuristic
clear all;
close all;

run journal2026_settings.m

%% Definition of quasi-polynomial
D = [0.0, 1.5, 2.2, 4.3, 6.3];
P = [[2.1, 5,    0,   0.2, 1  ]
     [0,   -2.1, 0,   0,   0.5]
     [0,   0,    3.2, 0,   0.3]
     [0,   0,    1.2, 0,   0  ]
     [3,   0,    0,   0,   0  ]];

%% First, run via region heuristic
region = []; % empty region definition triggers region heuristic
[R, Y] = QPmR(region, P, D, -1, -1, 0, 'powerOrder', 'ascending', 'verbose', true);

%% Unpack meta results to obtain plot
region = Y.region;
leafs = Y.solved_leafs;
segments = Y.ctx('segments');
neutral_segment = segments(end);

%% Calculate Spectral Envelope
% Prepare fine grid for predictor
theta_grid = 0:0.05:2*pi;
s_abs_bound = [];

segments = Y.ctx('segments');

H1 = neutral_segment.diff_coefs(2);
H2 = neutral_segment.diff_coefs(3);
tau1 = neutral_segment.diff_delays(2);
tau2 = neutral_segment.diff_delays(3);

spectral_norms = zeros(size(D));
spectral_norms(1) = norm( compan(flip(P(1, :))) ); % spectral norm of A_0
for j=2:length(D)
    P(j,:)
    spectral_norms(j) = norm(flip(P(j,:))); % for A_i other then A_0 -> euclidean norm of vector of coefs
end

envelope_x = region(1) : 0.001 : region(2);
envelope_y = [];
for s_re = envelope_x
    MM = abs(H1 * exp(1j * theta_grid) * exp(-s_re * tau1) + H2 * transpose( exp(1j * theta_grid) * exp(-s_re * tau2)) + 1);
    coef = min(MM(:));
    retarded_part = sum(spectral_norms.*exp(-s_re * D));
    if coef <= 0.00001 % TODO: maybe better solution that this safeguard?
        envelope_y = [envelope_y, -1];
    else
        abs_s_max = real(1/coef * retarded_part);
        s_im = real(sqrt(abs_s_max^2 - s_re^2));
        envelope_y = [envelope_y, s_im];
    end
end

%% Slightly extended region for showing all crossings, etc
region_width = region(2) - region(1);
region_height = region(4) - region(3);
extended_region = [region(1) - 0.1 * region_width, region(2) + 0.1 * region_width, region(3) - 0.1 * region_height, region(4) + 0.1 * region_height];

R = QPmR(extended_region, P, D, -1, -1, 0, 'powerOrder', 'ascending', 'verbose', true);

%% Plot figure

fig = figure();
fig.Units = "points";
fig.Position = [0 0 col_width small_height];
hold on;
grid on;
box on;

% Plot roots as black dots
plot(real(R), imag(R), 'ko', 'MarkerFaceColor', [0 0 0], 'MarkerSize', 2);
plot(real(R), -imag(R), 'ko', 'MarkerFaceColor', [0 0 0], 'MarkerSize', 2);

% Plot asymptotic exponentials and crossings of those with omega_max
omega_min = Y.region(3);
omega_max = Y.region(4);
asymptotes_crossings_x = [];
asymptotes_crossings_y = [];
im_vec = linspace(0.01, 2*region(4), 1000);
for j = 1:length(segments)
    if any(strcmp(segments(j).type, {'retarded', 'advanced'}))
        segments(j)
        w = segments(j).unique_abs_w;
        mu = segments(j).mu;
        for i=1:length(w)
            plot( -mu * log(im_vec ./ w(i) ), im_vec, 'r');
            plot( -mu * log(im_vec ./ w(i) ), -im_vec, 'r');
            asymptotes_crossings_x = [asymptotes_crossings_x, -mu * log( omega_max/ w(i) )];
            asymptotes_crossings_y = [asymptotes_crossings_y, omega_max];
        end
    else % neutral -> plot bounds for vertical strip
        neutral_segment = segments(j);
    end
end
plot(asymptotes_crossings_x, asymptotes_crossings_y, 'ro', 'MarkerFaceColor', 'red', 'MarkerSize', 5);

% Plot spectral envelope and its corrsing with omega_min=0
envelope_color = [0.1 0.6 0.2];
plot(envelope_x, envelope_y, 'Color', envelope_color, 'LineWidth', 1);
plot(envelope_x, -envelope_y, 'Color', envelope_color, 'LineWidth', 1);
plot([region(2)], [0], 'o', 'Color', envelope_color, 'MarkerFaceColor', envelope_color ,'MarkerSize', 5);

% Plot region obtained via heuristic as rectangle
rectangle('Position', [region(1) region(3) region_width region_height], 'EdgeColor', 'k', 'LineWidth', 1)

% Plot bounds of neutral vertical strip
xline(neutral_segment.upper_bound, 'b');
xline(neutral_segment.lower_bound, 'b');

% Additional plot settings
xlabel('$\Re(s)$', 'interpreter', 'latex');
ylabel('$\Im(s)$', 'interpreter', 'latex');
xlim(extended_region(1:2));
ylim(extended_region(3:4));

% Export figure
exportgraphics(gcf, fullfile(generatedDir, 'region_heuristic.pdf'), 'ContentType', 'vector');
