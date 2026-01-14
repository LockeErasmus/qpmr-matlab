clear all;
close all;


kappa= 1.964;
k= -0.67036;
tau0 = 0.33;
tau1 = 0.33;

% --- Inputs (assume tau0, tau1, kappa, k are defined) ---
tau = tau0 + tau1;

r0 = -3 - 9^(1/3) + 3^(1/3);
s0 = r0 / tau - 1 / kappa;          % (6.10a)
omega = sqrt(-kappa * (s0^3 + 9/tau * s0^2 + 36/tau^2 * s0 + 60/tau^3));  % (6.10b)
xi = -3*s0/2/omega - 9/(2*omega*tau) - 1/(2*omega*kappa);                  % (6.10c)

beta0 = - (3*kappa*(s0^2 * tau^2 - 8*s0*tau + 20) * exp(s0*tau)) / (k * omega^2 * tau^3);  % (6.10d)
beta1 = (6*kappa*(s0*tau - 4) * exp(s0*tau)) / (k * omega^2 * tau^2);                     % (6.10e)
beta2 = (-3*kappa * exp(s0*tau)) / (k * omega^2 * tau);                                     % (6.10f)

% --- quasipolynomial as coefficients and delays ---
coefs = [ ...
    omega^2/kappa,        omega^2 + 2*omega*xi/kappa,      2*omega*xi + 1/kappa,   1; 
   -beta0*k*omega^2/kappa, -beta1*k*omega^2/kappa,       -beta2*k*omega^2/kappa, 0 ...
];

delays = [0, tau];
delays = delays(:);

%%
clc
region = [-7, 0, -5, 5];
QPmR(region, coefs, delays, -1, -1, 1, 'powerOrder', 'ascending', 'verbose', true, ...
    'useMultiplicityHeuristic', true, 'searchMaxNodes', 50, 'maxGridSize', 128*1e6)

%%
% region = [-200, 200, 0, 100];
% QPmRv1(region, coefs(:, end:-1:1), delays, -1, -1, 1)