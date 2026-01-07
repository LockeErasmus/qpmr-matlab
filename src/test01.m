x = linspace(0, 1, 5);
m = 2;
n = numel(x);

for idx = 0:(n^m - 1)
    % Convert linear index to base-n digits (0 to n-1)
    indices = mod(floor(idx ./ n.^(0:m-1)), n) + 1;
    point = x(indices)  % the m-dimensional point
end