% Script for MATLAB performance comparison for TDS 2024 workshop presentation
% QPmR function from https://control.fs.cvut.cz/en/qpmr assumed to be imported
% as QPmRv2, QPmR function refers to V3

clear all;
close all;

%% Prepare test cases
% Example 1
test_01.coefs = [[1, 0];
                 [0, 1]];
test_01.delays = [0; 1];
test_01.regions = {
    [-10, 2, 0, 30], ... % - original region
    [-20, 2, 0, 200], ...
    [-40, 2, 0, 1000], ...

};
test_01.N = [10000, 10000, 1000];

% Example 2
test_02.N = [100, 50, 50];
test_02.delays = [24.99, 23.35, 19.9, 18.52, 13.32, 10.33, 8.52, 4.61, 0.0];
test_02.coefs = flip( ... # flip, such that it matches the order of powers
    [[51.7, 0,    0,     0,    0,    0,     0,   0,   0]
     [1.5,  -0.1, 0.04,  0.03, 0,    0,     0,   0,   0]
     [0,    0,    0,     0.5,  0,    0,     0,   0,   0]
     [0,    25.2, 0,     -0.9, 0.2,  0.15,  0,   0,   0]
     [7.2,  -1.4, 0,     0,    0.1,  0,     0.8, 0,   0]
     [0,    19.3, 2.1,   0,    -8.7, 0,     0,   0,   0]
     [0,    6.7,  0,     0,    0,    -1.1,  0,   1,   0]
     [29.1, 0,    0,     0,    0,    0,     0,   0,   0]
     [0,    -1.8, 0.001, 0,    0,    -12.8, 0,   1.7, 0.2]], ...
    2 ...
);
test_02.regions = {
    [-2.25, 3, 0, 20], ...
    [-4.5, 3, 0, 100], ... % - original region
    [-9, 3, 0, 200], ...
};

% Example 3
test_03.N = [10000, 1000, 1000];
test_03.delays = [0.0, 1.5, 2.2, 4.3, 6.3];
test_03.coefs = flip(...
    [[2.1, 5,    0,   0.2, 1  ]
     [0,   -2.1, 0,   0,   0.5]
     [0,   0,    3.2, 0,   0.3]
     [0,   0,    1.2, 0,   0  ]
     [3,   0,    0,   0,   0  ]], ...
    2 ...
);
test_03.regions = {
    [-2, 7, 0, 9], ... % - original region
    [-10, 7, 0, 100], ...
    [-20, 20, 0, 200], ...

};


test_01.N = [2,2,2];
test_02.N = [2,2,2];
test_03.N = [2,2,2];

tests = {test_01, test_02, test_03};

%% Run the testcases

for test_case_ix = 1:1:length(tests)
    test_case = tests{test_case_ix};
    coefs = test_case.coefs;
    delays = test_case.delays;
    
    fprintf('TEST CASE %d\n', test_case_ix);
    fprintf('========\n');
    
    fprintf('P:\n');
    disp(coefs);
    
    fprintf('D:\n');
    disp(delays);
    
    for region_ix=1:1:length(test_case.regions)
        region = test_case.regions{region_ix};
        N = test_case.N(region_ix);
        fprintf('N= %d, region:\n', N);
        disp(region);
    
        time_vector = zeros(1,N);
    
        for i=1:N
            tstart = tic;
            [R, Y] = QPmR(region, coefs, delays);
            telapsed = toc(tstart);
            time_vector(i) = telapsed;
        end
    
        time_v3 = mean(time_vector(2:end));
        std_v3 = std(time_vector(2:end));
    
        for i=1:N
            tstart = tic;
            [R1, Y] = QPmRv2(region, coefs, delays);
            telapsed = toc(tstart);
            time_vector(i) = telapsed;
        end
        
        time_v2 = mean(time_vector(2:end));
        std_v2 = std(time_vector(2:end));
        
        % lets print in [ms]
        fprintf('    QPmR V3 (new) Nroots= %d Time [ms]: %d \\pm %d \n', length(R), round(time_v3*1000), round(std_v3*1000));
        fprintf('    QPmR V2 (old) Nroots= %d Time [ms]: %d \\pm %d \n', length(R1), round(time_v2*1000), round(std_v2*1000));
    end
end
