P=[1.5 0.2 0 20.1;1 0 -2.1 0;0 0 3.2 0;0 0 0 1.4]
D=[0;1.3;3.5;4.3]
region = []

%QPmR(region, P, D, -1, 0.01, 1, 'powerOrder', 'descending', 'verbose', true, 'maxGridSize', 16*1000*1000, 'searchMaxNodes', 25);

region = [-5,3,0,10];
[R, Y] = QPmRv1(region, P, D, -1, 0.01, 1);