%% Siso controller
G  = minreal(-FWT(1, 1));  r

figure;
simWind(FWT, K, 'step');

%System's Transfer function
disp('The system transfer function:'); disp(tf(G))