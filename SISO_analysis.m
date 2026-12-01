clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat');  

%% Response stp function open loop
G = -FWT(1, 1);         % Pick transfer function for SISO (pitch, generator speed)

K = tf(0);
simWind(FWT, K, 'step');
H = tf(G);

disp('The system transfer function:')
disp(H)

%% 
figure;
opts = bodeoptions;
opts.Grid = 'on';
opts.PhaseMatching = 'on';
opts.PhaseMatchingFreq = 1e-3;   % Match phase at low frequency
opts.PhaseMatchingValue = 360;   % Match to 360 deg
bode(G, opts);
title('Open-loop Bode plot: -SISO');
%% 
% Poles and zeros, printed
p = pole(G);
z = zero(G);
damp(G)                          % natural frequency and damping of each pole
disp('Zeros:'); disp(z)
disp('RHP zeros:'); disp(z(real(z) > 0))

% Pole-zero map 
figure; hold on;
plot(real(p), imag(p), 'x', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'Poles');
plot(real(z), imag(z), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'Zeros');
xline(0, '--', 'HandleVisibility', 'off');
yline(0, '--', 'HandleVisibility', 'off');
grid on; legend('Location', 'best');
xlabel('Real axis'); ylabel('Imaginary axis');
title('Pole-zero map: -\beta \rightarrow \omega_r');
%%
[V, D] = eig(FWT.A);
lam = diag(D);
for k = 1:numel(lam)
    fprintf('lambda = %8.4f %+8.4fj   |v| = %s\n', real(lam(k)), imag(lam(k)), ...
        mat2str(abs(V(:,k)).'/max(abs(V(:,k))), 2));
end
% States: x1 = w_r, x2 = z1dot, x3 = z1 (tower), x4 = z2dot, x5 = z2 (platform)

%% integrator limits
G  = -FWT(1,1);          % SISO plant with the -1
s  = tf('s');
L1 = G/s;                % loop with Ki = 1

% Gain margin = critical Ki
[Gm, Pm, Wcg, Wcp] = margin(L1);
fprintf('Ki_max = %.3f at w180 = %.3f rad/s\n', Gm, Wcg);

% Check closed-loop poles for stability
for Ki = [1.7 1.7366 1.738 1.76 1.8]
    CL = feedback(Ki*L1, 1);
    fprintf('Ki = %.3f: max Re(pole) = %+.4f, stable = %d\n', ...
        Ki, max(real(pole(CL))), isstable(CL));
end
%Root locus to check poles-> zeros
figure; rlocus(L1); grid on;