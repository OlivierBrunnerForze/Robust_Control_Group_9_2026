%[text] RGA computation of initial system
%%
G   = -FWT(:,1:2);
G_0 = freqresp(G, 0) %[output:83b7e628]
G_w = freqresp(G, 0.3 * 2 * pi) %[output:536151d0]

RGA_0 = G_0 .* transpose(inv(G_0)) %[output:0012856d]
RGA_w = G_w .* transpose(inv(G_w)) %[output:7b67f731]

%%
%[text] Compute poles    
%%
p = pole(G);
z = tzero(G);

pzmap(G) %[output:6c94c87e]
hold on; %[output:6c94c87e]

pzmap(G) %[output:6c94c87e]
hold on; %[output:6c94c87e]

%%
Gs = -FWT(1,1);
zs = zero(Gs);


figure; hold on; %[output:514df5a2]
plot(real(p),  imag(p),  'x', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'Poles'); %[output:514df5a2]
plot(real(z), imag(z), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'MIMO zeros'); %[output:514df5a2]
plot(real(zs), imag(zs), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'SISO zeros'); %[output:514df5a2]
xline(0, '--', 'HandleVisibility', 'off'); %[output:514df5a2]
yline(0, '--', 'HandleVisibility', 'off'); %[output:514df5a2]
grid on; legend('Location', 'best'); %[output:514df5a2]
xlabel('Real axis'); ylabel('Imaginary axis'); %[output:514df5a2]
title('Pole-Zero Map: MIMO & SISO'); %[output:514df5a2]

figure; hold on; %[output:8e7badd6]
plot(real(p),  imag(p),  'x', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'Poles'); %[output:8e7badd6]
plot(real(z), imag(z), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'MIMO zeros'); %[output:8e7badd6]
plot(real(zs), imag(zs), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'SISO zeros'); %[output:8e7badd6]
xline(0, '--', 'HandleVisibility', 'off'); %[output:8e7badd6]
yline(0, '--', 'HandleVisibility', 'off'); %[output:8e7badd6]
grid on; legend('Location', 'best'); %[output:8e7badd6]
xlabel('Real axis'); ylabel('Imaginary axis'); %[output:8e7badd6]
title('Pole-Zero Map: MIMO & SISO'); %[output:8e7badd6]

%%
    s  = tf('s');
    M  = 2.6;          
    A  = 1e-4;         
    wB = 0.3*2*pi;     
    
    Wp11 = (s/M + wB)/(s + wB*A) %[output:3cffd93c]

%%\
%%
Wp = [Wp11 0;
        0 0.1];

Wu22 = (6e-3*s^2 + 7e-4*s + 5e-5) / (s^2 + 14e-4*s + 1e-6);

Wu = [0.01 0;
        0 Wu22];

min_real_G = minreal(G);
min_real_Wp = minreal(Wp);
min_real_Wu = minreal(Wu);

ny = size(G, 1);  
nu = size(G, 2); 

P = [Wp,              -Wp*G;
       zeros(nu, ny),    Wu;
       eye(ny),         -G];

min_real_P = minreal(P); %[output:650477f0]
order(min_real_G) %[output:696e347d]
order(ss(min_real_Wp)) %[output:219a4916]
order(ss(min_real_Wu)) %[output:768f2749]
order(min_real_P) %[output:9ece095c]
size(min_real_P) %[output:17285e34]
[Ap, Bp, Cp, Dp] = ssdata(min_real_P);

%%
bodemag(Wp11, Wp(2,2)) %[output:57c1b296]
grid on %[output:57c1b296]
legend('Wp11', 'Wp22') %[output:57c1b296]


bodemag(Wu(1,1), Wu22) %[output:57c1b296]
grid on
legend('Wu11', 'Wu22') %[output:57c1b296]


figure; %[output:453e7f02]
bodemag(Wp11, Wp(2,2), Wu(1,1), Wu22); %[output:453e7f02]
grid on; %[output:453e7f02]
legend('W_{p,11}', 'W_{p,22}', 'W_{u,11}', 'W_{u,22}'); %[output:453e7f02]
title('Performance and control input weights'); %[output:453e7f02]

bodemag(Wu(1,1), Wu22) %[output:453e7f02] %[output:3db46fa9]
grid on %[output:3db46fa9]
legend('Wu11', 'Wu22') %[output:3db46fa9]


figure; %[output:2207eeb5]
bodemag(Wp11, Wp(2,2), Wu(1,1), Wu22); %[output:2207eeb5]
grid on; %[output:2207eeb5]
legend('W_{p,11}', 'W_{p,22}', 'W_{u,11}', 'W_{u,22}'); %[output:2207eeb5]
title('Performance and control input weights'); %[output:2207eeb5]

%%

[K, CL, gamma] = hinfsyn(min_real_P, ny, nu);
order(K) %[output:0208ec41]
order(min_real_P) %[output:9fc8a0df]


L = G*K;
F = (1 + L(1,1))*(1 + L(2,2)) - L(1,2)*L(2,1); %[output:6e590b4a]

figure %[output:9ce46238]
nyquist(F) %[output:9ce46238]
xlim([-5 5]) %[output:9ce46238]
ylim([-5 5]) %[output:9ce46238]
grid on %[output:9ce46238]

% zoom out
figure; theme(gcf, "light") %[output:81d17001]
nyquist(F) %[output:81d17001]
set(findall(gcf, 'Type', 'line'), 'LineWidth', 1.5)
hold on; %[output:81d17001]
xlim([-40 40]); ylim([-40 40]) %[output:81d17001]
%exportgraphics(gcf, 'C:\Users\jonat\OneDrive - Delft University of Technology\Documents\System & Control\Robust Control\Assignments\nyquist_zoom_out.png', 'Resolution', 300) %[output:9a1e3145]

% full view
figure; theme(gcf, "light") %[output:79d498ac]
nyquist(F) %[output:79d498ac]
hold on; %[output:79d498ac]
xlim([-400 18000]); ylim([-9000 9000]) %[output:79d498ac]
%exportgraphics(gcf, 'C:\Users\jonat\OneDrive - Delft University of Technology\Documents\System & Control\Robust Control\Assignments\nyquist_zoom_far_out.png', 'Resolution', 300) %[output:0559924c]

% full view(log radius)
figure('Position', [100 100 640 400]); theme(gcf, "light") %[output:1284be12]
Fw = squeeze(freqresp(F, logspace(-6,3,50000))); Fw = [conj(flipud(Fw)); Fw];
x = log10(1+abs(Fw)).*cos(angle(Fw)); y = log10(1+abs(Fw)).*sin(angle(Fw));
plot(x, y) %[output:1284be12]
set(findall(gcf, 'Type', 'line'), 'LineWidth', 1.5) %[output:1284be12]
hold on; plot(0, 0, 'kx', 'MarkerSize', 5, 'LineWidth', 1.5) %[output:1284be12]
xline(0, ':'); yline(0, ':') %[output:1284be12]
k = round(linspace(1, numel(x)-1, 8)); k = k(abs(Fw(k)) > 2);
dx = x(k+1)-x(k); dy = y(k+1)-y(k); n = hypot(dx, dy);
quiver(x(k), y(k), 0.25*dx./n, 0.25*dy./n, 0, 'Color', [0 0.447 0.741], 'LineWidth', 1.5, 'MaxHeadSize', 2) %[output:7a67110a] %[output:1284be12]
axis equal %[output:1284be12]
title('Generalized Nyquist Diagram of det(I + L(j\omega)) (logarithmic)'); xlabel('Real Axis'); ylabel('Imaginary Axis') %[output:7a67110a] %[output:1284be12]
%exportgraphics(gcf, 'C:\Users\jonat\OneDrive - Delft University of Technology\Documents\System & Control\Robust Control\Assignments\nyquist_zoom_far_out_log.png', 'Resolution', 300) %[output:7a67110a]

%%
wf = logspace(-4, 2, 2000);                       % frequency grid [rad/s]
Kh = ss(K);
Kh.InputName  = {'\omega_r','z'};
Kh.OutputName = {'\beta','\tau_e'};
figure('Name','Bode magnitude of K_hinf');
bodemag(Kh, wf); grid on;
title('Bode magnitude of the H_\infty controller K(j\omega)');

[gpk21, wpk21] = getPeakGain(K(2,1));   
fprintf('%.6g\n', wpk21)

peak_dB = zeros(2,2);
for i = 1:2
    for j = 1:2
        peak_dB(i,j) = mag2db(norm(K(i,j), inf));
    end
end
disp('Peak gain |K_ij| [dB]  (rows: beta, tau_e | columns: omega_r, z)');
disp(array2table(peak_dB, 'RowNames', {'beta','tau_e'}, ...
    'VariableNames', {'from_omega_r','from_z'}));

figure
nyquist(F)
xlim([-5 5])
ylim([-5 5])
grid on
%%
figure;
simWind(FWT, K, 'step');

%System's Transfer function
disp('The system transfer function:'); disp(tf(G))
