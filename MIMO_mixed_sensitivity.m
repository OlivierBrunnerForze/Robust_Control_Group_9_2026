%[text] RGA computation of initial system
%%
G   = -FWT(:,1:2); %[output:9800adf3]
G_0 = freqresp(G, 0)
G_w = freqresp(G, 0.3 * 2 * pi)

RGA_0 = G_0 .* transpose(inv(G_0))
RGA_w = G_w .* transpose(inv(G_w))

%%
%[text] Compute poles    
%%
p = pole(G);
z = tzero(G);

pzmap(G)
hold on;

pzmap(G)
hold on;

%%
Gs = -FWT(1,1);
zs = zero(Gs);


figure; hold on;
plot(real(p),  imag(p),  'x', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'Poles');
plot(real(z), imag(z), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'MIMO zeros');
plot(real(zs), imag(zs), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'SISO zeros');
xline(0, '--', 'HandleVisibility', 'off');
yline(0, '--', 'HandleVisibility', 'off');
grid on; legend('Location', 'best');
xlabel('Real axis'); ylabel('Imaginary axis');
title('Pole-Zero Map: MIMO & SISO');

figure; hold on;
plot(real(p),  imag(p),  'x', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'Poles');
plot(real(z), imag(z), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'MIMO zeros');
plot(real(zs), imag(zs), 'o', 'MarkerSize', 10, 'LineWidth', 1.5, 'DisplayName', 'SISO zeros');
xline(0, '--', 'HandleVisibility', 'off');
yline(0, '--', 'HandleVisibility', 'off');
grid on; legend('Location', 'best');
xlabel('Real axis'); ylabel('Imaginary axis');
title('Pole-Zero Map: MIMO & SISO');

%%
    s  = tf('s');
    M  = 2.6;          
    A  = 1e-4;         
    wB = 0.3*2*pi;     
    
    Wp11 = (s/M + wB)/(s + wB*A)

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

min_real_P = minreal(P);
order(min_real_G)
order(ss(min_real_Wp))
order(ss(min_real_Wu))
order(min_real_P)
size(min_real_P)
[Ap, Bp, Cp, Dp] = ssdata(min_real_P);

%%
bodemag(Wp11, Wp(2,2))
grid on
legend('Wp11', 'Wp22')


bodemag(Wu(1,1), Wu22)
grid on
legend('Wu11', 'Wu22')


figure;
bodemag(Wp11, Wp(2,2), Wu(1,1), Wu22);
grid on;
legend('W_{p,11}', 'W_{p,22}', 'W_{u,11}', 'W_{u,22}');
title('Performance and control input weights');

bodemag(Wu(1,1), Wu22)
grid on
legend('Wu11', 'Wu22')


figure;
bodemag(Wp11, Wp(2,2), Wu(1,1), Wu22);
grid on;
legend('W_{p,11}', 'W_{p,22}', 'W_{u,11}', 'W_{u,22}');
title('Performance and control input weights');

%%

[K, CL, gamma] = hinfsyn(min_real_P, ny, nu);
order(K)
order(min_real_P)


L = G*K;
F = (1 + L(1,1))*(1 + L(2,2)) - L(1,2)*L(2,1);

figure
nyquist(F)
xlim([-5 5])
ylim([-5 5])
grid on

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


%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"onright","rightPanelPercent":34.4}
%---
%[output:9800adf3]
%   data: {"dataType":"error","outputData":{"errorType":"runtime","text":"Unrecognized function or variable 'FWT'."}}
%---
