%% Response stp function open loop
G = -FWT(1, 1);

K = tf(0);
simWind(FWT, K, 'step');

%% 

G = -FWT(1, 1);
figure;
bode(G);
margin(G);
grid on;
title('Open-loop Bode Plot - SISO');
%% 
p = pole(G);
z = zero(G);

figure;
hold on;
plot(real(p), imag(p), 'x', 'MarkerSize', 10, ...
    'LineWidth', 1.5, 'DisplayName', 'Poles');
plot(real(z), imag(z), 'o', 'MarkerSize', 10, ...
    'LineWidth', 1.5, 'DisplayName', 'Zeros');
xline(0, '--', 'HandleVisibility', 'off');
yline(0, '--', 'HandleVisibility', 'off');
grid on;
legend('Location', 'best');
xlabel('Real Axis');
ylabel('Imaginary Axis');
title('Pole-Zero Map - SISO');
%% 
s = tf('s');
Ki = 1;
Kp = 0;
K = Kp + Ki/s;

L = G * K;
S = (1 + L)^-1;

figure;
bodemag(S,L);
grid on;
hold on;

yline(-3,'r--','-3 dB');
legend('S','L','Location','best');
title('Sensitivity and Loop Transfer Function - SISO');

figure;
bode(L);
grid on;
title('Bode plot - SISO');
%simWind(FWT, K, "step");
