%% Response stp function open loop
G = -FWT(1, 1);
K = tf(0);
simWind(FWT, K, 'step')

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
Ki = 0.01;
Kp = 5;
K = Kp + Ki/s;

L = G * K;

figure;
bode(L);
grid on;
title('L Bode Plot - SISO');
margin(L);

S = (1 + L)^-1;

figure;
bode(S);
grid on;
title('Sensitiviy Bode Plot - SISO');
margin(S);
dcgain(S)




% simWind(FWT, K, "step")
