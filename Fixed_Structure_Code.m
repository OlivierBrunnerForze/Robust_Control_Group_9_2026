clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat'); 
%% Fixed Structure MIMO Controller

s = tf('s');

% Weights (The same as used in section 1.2 and MIMO_mixed_sensitivity.m
M  = 2.6;          
A  = 1e-4;         
wB = 0.3*2*pi;     

Wp11 = (s/M + wB)/(s + wB*A);
Wp = [Wp11 0;
    0 0.1];
Wu22 = (6e-3*s^2 + 7e-4*s + 5e-5) / (s^2 + 14e-4*s + 1e-6);
Wu = [0.01 0;
    0 Wu22];

%% 1. Define tunable controller parameters

Kp1 = realp('Kp1', 1);
Ki1 = realp('Ki1', 1);
Kd1 = realp('Kd1', 1);
Tf1 = realp('Tf1', 1);      %time constant of derivative filter
Tf1.Minimum = 1e-4;         %Set minimum value for filter to prevent RHP pole
Kp2 = realp('Kp2', 1);

Kp3 = realp('Kp3', 1);              %Set up filter
b31 = realp('beta_31', 1);
b31.Minimum = 0;
b32 = realp('beta_32', 0.5);
b32.Minimum = 1e-4;

wn3     = realp('wn3', 0.2);        %Start at peak in Bode plot of K21 (section 1.2)
wn3.Minimum= 1e-4;   

Kp4 = realp('Kp4', 1);
Ki4 = realp('Ki4', 1);

%% 2. Define controller structure

C_struct1 = Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1);                                  %PID resembles Bode of K11 well
C_struct2 = Kp2;
% C_struct3 = Kp3;
C_struct3 = Kp3 * (s^2 + 2 * b31*wn3*s + wn3^2)/(s^2 + 2*b32*wn3*s + wn3^2);    %Filter to obtain peak
C_struct4 = Kp4 + Ki4/s;

% K_struct = [C_struct1, C_struct2;
%     C_struct3, C_struct4];
K_struct = [C_struct1, 0;                           %K12=K22=0 because input 2 barely effects output
    C_struct3, 0];


%% 3. Create generalized plant

% Performance weight Wp
Wp_con = Wp;
Wp_con.u = 'v';
Wp_con.y = 'z1';

% Control weight Wu
Wu_con = Wu;
Wu_con.u = 'u';
Wu_con.y = 'z2';

% Floating Wind Turbine model
G_con = -FWT(:,1:2);                           % [-] to match 1.2
G_con.u = 'u';
G_con.y = 'y_nom';

% Structured controller
K_con = K_struct;
K_con.u = 'v';
K_con.y = 'u';

% Summing junction
% Sum_con = sumblk('v = y_nom + w', 2);
Sum_con = sumblk('v = w - y_nom', 2);           %v = w - y_nom to match 1.2

% Generalized plant
P_con_hinf = connect(G_con, Wp_con, Wu_con, ...
    K_con, Sum_con, ...
    {'w'}, {'z1','z2'});

size(P_con_hinf)                                   %Sanity check: 2 inputs (w=2x1), 4 outputs (z1 & z2 are both 2×1)

% Sanity check whether signal routing and weighting is the same as used by
% hinfsyn
% Generate the generalized plant P and calculate optimal Hinf controller
P = connect(G_con, Wp_con, Wu_con, Sum_con, {'w','u'}, {'z1','z2','v'});
[K_hinf, ~, gam_hinf] = hinfsyn(minreal(P), 2, 2);

%close the loop with optimal controller
K_chk = K_hinf;  K_chk.u = 'v';  K_chk.y = 'u';
N_chk = connect(G_con, Wp_con, Wu_con, K_chk, Sum_con, {'w'}, {'z1','z2'});
fprintf('gamma hinfsyn: %.4f must equal norm(N) with K_hinf: %.4f\n', ...
    gam_hinf, norm(N_chk, inf));

%% 4. Structured controller synthesis
rng(0)                          % Setting rng=0 makes starts reproducible
opt = hinfstructOptions('Display', 'final', ...
    'RandomStart', 20);

% N_mimo_struct = hinfstruct(P_con_hinf, opt);
[N_mimo_struct, gam_struct, info] = hinfstruct(P_con_hinf, opt);
fprintf('gamma_struct = %.4f, gamma_opt = %.4f\n', gam_struct, gam_hinf);   %performance of controller vs optimal controller

%% 5. Extract optimized controller gains
%Parameters to reconstruct the controller
Kp1 = N_mimo_struct.Blocks.Kp1.Value;
Ki1 = N_mimo_struct.Blocks.Ki1.Value;
Kd1 = N_mimo_struct.Blocks.Kd1.Value;
Tf1 = N_mimo_struct.Blocks.Tf1.Value;

% Kp2 = N_mimo_struct.Blocks.Kp2.Value;
Kp3 = N_mimo_struct.Blocks.Kp3.Value;
b31 = N_mimo_struct.Blocks.beta_31.Value;
b32 = N_mimo_struct.Blocks.beta_32.Value;
wn3 = N_mimo_struct.Blocks.wn3.Value;

% Kp4 = N_mimo_struct.Blocks.Kp4.Value;
% Ki4 = N_mimo_struct.Blocks.Ki4.Value;

%% 6. Reconstruct optimized MIMO controller

% K_mimo_struct = [Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1), Kp2;
%     Kp3, Kp4 + Ki4/s];
% K_mimo_struct = [Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1), 0;
%     Kp3, 0];
K_mimo_struct = [Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1), 0;
    Kp3 * (s^2 + 2 * b31*wn3*s + wn3^2)/(s^2 + 2*b32*wn3*s + wn3^2), 0];        %Reconstructed controller
showBlockValue(N_mimo_struct)                            % tuned parameter values
K_mimo_struct_tf = minreal(tf(K_mimo_struct));            % readable form
disp('Controller TFs:');
disp(K_mimo_struct_tf);

%% 7. Quick checks
fprintf('Closed loop stable: %d\n', isstable(N_mimo_struct));
simWind(FWT, K_mimo_struct, 'step');   % Running the time-domain simulation