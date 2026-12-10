clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat');

s = tf('s');


%% 1. Define performance weights

M  = 2.6;
A  = 1e-4;
wB = 0.3*2*pi;

Wp11 = (s/M + wB)/(s + wB*A);

Wp = [Wp11 0;
      0    0.1];

Wu22 = (6e-3*s^2 + 7e-4*s + 5e-5) / ...
       (s^2 + 14e-4*s + 1e-6);

Wu = [0.01 0;
      0    Wu22];


%% 2. Define tunable controller parameters

% PID parameters
Kp1 = realp('Kp1', 1);
Ki1 = realp('Ki1', 1);
Kd1 = realp('Kd1', 1);

Tf1 = realp('Tf1', 1);
Tf1.Minimum = 1e-4;

% Inverse notch parameters
Kp3 = realp('Kp3', 1);

% Denominator damping
b32 = realp('beta_32', 0.5);
b32.Minimum = 1e-4;

% Difference between numerator and denominator damping
db3 = realp('delta_beta', 0.5);
db3.Minimum = 1e-4;

% Ensure numerator damping exceeds denominator damping
b31 = b32 + db3;

% Initial centre frequency of inverse notch
wn3 = realp('wn3', 0.2);
wn3.Minimum = 1e-4;


%% 3. Define fixed controller structure

% Filtered PID controller
C_PID = Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1);

% Inverse notch filter
C_notch = Kp3 * ...
    (s^2 + 2*b31*wn3*s + wn3^2) / ...
    (s^2 + 2*b32*wn3*s + wn3^2);

% Complete fixed-structure controller
K_struct = [C_PID,   0;
            C_notch, 0];


%% 4. Construct the generalized plant

% Performance weight
Wp_con = Wp;
Wp_con.u = 'v';
Wp_con.y = 'z1';

% Control weight
Wu_con = Wu;
Wu_con.u = 'u';
Wu_con.y = 'z2';

% Floating wind turbine
G_con = -FWT(:,1:2);
G_con.u = 'u';
G_con.y = 'y_nom';

% Summing junction
Sum_con = sumblk('v = w - y_nom', 2);

% Generalized plant
P = connect(G_con, Wp_con, Wu_con, Sum_con, ...
            {'w','u'}, {'z1','z2','v'});

P = minreal(P);


%% 5. Optimal H-infinity controller synthesis

[K_hinf, N_hinf, gam_hinf] = hinfsyn(P, 2, 2);

fprintf('\n========================================\n');
fprintf('Optimal H-infinity controller\n');
fprintf('========================================\n');

fprintf('Gamma = %.6f\n', gam_hinf);
fprintf('Controller order = %d\n', order(K_hinf));


%% 6. Fixed-structure controller synthesis

% Connect tunable controller
K_con = K_struct;
K_con.u = 'v';
K_con.y = 'u';

% Generalized closed-loop system
P_con_hinf = connect(G_con, Wp_con, Wu_con, ...
                     K_con, Sum_con, ...
                     {'w'}, {'z1','z2'});

% Optimization settings
opt = hinfstructOptions('Display', 'final', ...
                        'RandomStart', 20);

rng(0);

% Optimize fixed-structure controller
[N_fixed, gam_fixed, info_fixed] = ...
    hinfstruct(P_con_hinf, opt);


%% 7. Extract optimized controller parameters

blocks = N_fixed.Blocks;

% PID parameters
kp = blocks.Kp1.Value;
ki = blocks.Ki1.Value;
kd = blocks.Kd1.Value;
Tf = blocks.Tf1.Value;

% Inverse notch parameters
kn = blocks.Kp3.Value;
bp = blocks.beta_32.Value;
bz = bp + blocks.delta_beta.Value;
wn = blocks.wn3.Value;

% Reconstruct optimized PID controller
PID_opt = kp + ki/s + (kd*s)/(Tf*s + 1);

% Reconstruct optimized inverse notch filter
Notch_opt = kn * ...
    (s^2 + 2*bz*wn*s + wn^2) / ...
    (s^2 + 2*bp*wn*s + wn^2);

% Complete optimized controller
K_mimo_PID = [PID_opt,   0;
              Notch_opt, 0];

K_mimo_PID = minreal(ss(K_mimo_PID));

fprintf('\n========================================\n');
fprintf('Fixed-structure PID + inverse notch\n');
fprintf('========================================\n');

fprintf('Gamma = %.6f\n', gam_fixed);
fprintf('Controller order = %d\n', order(K_mimo_PID));

% Verify gamma using reconstructed controller
gam_check = norm(lft(P, K_mimo_PID), inf);

fprintf('Verified gamma = %.6f\n', gam_check);

% Print optimized parameters
fprintf('\nOptimized PID parameters:\n');
fprintf('Kp = %.6g\n', kp);
fprintf('Ki = %.6g\n', ki);
fprintf('Kd = %.6g\n', kd);
fprintf('Tf = %.6g\n', Tf);

fprintf('\nOptimized inverse notch parameters:\n');
fprintf('Kn = %.6g\n', kn);
fprintf('Numerator damping   = %.6g\n', bz);
fprintf('Denominator damping = %.6g\n', bp);
fprintf('Centre frequency    = %.6g rad/s\n', wn);

disp('Fixed-structure controller transfer functions:');
disp(tf(K_mimo_PID));


%% 8. Bode magnitude plot of fixed-structure controller
%% 8. Bode magnitude plot of fixed-structure controller

w = logspace(-4, 2, 2000);

figure('Name', 'Fixed-structure controller magnitude', ...
       'Color', 'w');

tl = tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

output_names = {'To: \beta', 'To: \tau_e'};

ax = gobjects(2,1);

for i = 1:2

    ax(i) = nexttile;

    % Calculate frequency response
    response = squeeze(freqresp(K_mimo_PID(i,1), w));

    magnitude_dB = 20*log10(abs(response));

    semilogx(w, magnitude_dB, 'LineWidth', 1);

    ylabel(output_names{i});

    grid on;
    box on;

    xlim([w(1), w(end)]);

    if i == 1
        title('From: \omega_r', 'FontWeight', 'normal');
        set(gca, 'XTickLabel', []);
    end

end

linkaxes(ax, 'x');

xlabel(tl, 'Frequency (rad/s)');
ylabel(tl, 'Magnitude (dB)');

sgtitle('Bode magnitude of the fixed-structure controller K(j\omega)');

%% 9. Construct closed-loop systems for simulation

controllers = {K_hinf, K_mimo_PID};

controller_names = {'MIMO mixed-sensitivity controller', ...
                    'Fixed-structure PID controller'};

CL_systems = cell(1,2);
stable_CL = false(2,1);

% Preserve internal states for stability verification
connect_opt = connectOptions('Simplify', false);

for i = 1:2

    % Physical plant including wind disturbance
    G_sim = FWT;

    G_sim.InputName  = {'beta','tau_e','V'};
    G_sim.OutputName = {'omega_r','z'};

    % Controller
    K_sim = controllers{i};

    K_sim.InputName  = {'omega_r','z'};
    K_sim.OutputName = {'beta','tau_e'};

    % Close loop using simWind sign convention
    CL_systems{i} = connect(G_sim, K_sim, ...
                           {'V'}, ...
                           {'omega_r','z','beta','tau_e'}, ...
                           connect_opt);

    % Check internal stability
    stable_CL(i) = isstable(CL_systems{i});

    fprintf('\n%s internally stable: %d\n', ...
            controller_names{i}, stable_CL(i));

end


%% 10. Wind disturbance step response

dt = 0.05;
t_end = 1600;

t = (0:dt:t_end)';

responses = cell(1,2);
steady_state = nan(4,2);

for i = 1:2

    if stable_CL(i)

        % Unit step disturbance on wind speed channel
        responses{i} = squeeze(step(CL_systems{i}, t));

        % Exact steady-state values for a unit step
        steady_state(:,i) = dcgain(CL_systems{i});

    else

        warning('%s is unstable.', controller_names{i});

        responses{i} = nan(length(t),4);

    end

end


%% 11. Check blade pitch units

% Read units from original FWT model
pitch_label = lower([FWT.InputName{1}, ' ', ...
                     FWT.InputUnit{1}]);

pitch_in_degrees = contains(pitch_label, 'deg');

if pitch_in_degrees

    % Model already uses degrees
    pitch_to_deg = 1;
    pitch_to_rad = pi/180;

else

    % Assume radians, as specified in assignment
    pitch_to_deg = 180/pi;
    pitch_to_rad = 1;

end


%% 12. Plot disturbance rejection comparison

figure('Name', 'Step response comparison', ...
       'Color', 'w', ...
       'Position', [100 100 1000 750]);

tiledlayout(4,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

y_labels = {'To: \omega_r (rad/s)', ...
            'To: z (m)', ...
            'To: \beta (deg)', ...
            'To: \tau_e (Nm)'};

colors = lines(2);

ax = gobjects(4,1);

for j = 1:4

    ax(j) = nexttile;

    hold on;

    for i = 1:2

        y_plot = responses{i}(:,j);

        % Display blade pitch in degrees
        if j == 3
            y_plot = y_plot * pitch_to_deg;
        end

        plot(t, y_plot, ...
            'Color', colors(i,:), ...
            'LineWidth', 1.0, ...
            'DisplayName', controller_names{i});

    end

    ylabel(y_labels{j});

    grid on;
    box on;

    xlim([0 t_end]);
    xticks(0:200:t_end);

    % Only show legend in first subplot
    if j == 1
        legend('Location','northeast');
    end

    % Only show time labels on bottom subplot
    if j < 4
        set(gca, 'XTickLabel', []);
    else
        xlabel('Time (seconds)');
    end

    hold off;

end

linkaxes(ax, 'x');

sgtitle({'Step response comparison', ...
         'From: V (m/s)'});


%% 13. Calculate performance metrics

settling_band = 0.01;

% Rows correspond to the nine performance metrics
% Columns correspond to H-infinity and fixed structure

metrics = nan(9,2);

for i = 1:2

    if ~stable_CL(i)
        continue;
    end

    Y = responses{i};
    Y_ss = steady_state(:,i);

    omega = Y(:,1);
    z     = Y(:,2);
    beta  = Y(:,3);
    tau_e = Y(:,4);


    % Generator speed settling time
    % Absolute band around equilibrium: +/- 0.01 rad/s

    outside_band = find(abs(omega) > settling_band);

    if abs(Y_ss(1)) > settling_band

        % Steady-state value lies outside required band
        settling_time = NaN;

    elseif isempty(outside_band)

        settling_time = 0;

    elseif outside_band(end) == length(t)

        % Response has not settled within simulation time
        settling_time = NaN;

    else

        % First time after the last violation of the band
        settling_time = t(outside_band(end) + 1);

    end


    % Generator speed metrics
    metrics(1,i) = settling_time;
    metrics(2,i) = max(abs(omega));
    metrics(3,i) = abs(Y_ss(1));

    % Tower displacement metrics
    metrics(4,i) = max(abs(z));
    metrics(5,i) = abs(Y_ss(2));

    % Blade pitch metrics, converted to radians
    metrics(6,i) = max(abs(beta)) * pitch_to_rad;
    metrics(7,i) = abs(Y_ss(3)) * pitch_to_rad;

    % Generator torque metrics
    metrics(8,i) = max(abs(tau_e));
    metrics(9,i) = abs(Y_ss(4));

end


%% 14. Performance comparison table

Metric = {
    'Omega settling time';
    'Omega peak';
    'Omega steady-state error';
    'Tower displacement peak';
    'Tower displacement steady-state error';
    'Blade pitch peak';
    'Blade pitch steady-state error';
    'Generator torque peak';
    'Generator torque steady-state error'
};

Unit = {
    's';
    'rad/s';
    'rad/s';
    'm';
    'm';
    'rad';
    'rad';
    'Nm';
    'Nm'
};

Comparison = table( ...
    Metric, ...
    metrics(:,1), ...
    metrics(:,2), ...
    Unit, ...
    'VariableNames', ...
    {'Metric','MIMO_MS','MIMO_PID','Unit'});

fprintf('\n========================================\n');
fprintf('Closed-loop performance comparison\n');
fprintf('========================================\n');

disp(Comparison);


%% 15. Controller synthesis comparison table

Synthesis_comparison = table( ...
    controller_names', ...
    [gam_hinf; gam_fixed], ...
    [order(K_hinf); order(K_mimo_PID)], ...
    stable_CL, ...
    'VariableNames', ...
    {'Controller','Gamma','Order','Stable'});

disp(Synthesis_comparison);