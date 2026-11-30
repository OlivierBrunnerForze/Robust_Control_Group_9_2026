clear; close all; clc;
load('Assignment_Data_SC42145_2026.mat');   
G  = minreal(-FWT(1, 1));   % SISO plant: beta -> omega_r
Gd = minreal( FWT(1, 3));   % wind disturbance
s  = tf('s');

%% 1) Sweep Ki and Kp
%Kp      = 0;
%Kp_list = [0 0.5 1 1.5 2 2.5];
% Kp_list = [0 1 2 3 4 6 8];
Kp_list = [5 5.2 5.4 5.5 5.6 5.8 6];
%Ki_list = 0;          %First tune P gain, then I
%Ki_list = [0.05 0.2 0.4 0.6 0.8 1.0]; 
% Ki_list = [0.3 0.4 0.5 0.6 0.7 0.8];
Ki_list = [0.55 0.6 0.65 0.7 0.75 0.8 0.85];
band    = 0.01;                          % settling band 
Ms_max  = 2;                             % robustness limit from lecture
t       = (0:0.05:400).';
w       = logspace(-3, 2, 4000);

m = numel(Kp_list);
n = numel(Ki_list);
% One row per Kp, one column per Ki -> results are kept for every combination
ts = nan(m,n); Ms = ts; Mt = ts; wc = ts; PM = ts; wB = ts;
stab = false(m,n);                       % system is stable and Ms <= 2

for j = 1:m
    for k = 1:n
        K = Kp_list(j) + Ki_list(k)/s;
        %K = Kp + Ki_list(k)/s;
        L = G*K;
        S = feedback(1, L);                  % = 1/(1+L), minimal realisation
        T = feedback(L, 1);                  % = L/(1+L)
        if ~isstable(S), continue; end

        Ms(j,k) = getPeakGain(S);
        if Ms(j,k) > Ms_max
            fprintf('Kp = %.2f: stopped at Ki = %.3f (Ms = %.2f > %.1f)\n', ...
                Kp_list(j), Ki_list(k), Ms(j,k), Ms_max);
            break                        % leave Ki loop
        end
        stab(j,k) = true;

        Mt(j,k) = getPeakGain(T);
        magS  = squeeze(abs(freqresp(S, w)));
        iB    = find(magS >= 1/sqrt(2), 1, 'first');   % |S| crosses -3 dB
        if ~isempty(iB), wB(j,k) = w(iB); end

        am = allmargin(L);                   % |L| can cross 0 dB more than once
        if ~isempty(am.PMFrequency)
            [wc(j,k), i] = min(am.PMFrequency);
            PM(j,k) = am.PhaseMargin(i);
        end

        y   = lsim(minreal(S*Gd, [], false), ones(size(t)), t);  % 1 m/s wind step
        idx = find(abs(y) > band, 1, 'last');
        if isempty(idx),        ts(j,k) = 0;
        elseif idx == numel(t), ts(j,k) = Inf;
        else,                   ts(j,k) = t(idx+1);
        end
    end    
end
% for k = 1:n
%     K = Kp + Ki_list(k)/s;
%     L = G*K;
%     S = feedback(1, L);                  % = 1/(1+L), minimal realisation
%     T = feedback(L, 1);                  % = L/(1+L)
%     stab(k) = isstable(S);
%     if ~stab(k), continue; end
% 
%     Ms(k) = getPeakGain(S);
%     if Ms(k) > 2
%         fprintf('Stopped at Ki = %.3f: Ms = %.2f > 2\n', Ki_list(k), Ms(k));
%         stab(k) = false;   % so later plots/overlays skip this Ki
%         break              % leave the for-loop
%     end
%     Mt(k) = getPeakGain(T);
%     magS  = squeeze(abs(freqresp(S, w)));
%     iB    = find(magS >= 1/sqrt(2), 1, 'first');   % |S| crosses -3 dB
%     if ~isempty(iB), wB(k) = w(iB); end
% 
%     am = allmargin(L);                   % |L| can cross 0 dB more than once
%     if ~isempty(am.PMFrequency)
%         [wc(k), i] = min(am.PMFrequency);
%         PM(k) = am.PhaseMargin(i);
%     end
% 
%     y   = lsim(minreal(S*Gd, [], false), ones(size(t)), t);  % 1 m/s wind step
%     idx = find(abs(y) > band, 1, 'last');
%     if isempty(idx),        ts(k) = 0;
%     elseif idx == numel(t), ts(k) = Inf;
%     else,                   ts(k) = t(idx+1);
%     end
% end

% disp(table(Ki_list(:), stab, wc, PM, Ms, Mt, wB, ts, ...
%     'VariableNames', {'Ki','stable','wc','PM_deg','Ms','Mt','wB','ts_s'}))

% figure('Name','Ki sweep');
% tiledlayout(3,1)
% nexttile; plot(Ki_list, ts, 'o-'); grid on; ylabel('t_s (s)'); title('K_i sweep')
% nexttile; plot(Ki_list, Ms, 'o-'); grid on; ylabel('M_s'); yline(2, 'r--', 'M_s = 2')
% nexttile; plot(Ki_list, wc, 'o-'); grid on; ylabel('\omega_c (rad/s)')
% yline(0.2, 'r--', 'RHP zeros'); xlabel('K_i')

% Table: one row per (Kp, Ki) combination
[KI, KP] = meshgrid(Ki_list, Kp_list);   % same m x n layout as the results
res = table(KP(:), KI(:), stab(:), wc(:), PM(:), Ms(:), Mt(:), wB(:), ts(:), ...
    'VariableNames', {'Kp','Ki','ok','wc','PM_deg','Ms','Mt','wB','ts_s'});
disp(sortrows(res(res.ok,:), 'ts_s'))    % valid designs, fastest first

% Metrics vs Ki, one line per Kp
lgKp = compose('K_p = %.2f', Kp_list);
figure('Name','Kp-Ki sweep');
tiledlayout(3,1)
nexttile; plot(Ki_list, ts.', 'o-'); grid on; ylabel('t_s (s)'); title('K_p / K_i sweep')
legend(lgKp, 'Location','bestoutside')
nexttile; plot(Ki_list, Ms.', 'o-'); grid on; ylabel('M_s'); yline(Ms_max, 'r--', 'M_s limit')
nexttile; plot(Ki_list, wc.', 'o-'); grid on; ylabel('\omega_c (rad/s)')
yline(0.2, 'r--', 'RHP zeros'); xlabel('K_i')

%% 2) Overlay |S| and the wind response: one tile per Kp, one line per Ki
figure('Name','|S| per Kp');       tlS = tiledlayout('flow');
figure('Name','Wind step per Kp'); tlY = tiledlayout('flow');
for j = 1:m
    ks = find(stab(j,:));
    if isempty(ks), continue; end
    axS = nexttile(tlS); hold(axS, 'on'); grid(axS, 'on');
    axY = nexttile(tlY); hold(axY, 'on'); grid(axY, 'on');
    for k = ks
        K = Kp_list(j) + Ki_list(k)/s;
        S = feedback(1, G*K);
        magS = squeeze(abs(freqresp(S, w)));
        semilogx(axS, w, 20*log10(magS));
        y = lsim(minreal(S*Gd, [], false), ones(size(t)), t);
        plot(axY, t, y);
    end
    lg = compose('K_i = %.2f', Ki_list(ks));
    set(axS, 'XScale', 'log'); yline(axS, -3, 'r--');
    title(axS, sprintf('|S|, K_p = %.2f', Kp_list(j)));
    xlabel(axS, '\omega (rad/s)'); ylabel(axS, 'dB'); legend(axS, lg, 'Location','best')
    yline(axY, band, 'k--'); yline(axY, -band, 'k--');
    title(axY, sprintf('\\omega_r after 1 m/s wind step, K_p = %.2f', Kp_list(j)));
    xlabel(axY, 'Time (s)'); ylabel(axY, '\omega_r (rad/s)'); legend(axY, lg, 'Location','best')
end

%% 3) Detailed plots for one (Kp, Ki) combination
% Default: fastest valid design from the sweep. Overwrite to pick your own.
tsValid = ts;  tsValid(~stab) = Inf;
[~, iBest] = min(tsValid(:));
[jBest, kBest] = ind2sub(size(ts), iBest);
Kp = Kp_list(jBest);
Ki = Ki_list(kBest);
% Kp = 1; Ki = 0.4;                      % <-- uncomment to choose manually

K  = Kp + Ki/s;
L  = G*K;  S = feedback(1, L);  T = feedback(L, 1);
fprintf('\nChosen Kp = %.2f, Ki = %.2f, stable = %d, Ms = %.2f\n', ...
    Kp, Ki, isstable(S), getPeakGain(S));

figure;
bodemag(S, L, T, w); grid on; hold on
yline(-3, 'r--', '-3 dB');
legend('S', 'L', 'T', 'Location', 'best');
title(sprintf('S, L and T - K_p = %.2f, K_i = %.2f', Kp, Ki));

% figure;
% bode(L, w); grid on; title('Bode plot of L - SISO');
% allmargin(L)                             % prints all crossovers and margins

% --- Bode of L: shape and margins --------------------------------------
% Settling time  <-> crossover wc (higher = faster) and PM (low PM = ringing)
% No ss error    <-> |L| -> inf at low frequency (-20 dB/dec from the I-action)
figure;
margin(L); grid on                       % marks ONE crossover; see allmargin
title('Bode plot of L with margins');
am = allmargin(L);                        % ALL crossovers and margins

% --- Nyquist of L: stability and robustness ----------------------------
% No encirclement of -1 (open loop is stable) -> closed loop stable.
% Closest distance to -1 equals 1/Ms: the red circle must not be crossed.
Ms_chosen = getPeakGain(S);
figure;
nyquist(L, w); hold on; grid on
th = linspace(0, 2*pi, 200);
plot(-1 + cos(th)/Ms_chosen, sin(th)/Ms_chosen, 'r--');
plot(-1, 0, 'r+', 'MarkerSize', 10, 'LineWidth', 1.5);
axis([-3 1.5 -2.5 2.5])                  % zoom in around -1
title(sprintf('Nyquist of L (circle radius 1/M_s = %.2f)', 1/Ms_chosen));

% --- Requirement checks -------------------------------------------------
% 1) No steady-state error: S(0) = 0 (integrator), and the final value of
%    the wind step response is 0.
y   = lsim(minreal(S*Gd, [], false), ones(size(t)), t);
idx = find(abs(y) > band, 1, 'last');
fprintf('S(0) = %.2e  ->  steady-state error for 1 m/s wind step = %.2e rad/s\n', ...
    dcgain(S), dcgain(S*Gd));
fprintf('omega_r at t = %g s: %.2e rad/s\n', t(end), y(end));
% 2) Small settling time: time to stay within +-band
fprintf('Settling time (+-%.2f rad/s): %.1f s\n', band, t(min(idx+1, numel(t))));

figure;
simWind(FWT, K, 'step');

disp('The system transfer function:'); disp(tf(G))

% %% 2) Overlay S and the wind response for all stable Ki values
% figure('Name','S for all Ki'); hold on
% figure('Name','Wind step for all Ki'); hold on
% for k = find(stab).'
%     K = Kp + Ki_list(k)/s;  S = feedback(1, G*K);
%     figure(findobj('Name','S for all Ki'));        bodemag(S, w);
%     figure(findobj('Name','Wind step for all Ki')); step(S*Gd, 400);
% end
% lg = compose('K_i = %.2f', Ki_list(stab));
% figure(findobj('Name','S for all Ki'));  grid on; yline(-3,'r--','-3 dB');
% legend(lg, 'Location','best'); title('|S| for each K_i')
% figure(findobj('Name','Wind step for all Ki')); grid on;
% yline(band,'k--'); yline(-band,'k--');
% legend(lg, 'Location','best'); title('1 m/s wind step \rightarrow \omega_r')
% 
% %% 3) Detailed plots for the Ki you pick
% Ki = 0.3;                                % <-- choose from the table above
% K  = Kp + Ki/s;
% L  = G*K;  S = feedback(1, L);  T = feedback(L, 1);
% fprintf('Chosen Ki = %.2f, stable = %d\n', Ki, isstable(S));
% 
% figure;
% bodemag(S, L, T, w); grid on; hold on
% yline(-3, 'r--', '-3 dB');
% legend('S', 'L', 'T', 'Location', 'best');
% title('S, L and T - SISO');
% 
% figure;
% bode(L, w); grid on; title('Bode plot of L - SISO');
% allmargin(L)                             % prints all crossovers and margins
% 
% simWind(FWT, K, 'step');
% 
% disp('The system transfer function:'); disp(tf(G))