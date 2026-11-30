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
band    = 0.01;                          % Settling band 
Ms_max  = 2;                             % PM & GM guarantee from lecture
t       = (0:0.05:400).';                % Time scale comparison plot
w       = logspace(-3, 2, 4000);         % Grid for Bode plots

m = numel(Kp_list);
n = numel(Ki_list);
ts = nan(m,n); Ms = ts; Mt = ts; wc = ts; PM = ts; wB = ts;     %set up results table (mxn)
stab = false(m,n);                       % system must be stable and Ms <= 2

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
            break                        % leave Ki loop if Ms>2
        end
        stab(j,k) = true;                   %Return only combinations with Ms<2

        Mt(j,k) = getPeakGain(T);
        magS  = squeeze(abs(freqresp(S, w)));           % |S| vs frequency omega
        iB    = find(magS >= 1/sqrt(2), 1, 'first');   % |S| crosses -3 dB
        if ~isempty(iB), wB(j,k) = w(iB); end           % Remains NaN if |S| doesn't cross -3 dB  

        am = allmargin(L);                   % |L| can cross 0 dB more than once
        if ~isempty(am.PMFrequency)
            [wc(j,k), i] = min(am.PMFrequency);         % Take lowest crossing
            PM(j,k) = am.PhaseMargin(i);                % Return PM for lowest crossing
        end

        y   = lsim(minreal(S*Gd, [], false), ones(size(t)), t);  % 1 m/s wind step input
        idx = find(abs(y) > band, 1, 'last');                    % Find last value outside of settle band
        if isempty(idx),        ts(j,k) = 0;                     % Never outside the band
        elseif idx == numel(t), ts(j,k) = Inf;                   % Never settles
        else,                   ts(j,k) = t(idx+1);
        end
    end    
end

% Results table; each row is Kp and Ki pair
[KI, KP] = meshgrid(Ki_list, Kp_list);   
res = table(KP(:), KI(:), stab(:), wc(:), PM(:), Ms(:), Mt(:), wB(:), ts(:), ...
    'VariableNames', {'Kp','Ki','ok','wc','PM_deg','Ms','Mt','wB','ts_s'});
disp(sortrows(res(res.ok,:), 'ts_s'))    % valid designs, fastest first

%% 2) Overlay |S| and the wind response: one tile per Kp, one line per Ki
figure('Name','Best response per Kp'); tlY = tiledlayout('flow');
axY = axes; 
hold(axY, 'on'); 
grid(axY, 'on');

lg = strings(0);

for j = 1:m
    ks = find(stab(j,:));
    if isempty(ks), continue; end
    tsValid = ts(j,:);
    tsValid(~stab(j,:)) = Inf;
    [~, kBest] = min(tsValid);

    Kp = Kp_list(j);
    Ki = Ki_list(kBest);
    % Kp = 1; Ki = 0.4;                      % <-- uncomment to choose manually
    K  = Kp + Ki/s;
    L  = G*K;  S = feedback(1, L);  T = feedback(L, 1);
    y = lsim(minreal(S*Gd, [], false), ones(size(t)), t);
    %plot(axY, t, y, 'DisplayName', sprintf('Kp = %.2g, Ki = %.2g (ts = %.2fs)', Kp, Ki, ts(j, kBest)));
    plot(axY, t, y);
    lg(end+1) = sprintf('K_p = %.2f, K_i = %.2f', Kp, Ki);
end
yline(axY, band, 'k--', 'HandleVisibility', 'off'); 
yline(axY, -band, 'k--', 'HandleVisibility', 'off');
title(axY, '\omega_r after 1 m/s wind step (best K_i per K_p)');
xlabel(axY, 'Time (s)'); 
ylabel(axY, '\omega_r (rad/s)'); 
legend(axY, lg, 'Location', 'best');

%% 3) Detailed plots for one (Kp, Ki) combination
% Default: fastest valid design from the sweep. Overwrite to pick your own.
tsValid = ts;  
tsValid(~stab) = Inf;                       % Select only from valid combinations
[~, iBest] = min(tsValid(:));               % Return index for best combi
[jBest, kBest] = ind2sub(size(ts), iBest);
Kp = Kp_list(jBest);
Ki = Ki_list(kBest);

K  = Kp + Ki/s;
L  = G*K;  S = feedback(1, L);  T = feedback(L, 1);
fprintf('\nChosen Kp = %.2f, Ki = %.2f, stable = %d, Ms = %.2f\n', ...
    Kp, Ki, isstable(S), getPeakGain(S));

figure;
bodemag(S, L, T, w); grid on; hold on
yline(-3, 'r--', '-3 dB');
legend('S', 'L', 'T', 'Location', 'best');
title(sprintf('S, L and T - K_p = %.2f, K_i = %.2f', Kp, Ki));

%% 4. Frequency Domain analysis
% Bode of L
figure;
margin(L); grid on                          %Plot Bode of L and print PM and GM in title
title('Bode plot of L with margins');


% Nyquist of L for stability margins
Ms_chosen = getPeakGain(S);
figure;
nyquist(L, w); hold on; grid on
th = linspace(0, 2*pi, 200);
axis([-2 1.5 -2.5 2.5])                  % zoom in around -1
title(sprintf('Nyquist of L'));

% Check frequency domain requirements
% 1. Small settling time: time to stay within +-band
fprintf('Settling time (+-%.2f rad/s): %.1f s\n', band, t(min(idx+1, numel(t))));
% 2. No steady state error
y   = lsim(minreal(S*Gd, [], false), ones(size(t)), t);
idx = find(abs(y) > band, 1, 'last');
fprintf('S(0) = %.2e  with  steady-state error for 1 m/s wind step = %.2e rad/s\n', ...
    dcgain(S), dcgain(S*Gd));

%% Resulting response plot for best comibation
figure;
simWind(FWT, K, 'step');

%System's Transfer function
disp('The system transfer function:'); disp(tf(G))