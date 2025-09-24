%% Filename: plot_capacity_vs_P.m
% Ergodic Capacity vs Peak Power for different RIS sizes (Monte Carlo)

clearvars; close all; clc;

q = 10^(-10/10);    % Q = -10 dB -> 0.1 (linear)
n0 = 1;             % noise power
lambda = 10^(0/10); % lambda = 0 dB -> 1 (linear)
n = 1e7;            % total samples

p_db = -10:1:30;
P = 10.^(p_db/10);

% Rician fading parameters
k1 = 1; om1 = 2;
mu1 = sqrt(k1/(k1+1)*om1);
sigma1 = sqrt(om1/(2*(k1+1)));
k2 = 1; om2 = 2;
mu2 = sqrt(k2/(k2+1)*om2);
sigma2 = sqrt(om2/(2*(k2+1)));

% RIS sizes
Nris = [5, 10, 15, 20];
capacitymatrix = zeros(length(p_db), length(Nris));

% Monte Carlo simulation
for i = 1:length(Nris)
    N = Nris(i);

    % Generate all fading samples at once
    alpha_mat = mu1 + sigma1*(randn(n,N) + 1i*randn(n,N));
    beta_mat  = mu2 + sigma2*(randn(n,N) + 1i*randn(n,N));
    eff = sum(alpha_mat .* beta_mat, 2);

    % Interference channel
    h0_sq = exprnd(lambda, n, 1);

    % Instantaneous SNRs for all P
    for j = 1:length(P)
        P_lin = P(j);
        Ps_vec = min(q ./ h0_sq, P_lin);
        SNR_vec = (abs(eff).^2) .* Ps_vec / n0;
        capacitymatrix(j,i) = mean(log2(1 + SNR_vec));
    end
end

% Plotting
figure('Name','Capacity vs P','NumberTitle','off'); hold on; box on;
plot_styles = {'-ob','-sr','-dg','-^m'};

for idx = 1:length(Nris)
    plot(p_db, capacitymatrix(:,idx), plot_styles{idx}, 'LineWidth', 1.5, ...
        'MarkerFaceColor','auto');
end

xlabel('Peak Power P (dB)');
ylabel('Ergodic Capacity (bits/s/Hz)');
title('Ergodic Capacity vs Peak Power for different RIS sizes');
legend(arrayfun(@(x) sprintf('N=%d',x), Nris, 'UniformOutput', false), ...
       'Location','best');

% Paper-style axes with small extra space
set(gca, 'XTick', -10:5:30);
xlim([-10 30]);
set(gca, 'YTick', 0:1:6);
ylim([0 6.5]);

grid on;

