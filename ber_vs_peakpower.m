% Filename: plot_BER_vs_P_montecarlo_clean_rician_Qfunc_fixed.m
% Monte-Carlo average BER (BPSK) vs SS peak power P for RIS-assisted
% spectrum sharing system (Q = -10,-5 dB) using Q-function.

clearvars; close all; clc;

% ---------------- User parameters ----------------
lambda_db = -5;           % mean of |h0|^2 in dB
lambda = 10^(lambda_db/10);

Q_db_vec = [-10, -5];      % interference thresholds at PR (dB)
Q_vec = 10.^(Q_db_vec/10);

P_db = -10:1:10;          % peak power values in dB
P_vec = 10.^(P_db/10);

Nris = [5, 10];           % RIS sizes to simulate
n_total = 1e7;            % total Monte Carlo samples (be careful: large!)
n0 = 1;                   % noise power

% ---------------- Rician fading parameters (K/Omega style) ----------------
k1 = 1; om1 = 2;
mu1 = sqrt(k1/(k1+1)*om1);
sigma1 = sqrt(om1/(2*(k1+1)));

k2 = 1; om2 = 2;
mu2 = sqrt(k2/(k2+1)*om2);
sigma2 = sqrt(om2/(2*(k2+1)));

% ---------------- Loop over Q values ----------------
figure('Name','Average BER vs P (BPSK) for Q=-10,-5 dB','NumberTitle','off'); hold on; box on;
plot_styles = {'-ob','-sr','-dg','-^m','-pk'};
legend_entries = {};

for i = 1:length(Q_vec)
    Q_val = Q_vec(i);        % scalar interference threshold (linear)
    Q_db = Q_db_vec(i);      % corresponding dB value
    
    for j = 1:length(Nris)
        N = Nris(j);

        % Generate full Rician channel matrices (n_total x N)
        % WARNING: this is huge memory. Consider reducing n_total or batching.
        alpha_mat = mu1 + sigma1 .* (randn(n_total, N) + 1i*randn(n_total, N));
        beta_mat  = mu2 + sigma2 .* (randn(n_total, N) + 1i*randn(n_total, N));

        % Effective channel
        eff = sum(alpha_mat .* beta_mat, 2);

        % Free memory
        clear alpha_mat beta_mat;

        % Interference channel power |h0|^2 ~ Exp(mean=lambda)
        h0_sq = exprnd(lambda, n_total, 1);

        % BER computation using Q-function
        BER_vec = zeros(length(P_vec),1);
        for k = 1:length(P_vec)
            Pval = P_vec(k);
            Ps = min(Q_val ./ h0_sq, Pval);   % transmit power per sample
            rho = (abs(eff).^2) .* Ps / n0;
            BER_vec(k) = mean(qfunc(sqrt(rho))); % BPSK using Q-function
        end

        % Plot
        style_idx = mod((i-1)*length(Nris)+j-1, length(plot_styles)) + 1;
        semilogy(P_db, BER_vec, plot_styles{style_idx}, 'LineWidth', 1.5, 'MarkerSize',6);

        legend_entries{end+1} = sprintf('N=%d, Q=%d dB', N, Q_db);
    end
end

xlabel('Peak Power P (dB)');
ylabel('Average BER (BPSK)');
title(sprintf('Average BER vs Peak Power P (\\lambda = %d dB)', lambda_db));
legend(legend_entries, 'Location','southwest');
grid on;
xlim([min(P_db) max(P_db)]);

% --- Y-axis customization ---
set(gca, 'YScale', 'log');
set(gca, 'YTick', [1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2 1e-1]);
set(gca, 'YTickLabel', {'10^{-8}','10^{-7}','10^{-6}','10^{-5}','10^{-4}','10^{-3}','10^{-2}','10^{-1}'}, ...
         'TickLabelInterpreter','tex');
ylim([1e-8 1e-1]);
