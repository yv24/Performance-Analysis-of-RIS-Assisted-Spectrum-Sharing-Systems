% Filename: plot_outage_vs_P.m
% Outage Probability vs Peak Power
clearvars; close all; clc;

% ---------------- Parameters ----------------
q = 1; n0 = 1;
lambda = 10^(-5/10);   % -5 dB
gamma = 10;            % 10 dB
n = 1e7;               % total samples

p_db = -10:1:10;       % simulate every 1 dB
P = 10.^(p_db/10);

% Rician fading params (K=1, Omega=2)
k1 = 1; om1 = 2;
mu1 = sqrt(k1/(k1+1)*om1);
sigma1 = sqrt(om1/(2*(k1+1)));
k2 = 1; om2 = 2;
mu2 = sqrt(k2/(k2+1)*om2);
sigma2 = sqrt(om2/(2*(k2+1)));

% RIS sizes
Nris = [5, 10, 15];
outagematrix = zeros(length(p_db), length(Nris));

% ---------------- Single-shot Monte Carlo (no batching) ----------------
for i = 1:length(Nris)
    N = Nris(i);

    % Generate full Rician channel matrices (n x N)
    alpha_mat = mu1 + sigma1 .* (randn(n,N) + 1i*randn(n,N));
    beta_mat  = mu2 + sigma2 .* (randn(n,N) + 1i*randn(n,N));

    % effective channel (n x 1 complex)
    eff = sum(alpha_mat .* beta_mat, 2);

    % free memory for alpha/beta
    clear alpha_mat beta_mat;

    % Interference channel power |h0|^2 ~ Exp(mean=lambda)
    h0_sq = exprnd(lambda, n, 1);

    % Broadcast/min across P values -> produces n x length(P) matrix
    Ps_all = min(q ./ h0_sq, P);            
    SNR_all = (abs(eff).^2) .* Ps_all / n0; 

    % Count outages per P
    outage_counts = sum(SNR_all < gamma, 1); 

    outagematrix(:,i) = outage_counts.' / n;

    clear eff h0_sq Ps_all SNR_all outage_counts;
end

% ---------------- Plotting ----------------
figure('Name','Outage vs P ','NumberTitle','off'); hold on; box on;
plot_styles = {'-ob','-sr','-dg'};
for idx = 1:length(Nris)
    semilogy(p_db, outagematrix(:,idx), plot_styles{idx}, 'LineWidth', 1.5);
end

xlabel('Peak Power P (dB)');
ylabel('Outage Probability');
title('Outage Probability vs Peak Power for different RIS sizes ');
legend('N=5','N=10','N=15','Location','best');

% y-axis
set(gca, 'YScale', 'log');
set(gca, 'YTick', [1e-15 1e-10 1e-5 1]);
set(gca, 'YTickLabel', {'10^{-15}','10^{-10}','10^{-5}','10^{0}'}, ...
         'TickLabelInterpreter','tex');
ylim([1e-15 1]);

% X-axis: label every 2 dB from -10 to 10
set(gca, 'XTick', -10:2:10);
xlim([-10 10]);

grid on;






