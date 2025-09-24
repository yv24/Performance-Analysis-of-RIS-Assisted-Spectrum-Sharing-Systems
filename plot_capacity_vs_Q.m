%% Filename: plot_capacity_vs_Q.m
% Ergodic Capacity vs Interference Threshold Q (P fixed at 10 dB)
% Scenario: λ = 0 dB, P = 10 dB
% Monte Carlo with n = 10^7

clearvars; close all; clc;

q = 1;
n0 = 1;
lambda = 10^(0/10);          % λ = 0 dB
n = 1e7;                     % Monte Carlo samples

% Interference threshold Q
Q_db = -20:2:10;             
Q_lin_vec = 10.^(Q_db/10);   % linear scale
P_fixed = 10^(10/10);        % P = 10 dB

% Channel parameters for RIS links
k1 = 1; om1 = 2;
mu1 = sqrt(k1/(k1+1)*om1);
sigma1 = sqrt(om1/(2*(k1+1)));
k2 = 1; om2 = 2;
mu2 = sqrt(k2/(k2+1)*om2);
sigma2 = sqrt(om2/(2*(k2+1)));

Nris = [5,10,15,20];          % RIS sizes
capacity_vs_Q = zeros(length(Q_db), length(Nris));

% Monte Carlo simulation
for i = 1:length(Nris)
    N = Nris(i);
    % Generate RIS channels
    alpha_mat = mu1 + sigma1*(randn(n, N) + 1i*randn(n, N));
    beta_mat = mu2 + sigma2*(randn(n, N) + 1i*randn(n, N));
    eff = abs(sum(alpha_mat .* beta_mat, 2));
    
    % Interference channel
    h0_sq = exprnd(lambda, n, 1);
    
    % Compute capacity for each Q
    for x = 1:length(Q_lin_vec)
        Q_lin = Q_lin_vec(x);
        Ps_vec = min(Q_lin ./ h0_sq, P_fixed);
        SNR_vec = Ps_vec .* (eff.^2) / n0;
        capacity_vs_Q(x, i) = mean(log2(1 + SNR_vec));
    end
end

% Plotting
figure('Name','Capacity vs Q','NumberTitle','off'); hold on; box on;
plot_styles = {'-ob','-sr','-dg','-^k'};   % Styles for N=5,10,15,20

for idx = 1:length(Nris)
    plot(Q_db, capacity_vs_Q(:,idx), plot_styles{idx}, 'LineWidth', 1.5, ...
        'MarkerSize',6,'MarkerFaceColor','auto');
end

xlabel('Interference Threshold Q (dB)','FontSize',12);
ylabel('Ergodic Capacity (bits/s/Hz)','FontSize',12);
title('Ergodic Capacity vs Q for various RIS sizes (λ = 0 dB, P = 10 dB)','FontSize',13);
legend('N=5','N=10','N=15','N=20','Location','best');

% Axis limits and ticks
xlim([-20 10]);
ylim([0 12.5]);                 
xticks(-20:5:10);               %  every 5 dB
yticks(0:2:12);
grid on;
set(gca,'FontSize',11);

