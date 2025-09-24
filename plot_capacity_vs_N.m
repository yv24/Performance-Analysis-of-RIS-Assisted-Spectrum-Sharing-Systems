%% Filename: plot_capacity_vs_N_batch.m
% Ergodic Capacity vs Number of RIS Elements
% λ = 0 dB, P = 10 dB, n = 1e7

clearvars; close all; clc;

n0 = 1;                      % noise power
lambda = 10^(0/10);          % λ = 0 dB
n_total = 1e7;               % total Monte Carlo samples
batch_size = 1e5;            % batch size 
num_batches = n_total / batch_size;

Q_db_plot = [-10 -5 0];       
Q_lin_plot = 10.^(Q_db_plot/10);
N_values = 5:5:50;           % X-axis from 5 to 50
capacity_vs_N = zeros(length(N_values), length(Q_db_plot));
P_lin = 10^(10/10);          % P = 10 dB

% Rician channel parameters
k1 = 1; om1 = 2;
mu1 = sqrt(k1/(k1+1)*om1);
sigma1 = sqrt(om1/(2*(k1+1)));
k2 = 1; om2 = 2;
mu2 = sqrt(k2/(k2+1)*om2);
sigma2 = sqrt(om2/(2*(k2+1)));

% Monte Carlo simulation in batches
for x = 1:length(Q_lin_plot)
    Q_lin = Q_lin_plot(x);
    
    for z = 1:length(N_values)
        N = N_values(z);
        sum_capacity = 0;  % sum over batches
        
        for b = 1:num_batches
            % Generate channels for this batch
            alpha_mat = mu1 + sigma1*(randn(batch_size, N) + 1i*randn(batch_size, N));
            beta_mat = mu2 + sigma2*(randn(batch_size, N) + 1i*randn(batch_size, N));
            eff = abs(sum(alpha_mat .* beta_mat, 2)); 
            
            h0_sq = exprnd(lambda, batch_size, 1);
            Ps_vec = min(Q_lin ./ h0_sq, P_lin);
            SNR_vec = Ps_vec .* (eff.^2) / n0;
            
            sum_capacity = sum_capacity + sum(log2(1 + SNR_vec));
        end
        
        % Average over total samples
        capacity_vs_N(z, x) = sum_capacity / n_total;
    end
end

% Plotting
figure('Name','Capacity vs N','NumberTitle','off'); hold on; box on;
plot_styles2 = {'-ob','-sr','-dg'};   
for x = 1:length(Q_db_plot)
    plot(N_values, capacity_vs_N(:,x), plot_styles2{x}, 'LineWidth', 1.5, ...
        'MarkerSize',6,'MarkerFaceColor','auto');
end

xlabel('Number of RIS Elements N','FontSize',12);
ylabel('Ergodic Capacity (bits/s/Hz)','FontSize',12);
title('Ergodic Capacity vs N for different Q (λ = 0 dB, P = 10 dB)','FontSize',13);
legend('Q=-10 dB','Q=-5 dB','Q=0 dB','Location','best');

% x and y axis scale
xlim([5 50]);
ylim([2 12]);
xticks(5:5:50);
yticks(2:1:12);
grid on;
set(gca,'FontSize',11);
