clc; clear all;

data = load('DATASMD.mat');
data_true = load("DATAGroundTruth.mat");
x = data_true.x;
z = data.x_meas;

dt = 0.001;             % sampling time
t_f = 5;
t   = 0:dt:t_f;         % time vector
N   = length(t);
delta = 1e-8;           % a small positive constant

alpha = 0.1;            % 1LPF parameter

% ==================== Sliding Mode Differentiator ==================
w_far = 20*pi;
w_sm = w_far;
gamma = 2;
kappa = 4;

alpha_1 = 2*w_far; alpha_2 = w_far^2;
beta_1 = gamma; beta_2 = gamma*w_sm;
B = 1 + dt * alpha_1 + dt^2 * alpha_2;
D = dt * (beta_1 + dt * beta_2) / B;

% Initialization
y_1(1) = z(1);
y_2(1) = 0;
w(1) = y_2(1);
e(1) = 0;
e_1(1) = 0;
w_LPF(1) = w(1);

for k = 2:N
    e(k) = (y_1(k-1) + dt*y_2(k-1) - z(k))/B;
    if abs(e(k) / D) <= 1
        eta(k) = e(k) / D;
    else
        eta(k) = sign(e(k) / D)*(kappa*((abs(e(k) / D))^(1/kappa)) - kappa + 1);
    end
    e_1(k) = e(k) - D * eta(k);
    y_1(k) = z(k) + e_1(k);
    y_2(k) = (y_1(k)-y_1(k-1))/dt + alpha_1*e_1(k) + beta_1*eta(k);
    w(k) = y_2(k);
    
    w_LPF(k) = alpha * w(k) + (1 - alpha) * w_LPF(k-1);

end

metrics_SMD = evaluate_derivative_accuracy(y_1, x(1,:));
fprintf('Mean Accuracy = %.2f %%\n', metrics_SMD.MeanAccuracy);
metrics_SMDLPF = evaluate_derivative_accuracy(w_LPF, x(2,:));
fprintf('Mean Accuracy = %.2f %%\n', metrics_SMDLPF.MeanAccuracy);

figure(1)
set(0,'DefaultAxesFontName', 'Times New Roman')
set(0,'DefaultAxesFontSize', 12)
set(gcf,'Units','normalized','OuterPosition',[0 0 0.8 0.45]);

tiledlayout(1,2, 'Padding', 'compact', 'TileSpacing', 'compact');
% Plot atas
nexttile
% subplot(211)
plot(t, y_1,'LineWidth',1.75)
hold on
plot(t, x(1,:),'--k','LineWidth',1.75)
legend('SMD','ground truth','Interpreter','latex')
xlabel('time (s)','interpreter','latex')
ylabel('position (m)','interpreter','latex')
xticks(0:1:t_f)
grid on
grid minor

% Plot bawah
nexttile
% subplot(212)
plot(t,metrics_SMD.accuracy_local, 'LineWidth', 1.5);
xlabel('time (s)');
ylabel('Accuracy (%)');
xticks(0:1:t_f)
grid on;
grid minor;
% 
% 
figure(2)
set(0,'DefaultAxesFontName', 'Times New Roman')
set(0,'DefaultAxesFontSize', 12)
set(gcf,'Units','normalized','OuterPosition',[0 0 0.8 0.45]);
% Plot kiri
tiledlayout(1,2, 'Padding', 'compact', 'TileSpacing', 'compact');
% subplot(2,1,1)
nexttile
plot(t, w_LPF,'Color', [0.18, 0.65, 0.4],'LineWidth',1.75)
hold on
plot(t, x(2,:),'--k','LineWidth',1.75)
legend('SMD-1LPF','ground truth','Interpreter','latex')
xlabel('time (s)','interpreter','latex')
ylabel('velocity (m/s)','interpreter','latex')
xticks(0:1:t_f)
grid on
grid minor

% Plot kanan
% subplot(2,1,2)
nexttile
plot(t,metrics_SMDLPF.accuracy_local,'Color', [0.18, 0.65, 0.4],'LineWidth', 1.5);
xlabel('time (s)');
ylabel('Accuracy (%)');
xticks(0:1:t_f)
grid on;
grid minor;

% figure(1)
% set(0,'DefaultAxesFontName', 'Times New Roman')
% set(0,'DefaultAxesFontSize', 13)
% set(gcf,'Units','normalized','OuterPosition',[0 0 0.8 0.75]);
% 
% tiledlayout(2,2, 'Padding', 'compact', 'TileSpacing', 'compact');
% 
% % Plot kiri atas
% nexttile
% plot(t, y_1,'LineWidth',1.75)
% hold on
% plot(t, x(1,:),'--k','LineWidth',1.75)
% legend('SMD','ground truth','Interpreter','latex')
% ylabel('position (m)','interpreter','latex')
% xticks(0:1:t_f)
% grid on
% grid minor
% 
% % Plot kanan atas
% nexttile
% plot(t,metrics_SMD.accuracy_local, 'LineWidth', 1.5);
% ylabel('Accuracy (%)');
% xticks(0:1:t_f)
% grid on;
% grid minor;
% 
% % Plot kiri bawah
% nexttile
% plot(t, w_LPF,'LineWidth',1.75)
% hold on
% plot(t, x(2,:),'--k','LineWidth',1.75)
% legend('SMD-1LPF','ground truth','Interpreter','latex')
% xlabel('time (s)','interpreter','latex')
% ylabel('velocity (m/s)','interpreter','latex')
% xticks(0:1:t_f)
% grid on
% grid minor
% 
% % Plot kanan bawah
% nexttile
% plot(t,metrics_SMDLPF.accuracy_local, 'LineWidth', 1.5);
% xlabel('time (s)');
% ylabel('Accuracy (%)');
% xticks(0:1:t_f)
% grid on;
% grid minor

