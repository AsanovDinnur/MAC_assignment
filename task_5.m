%% TASK (v): Kalman filter observer - estimate all 7 states from the two noisy angle measurements
clear; clc; close all;
p = trms_params();
[A, B, C, D] = trms_linear(p);
n = 7;

%% 1) Discrete-time model (sampling time Ts = 10 ms, zero-order hold)
Ts = 0.01;
[Ad, Bd, Cd] = ssdata(c2d(ss(A, B, C, D), Ts));

%% 2) Noise model and Kalman gain
%   x(k+1) = Ad x(k) + Bd (u(k) + w(k)),   w ~ N(0, Qw)   (input / actuator noise)
%   y(k)   = C  x(k) + v(k),               v ~ N(0, Rv)   (encoder noise)
sigw = 0.05;   sigv = 0.01;                % 0.05 MU input noise, 0.01 rad (0.57 deg) sensor noise
Qw = sigw^2 * eye(2);
Rv = sigv^2 * eye(2);
[M, P, Z, E] = dlqe(Ad, Bd, Cd, Qw, Rv);   % M: steady-state Kalman (measurement-update) gain
disp('Kalman gain M ='); disp(M);
evObs = eig(Ad - Ad*M*Cd);                 % estimation-error dynamics (predictor form)
fprintf('Observer error poles (z-plane) |z| max = %.4f\n', max(abs(evObs)));
fprintf('Equivalent continuous poles s = log(z)/Ts:\n'); disp((log(evObs)/Ts).');

%% 3) Simulation: plant driven by a known excitation, observer starts with a wrong estimate
Tend = 20;  t = (0:Ts:Tend)';  Nk = numel(t);
u  = [0.2*sin(1.2*t), 0.2*sin(0.8*t)];     % known inputs (zero mean)
rng(1);                                    % reproducible noise
w  = sigw * randn(Nk, 2);
v  = sigv * randn(Nk, 2);
x    = [0 0.15 0 0 0.25 0 0]';             % true initial state
xpri = zeros(n,1);                         % observer initial estimate (wrong on purpose)
X = zeros(Nk, n);  Xh = zeros(Nk, n);  Y = zeros(Nk, 2);
for k = 1:Nk
    y      = Cd*x + v(k,:)';                     % noisy measurement
    xpost  = xpri + M*(y - Cd*xpri);             % measurement update
    X(k,:) = x';   Xh(k,:) = xpost';   Y(k,:) = y';
    xpri   = Ad*xpost + Bd*u(k,:)';              % time update (prediction)
    x      = Ad*x + Bd*(u(k,:)' + w(k,:)');      % true plant
end

%% 4) Accuracy
err = X - Xh;
ss_ = t >= 3;                                    % after the initial transient
rmsE = sqrt(mean(err(ss_,:).^2));
names = {'x1 main motor speed', 'x2 elevation', 'x3 elevation rate', 'x4 tail motor speed', ...
         'x5 azimuth', 'x6 azimuth rate', 'x7 azimuth momentum'};
fprintf('\nRMS estimation error for t >= 3 s (and RMS of the true state):\n');
for i = 1:n
    fprintf('  %-22s %10.5f   (%8.5f)\n', names{i}, rmsE(i), sqrt(mean(X(ss_,i).^2)));
end
% Compare: rate by finite differences of the noisy angle vs Kalman estimate
x3fd = [0; diff(Y(:,1))]/Ts;   x6fd = [0; diff(Y(:,2))]/Ts;
fprintf('Elevation rate RMS error: finite difference %.4f, Kalman %.4f rad/s\n', ...
        sqrt(mean((x3fd(ss_) - X(ss_,3)).^2)), rmsE(3));
fprintf('Azimuth rate   RMS error: finite difference %.4f, Kalman %.4f rad/s\n', ...
        sqrt(mean((x6fd(ss_) - X(ss_,6)).^2)), rmsE(6));
fprintf('Measured angle RMS noise %.4f rad -> Kalman angle RMS error %.4f / %.4f rad\n', ...
        sigv, rmsE(2), rmsE(5));
k1 = find(sqrt(sum(err(:,[2 5]).^2, 2)) < 0.01, 1);
fprintf('Angle estimation error below 0.01 rad after %.2f s\n', t(k1));

%% Figure: all seven states, true vs estimated (black: true, red dashed: estimate, blue dots: measured)
fig = figure('Position', [100 100 1000 900]);
for i = 1:n
    subplot(4, 2, i);
    if i == 2 || i == 5
        plot(t, Y(:, 1 + (i==5)), '.', 'Color', [0.55 0.75 1], 'MarkerSize', 3); hold on;
    end
    plot(t, X(:,i), 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5); hold on;
    plot(t, Xh(:,i), 'r--', 'LineWidth', 1.2); grid on;
    title(names{i}); xlabel('Time [s]');
end
subplot(4, 2, 8);                          % zoom: elevation rate, Kalman vs finite difference
plot(t, x3fd, '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 4); hold on;
plot(t, X(:,3), 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5);
plot(t, Xh(:,3), 'r--', 'LineWidth', 1.2); grid on;
xlim([3 6]); ylim([-0.5 0.5]); xlabel('Time [s]');
title('x3 zoom: Kalman vs finite difference of y_1');
legend('finite difference', 'true', 'Kalman estimate', 'Location', 'southoutside', 'Orientation', 'horizontal');
save_fig(fig, 'task5_kalman_states');
