%% TASK (iii): Stabilizing state-feedback controller (LQR), u = -K*x
clear; clc; close all;
p = trms_params();
[A, B, C, D] = trms_linear(p);

%% LQR design: penalise the two angles strongly, the other states and inputs lightly
Q = diag([1 100 1 1 100 1 1]);      % weights on x1..x7
R = eye(2);                         % weights on u1, u2
[K, S, evCL] = lqr(A, B, Q, R);
Acl = A - B*K;
disp('LQR gain K ='); disp(K);
fprintf('Closed-loop eigenvalues (zeta, wn):\n');
for k = 1:numel(evCL)
    fprintf('  %9.4f %+9.4fj   zeta = %5.3f  wn = %6.3f\n', real(evCL(k)), imag(evCL(k)), ...
            -real(evCL(k))/abs(evCL(k)), abs(evCL(k)));
end
fprintf('All closed-loop eigenvalues in the left half-plane: %d\n', all(real(evCL) < 0));

%% Regulation from an initial disturbance: elevation 0.2 rad, azimuth 0.3 rad
x0 = [0 0.2 0 0 0.3 0 0]';
t  = (0:0.01:15)';
[yOL, ~]     = initial(ss(A,   B, C, D), x0, t);     % open loop (u = 0)
[yCL, ~, xCL] = initial(ss(Acl, B, C, D), x0, t);    % closed loop, linear model
uCL = -(K * xCL')';

% Same controller on the NON-LINEAR model
opts = odeset('RelTol', 1e-7, 'AbsTol', 1e-9, 'MaxStep', 0.01);
[~, xNL] = ode45(@(tt,x) trms_nonlinear(tt, x, -K*x, p), t, x0, opts);
uNL = -(K * xNL')';

%% Performance numbers
ts = @(y, y0) t(find(abs(y) > 0.02*abs(y0), 1, 'last'));      % 2 % settling time
fprintf('\nSettling time (2%%), linear CL:     elevation %.2f s, azimuth %.2f s\n', ts(yCL(:,1),0.2), ts(yCL(:,2),0.3));
fprintf('Settling time (2%%), non-linear CL: elevation %.2f s, azimuth %.2f s\n', ts(xNL(:,2),0.2), ts(xNL(:,5),0.3));
fprintf('Peak |u1| = %.3f, peak |u2| = %.3f (linear CL)\n', max(abs(uCL(:,1))), max(abs(uCL(:,2))));
fprintf('Open loop at t = 15 s: elevation %.4f rad, azimuth %.4f rad\n', yOL(end,1), yOL(end,2));
fprintf('Max |linear - non-linear| : elevation %.4f rad, azimuth %.4f rad\n', ...
        max(abs(yCL(:,1) - xNL(:,2))), max(abs(yCL(:,2) - xNL(:,5))));

%% Figure
fig = figure('Position', [100 100 980 680]);
subplot(2,2,1);
plot(t, yOL(:,1), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2); hold on;
plot(t, yCL(:,1), 'b', 'LineWidth', 1.6); plot(t, xNL(:,2), 'r--', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Elevation y_1 [rad]'); title('Elevation');
legend('Open loop', 'LQR, linear model', 'LQR, non-linear model', 'Location', 'northeast'); xlim([0 15]);
subplot(2,2,2);
plot(t, yOL(:,2), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2); hold on;
plot(t, yCL(:,2), 'b', 'LineWidth', 1.6); plot(t, xNL(:,5), 'r--', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Azimuth y_2 [rad]'); title('Azimuth');
legend('Open loop', 'LQR, linear model', 'LQR, non-linear model', 'Location', 'east'); xlim([0 15]);
subplot(2,2,3);
plot(t, uCL(:,1), 'b', t, uCL(:,2), 'm', 'LineWidth', 1.4); hold on;
plot(t, uNL(:,1), 'b--', t, uNL(:,2), 'm--', 'LineWidth', 1.0); grid on;
xlabel('Time [s]'); ylabel('Input [MU]'); title('Control inputs (solid: linear, dashed: non-linear)');
legend('u_1', 'u_2', 'Location', 'southeast'); xlim([0 6]);
subplot(2,2,4);
evOL = eig(A);
plot(real(evOL), imag(evOL), 'kx', 'MarkerSize', 10, 'LineWidth', 1.8); hold on;
plot(real(evCL), imag(evCL), 'bo', 'MarkerSize', 8, 'LineWidth', 1.6); grid on;
plot([0 0], [-7 9], 'k:'); xlim([-8 1]); ylim([-7 9]);
xlabel('Real'); ylabel('Imaginary'); title('Eigenvalues'); legend('Open loop', 'LQR closed loop', 'Location', 'north', 'Orientation', 'horizontal');
save_fig(fig, 'task3_lqr');
