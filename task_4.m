%% TASK (iv): Eigenvalue (pole) assignment for a desired output trajectory
clear; clc; close all;
p = trms_params();
[A, B, C, D] = trms_linear(p);

%% 1) Desired trajectory -> desired eigenvalues
% Specification for each angle: overshoot < 2 %, 2 % settling time < 2 s.
% Second-order model y_d/r = wn^2/(s^2 + 2*zeta*wn*s + wn^2):
%   zeta = 0.8  -> overshoot = exp(-pi*zeta/sqrt(1-zeta^2)) = 1.5 %
%   Ts ~ 4/(zeta*wn) -> elevation wn = 2.5 rad/s (Ts ~ 2.0 s), azimuth wn = 3.0 rad/s (Ts ~ 1.7 s)
zeta = 0.8;  wnE = 2.5;  wnA = 3.0;
pE = -zeta*wnE + 1i*wnE*sqrt(1-zeta^2)*[1 -1];     % -2.0 +/- 1.5j
pA = -zeta*wnA + 1i*wnA*sqrt(1-zeta^2)*[1 -1];     % -2.4 +/- 1.8j
PE = [pE, -10];          % elevation subsystem: dominant pair + fast pole (5x further left)
PA = [pA, -12];          % azimuth subsystem:   dominant pair + fast pole

%% 2) Eigenvalue assignment
% In the linear model u1 alone drives the elevation states x1..x3 and u2 drives x4..x6.
% Each 3-state chain has no zeros, so placing its poles fixes its output trajectory.
iE = 1:3;  iA = 4:6;
kE = place(A(iE,iE), B(iE,1), PE);
kA = place(A(iA,iA), B(iA,2), PA);
K  = zeros(2,7);  K(1,iE) = kE;  K(2,iA) = kA;
Acl = A - B*K;
N   = inv(-C * (Acl \ B));          % reference pre-filter: unit DC gain from r to y
disp('K ='); disp(K);  disp('N ='); disp(N);
disp('Closed-loop eigenvalues:'); disp(eig(Acl).');
% (The momentum state x7 keeps its stable open-loop eigenvalue -0.75.)

% For comparison: full MIMO place() with exactly the same 7 eigenvalues
Kf   = place(A, B, [PE PA -0.75]);
Aclf = A - B*Kf;   Nf = inv(-C * (Aclf \ B));

%% 3) Unit-step responses vs desired trajectory
t   = (0:0.005:12)';
Y   = step(ss(Acl,  B*N,  C, D), t);
Yf  = step(ss(Aclf, B*Nf, C, D), t);
YdE = step(tf(wnE^2, [1 2*zeta*wnE wnE^2]), t);
YdA = step(tf(wnA^2, [1 2*zeta*wnA wnA^2]), t);
[osE, tsE] = step_metrics(t, Y(:,1,1));   [osA, tsA] = step_metrics(t, Y(:,2,2));
[osE0, tsE0] = step_metrics(t, YdE);       [osA0, tsA0] = step_metrics(t, YdA);
[osEf, tsEf] = step_metrics(t, Yf(:,1,1)); [osAf, tsAf] = step_metrics(t, Yf(:,2,2));
fprintf('\n                      elevation OS / Ts       azimuth OS / Ts\n');
fprintf('Desired 2nd order     %5.2f %%  %5.2f s       %5.2f %%  %5.2f s\n', osE0, tsE0, osA0, tsA0);
fprintf('Eigenvalue assignment %5.2f %%  %5.2f s       %5.2f %%  %5.2f s\n', osE, tsE, osA, tsA);
fprintf('Full place(), same ev %5.2f %%  %5.2f s       %5.2f %%  %5.2f s\n', osEf, tsEf, osAf, tsAf);
fprintf('Max |y - y_desired|: elevation %.3f, azimuth %.3f\n', ...
        max(abs(Y(:,1,1) - YdE)), max(abs(Y(:,2,2) - YdA)));
fprintf('Cross-coupling peaks: r1->y2 %.3f, r2->y1 %.3f\n', max(abs(Y(:,2,1))), max(abs(Y(:,1,2))));

%% 4) Scenario: elevation command 0.2 rad at t = 0.5 s, azimuth command 0.3 rad at t = 5 s
ts2 = (0:0.005:10)';
r   = [0.2*(ts2 >= 0.5), 0.3*(ts2 >= 5)];
[ys, ~, xs] = lsim(ss(Acl, B*N, C, D), r, ts2);
us  = (-K*xs' + N*r')';
ydE = 0.2 * (ts2 >= 0.5) .* interp1(t, YdE, max(ts2 - 0.5, 0), 'linear', 1);
ydA = 0.3 * (ts2 >= 5)   .* interp1(t, YdA, max(ts2 - 5,   0), 'linear', 1);
fprintf('Scenario: peak |u1| = %.3f MU, peak |u2| = %.3f MU, peak azimuth disturbance %.4f rad\n', ...
        max(abs(us(:,1))), max(abs(us(:,2))), max(abs(ys(ts2 < 5, 2))));

%% Figure
fig = figure('Position', [100 100 1000 700]);
subplot(2,2,1);
plot(t, YdE, 'k:', 'LineWidth', 2); hold on;
plot(t, Y(:,1,1), 'b', 'LineWidth', 1.6); plot(t, Yf(:,1,1), 'r--', 'LineWidth', 1.3); grid on;
xlabel('Time [s]'); ylabel('y_1 / r_1'); title('Elevation unit step');
legend('Desired trajectory', 'Eigenvalue assignment', 'place() on full model', 'Location', 'southeast'); xlim([0 6]);
subplot(2,2,2);
plot(t, YdA, 'k:', 'LineWidth', 2); hold on;
plot(t, Y(:,2,2), 'b', 'LineWidth', 1.6); plot(t, Yf(:,2,2), 'r--', 'LineWidth', 1.3); grid on;
xlabel('Time [s]'); ylabel('y_2 / r_2'); title('Azimuth unit step');
legend('Desired trajectory', 'Eigenvalue assignment', 'place() on full model', 'Location', 'southeast'); xlim([0 6]);
subplot(2,2,3);
plot(ts2, r(:,1), 'b:', ts2, r(:,2), 'r:', 'LineWidth', 1.2); hold on;
plot(ts2, ydE, 'Color', [0.6 0.6 1], 'LineWidth', 3); plot(ts2, ydA, 'Color', [1 0.7 0.7], 'LineWidth', 3);
plot(ts2, ys(:,1), 'b', 'LineWidth', 1.4); plot(ts2, ys(:,2), 'r', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Angle [rad]'); title('Command scenario (thick: desired trajectory)');
legend('r_1', 'r_2', 'desired y_1', 'desired y_2', 'y_1 elevation', 'y_2 azimuth', 'Location', 'southeast'); ylim([-0.15 0.4]);
subplot(2,2,4);
plot(ts2, us(:,1), 'b', 'LineWidth', 1.4); hold on; plot(ts2, us(:,2), 'm', 'LineWidth', 1.4); grid on;
xlabel('Time [s]'); ylabel('Input [MU]'); title('Control inputs in the scenario');
legend('u_1', 'u_2', 'Location', 'northeast');
save_fig(fig, 'task4_pole_placement');
