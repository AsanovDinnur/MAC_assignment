%% TASK (vi): Tracking controller with integral action (LQI) for changing references
clear; clc; close all;
p = trms_params();
[A, B, C, D] = trms_linear(p);

%% 1) Augment the plant with the integral of the tracking error, z' = r - y
Aa = [A, zeros(7,2); -C, zeros(2,2)];
Ba = [B; zeros(2,2)];
Br = [zeros(7,2); eye(2)];
fprintf('rank(ctrb(Aa,Ba)) = %d of 9\n', rank(ctrb(Aa, Ba)));

%% 2) LQR on the augmented system -> u = -Kx*x - Kz*z
Qa = blkdiag(diag([1 100 1 1 100 1 1]), diag([500 500]));   % states, then integrators
R  = eye(2);
Ka = lqr(Aa, Ba, Qa, R);
Kx = Ka(:, 1:7);   Kz = Ka(:, 8:9);
disp('Kx ='); disp(Kx);  disp('Kz ='); disp(Kz);
evT = eig(Aa - Ba*Ka);
fprintf('Closed-loop eigenvalues (max real part %.4f):\n', max(real(evT)));  disp(evT.');

%% 3) Changing reference signals [rad]
r1fun = @(t) 0.15*(t>=1 & t<11) + 0.05*(t>=11 & t<21) + 0.25*(t>=21 & t<31) + 0.10*(t>=31);
r2fun = @(t) 0.5*(t>=4 & t<14) - 0.3*(t>=14 & t<24) + 0.4*sin(0.5*(t-24)).*(t>=24);
Ts = 0.01;  t = (0:Ts:40)';  Nk = numel(t);
r  = [r1fun(t), r2fun(t)];

%% 4a) Linear model, all states measured (ideal case)
sysT = ss(Aa - Ba*Ka, Br, [C, zeros(2,2)], zeros(2,2));
[yL, ~, xaL] = lsim(sysT, r, t);
uL = -(Ka * xaL')';

%% 4b) NON-LINEAR model, digital controller at 100 Hz
%   case 1: true state measured, no noise
%   case 2: states from the Kalman filter of Task (v), noisy measurements and actuator noise
sigw = 0.05;  sigv = 0.01;
[Ad, Bd, Cd] = ssdata(c2d(ss(A, B, C, D), Ts));
M = dlqe(Ad, Bd, Cd, sigw^2*eye(2), sigv^2*eye(2));
f = @(x, u) trms_nonlinear(0, x, u, p);
nsub = 5;  h = Ts/nsub;                                  % RK4 sub-steps between samples
XN = cell(1,2);  UN = cell(1,2);
for c = 1:2
    rng(2);
    noise = (c == 2);
    x = zeros(7,1);  xpri = zeros(7,1);  z = zeros(2,1);
    X = zeros(Nk, 7);  U = zeros(Nk, 2);
    for k = 1:Nk
        y = C*x + noise*sigv*randn(2,1);                 % angle measurement
        if c == 1
            xh = x;                                      % ideal: state measured
        else
            xpost = xpri + M*(y - Cd*xpri);              % Kalman measurement update
            xh = xpost;
        end
        u = -Kx*xh - Kz*z;                               % LQI control law
        X(k,:) = x';  U(k,:) = u';
        z = z + Ts*(r(k,:)' - y);                        % integrate the tracking error
        if c == 2, xpri = Ad*xpost + Bd*u; end           % Kalman time update
        uw = u + noise*sigw*randn(2,1);                  % actuator noise, held for one sample
        for j = 1:nsub                                   % RK4 integration of the non-linear plant
            k1 = f(x, uw);  k2 = f(x + h/2*k1, uw);  k3 = f(x + h/2*k2, uw);  k4 = f(x + h*k3, uw);
            x  = x + h/6*(k1 + 2*k2 + 2*k3 + k4);
        end
    end
    XN{c} = X;  UN{c} = U;
end

%% 5) Tracking performance
labels = {'Linear model, full state', 'Non-linear model, full state', 'Non-linear model, Kalman estimates'};
E  = {r - yL, r - XN{1}(:,[2 5]), r - XN{2}(:,[2 5])};
Us = {uL, UN{1}, UN{2}};
sine = t >= 28;
fprintf('\n%-36s %8s %8s %11s %8s %8s %8s\n', 'Case', 'RMS e1', 'RMS e2', 'RMS e2 sine', 'max|u1|', 'min u1', 'max|u2|');
for c = 1:3
    e = E{c};
    fprintf('%-36s %8.4f %8.4f %11.4f %8.3f %8.3f %8.3f\n', labels{c}, sqrt(mean(e(:,1).^2)), ...
            sqrt(mean(e(:,2).^2)), sqrt(mean(e(sine,2).^2)), max(abs(Us{c}(:,1))), min(Us{c}(:,1)), max(abs(Us{c}(:,2))));
end
fprintf('\nMean error over the last 2 s of each constant reference [rad]:\n');
fprintf('  %-22s %10s %10s %10s\n', 'window', 'linear', 'NL full', 'NL Kalman');
win = [9 11; 19 21; 29 31; 12 14; 22 24];  ch = [1 1 1 2 2];  nm = {'elevation', 'azimuth'};
for s = 1:size(win,1)
    k = t >= win(s,1) & t < win(s,2);
    fprintf('  %-9s t = %2d-%2d s %+10.4f %+10.4f %+10.4f\n', nm{ch(s)}, win(s,1), win(s,2), ...
            mean(E{1}(k,ch(s))), mean(E{2}(k,ch(s))), mean(E{3}(k,ch(s))));
end
tu = (0:0.01:15)';  Yu = step(sysT, tu);               % unit steps of the linear tracking loop
[os1, ts1] = step_metrics(tu, Yu(:,1,1));  [os2, ts2] = step_metrics(tu, Yu(:,2,2));
fprintf('Unit-step tracking (linear): elevation OS %.2f %%, Ts %.2f s; azimuth OS %.2f %%, Ts %.2f s\n', os1, ts1, os2, ts2);
fprintf('Cross-coupling peaks: r1->y2 %.3f, r2->y1 %.3f\n', max(abs(Yu(:,2,1))), max(abs(Yu(:,1,2))));
k5 = t >= 4 & t < 8;
fprintf('Largest elevation deviation during the azimuth step at 4 s: linear %.3f, NL full state %.3f, NL Kalman %.3f rad\n', ...
        max(abs(E{1}(k5,1))), max(abs(E{2}(k5,1))), max(abs(E{3}(k5,1))));

%% Figure
XK = XN{1};  UK = UN{1};            % non-linear model, full state
fig = figure('Position', [100 100 1000 720]);
subplot(2,2,1);
plot(t, r(:,1), 'k:', 'LineWidth', 1.6); hold on;
plot(t, yL(:,1), 'b', 'LineWidth', 1.4); plot(t, XK(:,2), 'r--', 'LineWidth', 1.2); grid on;
xlabel('Time [s]'); ylabel('Elevation [rad]'); title('Elevation y_1 tracking r_1');
legend('reference', 'linear model', 'non-linear model', 'Location', 'northwest'); ylim([-0.05 0.35]);
subplot(2,2,2);
plot(t, r(:,2), 'k:', 'LineWidth', 1.6); hold on;
plot(t, yL(:,2), 'b', 'LineWidth', 1.4); plot(t, XK(:,5), 'r--', 'LineWidth', 1.2); grid on;
xlabel('Time [s]'); ylabel('Azimuth [rad]'); title('Azimuth y_2 tracking r_2');
legend('reference', 'linear model', 'non-linear model', 'Location', 'southwest'); ylim([-0.7 0.7]);
subplot(2,2,3);
plot(t, UK(:,1), 'b', 'LineWidth', 1.0); hold on; plot(t, UK(:,2), 'm', 'LineWidth', 1.0); grid on;
xlabel('Time [s]'); ylabel('Input [MU]'); title('Control inputs (non-linear model)');
legend('u_1 main rotor', 'u_2 tail rotor', 'Location', 'southwest');
subplot(2,2,4);
plot(t, E{2}(:,1), 'b', 'LineWidth', 1.0); hold on; plot(t, E{2}(:,2), 'r', 'LineWidth', 1.0); grid on;
xlabel('Time [s]'); ylabel('Error r - y [rad]'); title('Tracking errors (non-linear model)');
legend('elevation', 'azimuth', 'Location', 'southeast'); ylim([-0.85 0.55]);
save_fig(fig, 'task6_tracking');
