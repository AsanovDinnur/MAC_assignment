%% TASK (ii): Linearization about the nominal point (x0,u0) = (0,0) and verification
clear; clc; close all;
p = trms_params();
f = @(x,u) trms_nonlinear(0, x, u, p);       % dx = f(x,u)
x0 = zeros(7,1);  u0 = zeros(2,1);

%% 1) Check the nominal point is an equilibrium: f(0,0) = 0
fprintf('||f(x0,u0)|| = %.2e  (equilibrium)\n', norm(f(x0,u0)));

%% 2) Analytical Jacobian (trms_linear) vs numerical Jacobian of the non-linear model
[A, B, C, D] = trms_linear(p);
[An, Bn]     = numerical_jacobian(f, x0, u0);
fprintf('max|A - A_num| = %.2e,   max|B - B_num| = %.2e\n', max(abs(A(:)-An(:))), max(abs(B(:)-Bn(:))));
disp('A ='); disp(A);  disp('B ='); disp(B);
sysL = ss(A, B, C, D);

%% 3) Time-domain comparison: same step input applied to both models
t    = (0:0.01:20)';
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10, 'MaxStep', 0.01);
amps = [0.01 0.05 0.1 0.25 0.5];             % step size applied to BOTH inputs
err  = zeros(numel(amps), 2);
Ynl  = cell(size(amps));  Yl = cell(size(amps));
for k = 1:numel(amps)
    u = amps(k) * [1; 1];
    [~, X] = ode45(@(tt,x) trms_nonlinear(tt, x, u, p), t, x0, opts);
    Ynl{k} = X(:, [2 5]);                                   % non-linear outputs
    Yl{k}  = lsim(sysL, repmat(u', numel(t), 1), t);        % linear outputs
    err(k,:) = max(abs(Ynl{k} - Yl{k})) ./ max(abs(Ynl{k})) * 100;
end
fprintf('\n  step size | max error elevation [%%] | max error azimuth [%%]\n');
for k = 1:numel(amps)
    fprintf('  %8.2f  | %22.2f  | %20.2f\n', amps(k), err(k,1), err(k,2));
end

%% 4) Free response from a tilted initial elevation (tests the sin(x2) term)
th0 = [0.1 0.5 1.0];
fprintf('\n  x2(0) [rad] | max error elevation [%%] (free response, u = 0)\n');
for k = 1:numel(th0)
    xi = x0;  xi(2) = th0(k);
    [~, X] = ode45(@(tt,x) trms_nonlinear(tt, x, u0, p), t, xi, opts);
    yl = initial(sysL, xi, t);
    fprintf('  %10.2f  | %8.2f\n', th0(k), max(abs(X(:,2) - yl(:,1))) / th0(k) * 100);
end

%% Figure: small (0.01) vs large (0.5) steps
fig = figure('Position', [100 100 950 640]);
sel = [1 5];  lab = {'elevation y_1 [rad]', 'azimuth y_2 [rad]'};
for r = 1:2
    k = sel(r);
    for c = 1:2
        subplot(2, 2, (r-1)*2 + c);
        plot(t, Ynl{k}(:,c), 'b-', 'LineWidth', 1.6); hold on;
        plot(t, Yl{k}(:,c), 'r--', 'LineWidth', 1.4); grid on;
        title(sprintf('Step u_1 = u_2 = %.2f:  %s', amps(k), lab{c}(1:end-6)));
        xlabel('Time [s]'); ylabel(lab{c});
        legend('Non-linear', 'Linearized', 'Location', 'best');
    end
end
save_fig(fig, 'task2_nonlinear_vs_linear');

fprintf('\nElevation at t = 20 s, step 0.5: non-linear %.4f rad, linear %.4f rad\n', Ynl{5}(end,1), Yl{5}(end,1));
fprintf('Elevation at t = 20 s, step 0.01: non-linear %.5f rad, linear %.5f rad\n', Ynl{1}(end,1), Yl{1}(end,1));
