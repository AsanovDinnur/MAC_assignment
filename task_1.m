%% TASK (i): Open-loop impulse/step response, stability, controllability, observability
clear; clc; close all;
p = trms_params();
[A, B, C, D] = trms_linear(p);              % linear model about (0,0), derived in Task (ii)
sys = ss(A, B, C, D);
n = size(A,1);

%% Impulse and step responses (2 inputs x 2 outputs)
t = (0:0.01:30)';
% Impulse response y(t) = C*expm(A*t)*B(:,j)  ==  free response from x(0) = B(:,j)
% (identical to impulse(sys,t) because D = 0; written this way so it runs in MATLAB and Octave)
Yimp = zeros(numel(t), 2, 2);
for j = 1:2
    Yimp(:,:,j) = initial(sys, B(:,j), t);
end
Ystep = step(sys, t);                       % size: [time x outputs x inputs]

outNames = {'y_1 elevation [rad]', 'y_2 azimuth [rad]'};
inNames  = {'u_1 (main rotor)', 'u_2 (tail rotor)'};
fig1 = figure('Position', [100 100 900 620]);
for i = 1:2
    for j = 1:2
        subplot(2, 2, (i-1)*2 + j);
        plot(t, Yimp(:,i,j), 'LineWidth', 1.4); grid on;
        title(['Impulse: ' inNames{j} ' \rightarrow ' outNames{i}(1:3)]);
        xlabel('Time [s]'); ylabel(outNames{i});
    end
end
save_fig(fig1, 'task1_impulse');

fig2 = figure('Position', [100 100 900 620]);
for i = 1:2
    for j = 1:2
        subplot(2, 2, (i-1)*2 + j);
        plot(t, Ystep(:,i,j), 'LineWidth', 1.4, 'Color', [0.85 0.33 0.1]); grid on;
        title(['Step: ' inNames{j} ' \rightarrow ' outNames{i}(1:3)]);
        xlabel('Time [s]'); ylabel(outNames{i});
    end
end
save_fig(fig2, 'task1_step');

%% Stability: eigenvalues of A
ev = eig(A);
fprintf('\nOpen-loop eigenvalues, damping ratio, natural frequency:\n');
for k = 1:n
    wn = abs(ev(k));  zeta = -real(ev(k)) / max(wn, eps);
    fprintf('  %9.4f %+9.4fj   zeta = %6.4f   wn = %7.4f rad/s\n', real(ev(k)), imag(ev(k)), zeta, wn);
end
if all(real(ev) < 0)
    disp('=> Asymptotically stable');
elseif all(real(ev) <= 1e-9)
    disp('=> Marginally stable (eigenvalue on the imaginary axis), NOT asymptotically stable');
else
    disp('=> Unstable');
end

%% Controllability and observability (Kalman rank tests)
Co = ctrb(A, B);   Ob = obsv(A, C);
fprintf('\nrank(ctrb(A,B)) = %d of %d\n', rank(Co), n);
fprintf('rank(obsv(A,C)) = %d of %d\n', rank(Ob), n);
fprintf('Controllable from u1 only: rank %d,  from u2 only: rank %d\n', ...
        rank(ctrb(A, B(:,1))), rank(ctrb(A, B(:,2))));
fprintf('Observable from y1 only:   rank %d,  from y2 only: rank %d\n', ...
        rank(obsv(A, C(1,:))), rank(obsv(A, C(2,:))));
sc = svd(Co);  so = svd(Ob);
fprintf('Condition number of ctrb matrix: %.3g,  of obsv matrix: %.3g\n', ...
        sc(1)/sc(end), so(1)/so(end));

%% Key numbers used in the discussion
OS = (max(Ystep(:,1,1)) / (p.b1/p.Tg) - 1) * 100;      % overshoot w.r.t. DC gain b1/Tg
fprintf('\nStep u1->y1: peak %.4f rad, DC gain b1/Tg = %.4f rad, overshoot %.1f %%\n', ...
        max(Ystep(:,1,1)), p.b1/p.Tg, OS);
fprintf('Impulse u2->y2 final value: %.4f rad (b2/B2 = %.4f)\n', Yimp(end,2,2), p.b2/p.B2);
fprintf('Azimuth ramp slope for a unit step: u2 -> %.4f rad/s,  u1 -> %.4f rad/s\n', ...
        Ystep(end,2,2) - Ystep(end-100,2,2), Ystep(end,2,1) - Ystep(end-100,2,1)); 
