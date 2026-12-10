function dx = trms_nonlinear(~, x, u, p)
%TRMS_NONLINEAR  Non-linear state equations of the TRMS, dx = f(x,u).
%   x = [x1..x7]  (main motor speed, elevation angle, elevation rate,
%                  side motor speed, azimuth angle, azimuth rate,
%                  angular momentum in azimuth)
%   u = [u1; u2]  (main motor input, side motor input)
%   Note: the "x61" in the printed x4 equation is read as x4 (first-order motor lag).
u1 = u(1);  u2 = u(2);
dx = zeros(7,1);
dx(1) = (-x(1) + u1)/p.T1;
dx(2) = x(3);
dx(3) = ((p.a1*x(1))^2 + p.b1*x(1) - p.B1*x(3) - p.Tg*sin(x(2)) ...
         - p.Kgyro*u1*x(6)*cos(x(2)))/p.I1;
dx(4) = (-x(4) + u2)/p.T2;
dx(5) = x(6);
dx(6) = ((p.a2*x(4))^2 + p.b2*x(4) - p.B2*x(6) - p.Tpr*x(7) - p.Kr*p.Tor*u1)/p.I2;
dx(7) = -p.Tpr*x(7) + p.Kr*p.Tor*u1;
end
