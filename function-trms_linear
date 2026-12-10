function [A, B, C, D] = trms_linear(p)
%TRMS_LINEAR  Jacobian linearization of the TRMS about x0 = 0, u0 = 0.
%   A = df/dx and B = df/du evaluated at the nominal point (0,0).
%   At x = 0, u = 0:  d/dx1 (a1*x1)^2 = 0,  d/dx2 sin(x2) = cos(0) = 1,
%   and every derivative of the gyroscopic term Kgyro*u1*x6*cos(x2) is 0.
A = zeros(7);  B = zeros(7,2);
A(1,1) = -1/p.T1;                                 B(1,1) = 1/p.T1;
A(2,3) = 1;
A(3,1) = p.b1/p.I1;  A(3,2) = -p.Tg/p.I1;  A(3,3) = -p.B1/p.I1;
A(4,4) = -1/p.T2;                                 B(4,2) = 1/p.T2;
A(5,6) = 1;
A(6,4) = p.b2/p.I2;  A(6,6) = -p.B2/p.I2;  A(6,7) = -p.Tpr/p.I2;
                                                  B(6,1) = -p.Kr*p.Tor/p.I2;
A(7,7) = -p.Tpr;                                  B(7,1) = p.Kr*p.Tor;
C = [0 1 0 0 0 0 0;      % y1 = elevation angle x2
     0 0 0 0 1 0 0];     % y2 = azimuth angle   x5
D = zeros(2,2);
end
