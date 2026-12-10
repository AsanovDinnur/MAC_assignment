function p = trms_params()
%TRMS_PARAMS  Parameters of the Twin Rotor MIMO System (values from the assignment table).
p.T1    = 0.3;       % main motor time constant                    [s]
p.a1    = 0.105;     % vertical turning torque coefficient         [N.m/MU]
p.b1    = 0.00936;   % friction-moment coefficient                 [N.m/MU^2]
p.I1    = 4.37e-3;   % moment of inertia, vertical plane           [kg.m^2]
p.B1    = 1.84e-3;   % damping (rate of MOI), vertical plane       [kg.m^2/s]
p.Tg    = 3.83e-2;   % gravitational torque                        [N.m]
p.T2    = 0.25;      % side (tail) motor time constant             [s]
p.a2    = 0.033;     % horizontal turning torque coefficient       [N.m/MU]
p.b2    = 0.0294;    % friction-moment coefficient                 [N.m/MU^2]
p.Tor   = 2.7;       % cross-coupling coefficient                  [s]
p.Tpr   = 0.75;      % coupling coefficient                        [s]
p.Kr    = 0.00162;   % non-linear reaction torque                  [N.m/MU]
p.I2    = 4.14e-3;   % moment of inertia, horizontal plane         [kg.m^2]
p.B2    = 8.69e-3;   % damping (rate of MOI), horizontal plane     [kg.m^2/s]
p.Kgyro = 0.015;     % gyroscopic momentum                         [kg.m/s]
end
