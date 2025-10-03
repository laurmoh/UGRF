clear 
close all
clc

%% BICYCLE MODEL SIMULATION
% Parameters 
m = 1650;     
Iz = 3300;       
Cf = 80000;       
Cr = 80000;       
a = 1.2;          
b = 1.6;          
Vcar = 15;  
% 2 DOF - lateral velocity and yaw
% State-space matrices
A = [
    (-Cf - Cr) / (m * Vcar), (-Cf * a + Cr * b) / (m * Vcar) - Vcar;
   (-Cf * a + Cr * b) / (Iz * Vcar), -(Cf * a^2 + Cr * b^2) / (Iz * Vcar)
];

B = [
    Cf / (m);
    (Cf * a) / (Iz)
];

C = eye(2); 
D = zeros(2,1);   % explicit size to match C

% State-space system
sys = ss(A, B, C, D);  

% Initial conditions
dt = 1;
initial_lateral_velo = 10;
initial_yaw_rate = 10 * (pi / 180); 
x0 = [initial_lateral_velo; initial_yaw_rate]; 

% Simulate state-space response with small steering input
t = 0:dt:100;
u = zeros(size(t));
u(t >= 10 & t < 20) = deg2rad(30);  
u(t >= 30 & t < 40) = deg2rad(15); 
u(t >= 50 & t < 60) = deg2rad(30);  
u(t >= 70 & t < 80) = deg2rad(15); 
[y, t, x] = lsim(sys, u, t, x0);

% Integrate yaw rate to get heading
yaw_rate = y(:,2);
psi = cumtrapz(t, yaw_rate);

% Get East and North
Vx = Vcar;                      
Vy = y(:,1);
N_dot = Vx.*cos(psi) - Vy.*sin(psi); 
E_dot = Vx.*sin(psi) + Vy.*cos(psi);
N = cumtrapz(t, N_dot);
E = cumtrapz(t, E_dot);

% Origin at Auburn University MRI Research Center
lat0 = 32.58616;       
lon0 = -85.49371;       
h0 = 183;            

U = zeros(size(E));

wgs84 = wgs84Ellipsoid('meters');
[X, Y, Z] = enu2ecef(E, N, U, lat0, lon0, h0, wgs84); % ECEF bicycle coordinates

% Synthesize velocity for doppler calculations
dX = gradient(X,dt);
dY = gradient(Y,dt);
dZ = gradient(Z,dt);

%% Add paths
addpath('coordinate_transforms_functions/'); 

%% Data Location
fileLocation = 'Novatel_Rover.mat'; 
fileLocationEph = 'Novatel_Base1.mat'; 

ephData = load(fileLocationEph);
nav.ephemerides = ephData.r1.ephemerides; 
ephemerides = nav.ephemerides;
range_data = load(fileLocation);

%% Constants
c = 299792458;
freq(1) = 1575.42e6;    % L1
freq(2) = 1227.6e6;     % L2
freq(3) = 347.82e6;     % WL
freq(4) = 2803.02e6;    % NL
wavelength = c ./ freq; 
omega_ie = 7.2921151467e-5; 

% initial guess  
position_guess = [0; 0; 0; 0]; % [x; y; z; clock bias]
velocity_guess = [0; 0; 0; 0]; % [vx; vy; vz; clock drift]

numberepochs = size(range_data.r1.psrL1, 2); 
converged = 0; 
bike_index = 1; 

% Treating bike as receiver
bike_clk_bias = 50e-9;  %"True" bike clock bias
bike_ps_random_noise = 2;  % Simulated pseudorange noise
bike_clk_drift = 0;
bike_rr_noise = 0.5; % range-rate noise

% EKF initialization
x_hat = [Vy(1); yaw_rate(1)];      
P = [1,0; 0, (5*pi/180)^2]; 
R = [0.5^2,0; 0, (5*pi/180)^2]; 
Q = [0.8^2,0; 0, (10*pi/180)^2]; 

% Logs
Vy_truth_log = [];
r_truth_log = [];
Vy_meas_log = [];
r_meas_log = [];
Vy_est_log = [];
r_est_log = [];
t_log = [];

prev_E_gps = NaN; 
prev_N_gps = NaN; 
prev_psi = NaN; 
prev_psi_gps = NaN;                 

for index = 1:numberepochs
    % ONLY POINT RECEIVER IN NOVATEL IS USED
    nav.psrL1 = range_data.r1.psrL1(:, index); 
    valid = ~isnan(nav.psrL1(1:32)); 
    numsat = sum(valid);               
    if numsat < 4
        bike_index = bike_index + 1;
        if bike_index > numel(X) || bike_index > numel(t)
            break
        end
        continue
    end
    if bike_index > numel(X) || bike_index > numel(t)
        break
    end

    % Bicycle position (truth for this epoch) 
    bike_model = [X(bike_index); Y(bike_index); Z(bike_index)];
    v_bike = [dX(bike_index); dY(bike_index); dZ(bike_index)];
    psi_now = psi(bike_index);
    t_cur = t(bike_index);
    if bike_index == 1
        dt_gps = dt;
    else
        dt_gps = t(bike_index) - t(bike_index-1);
    end

    % Satellite states
    [svpos_all, svvel_all, svclk_all, svprns_all] = get_sv_position2(ephemerides, nav.psrL1);
    svpos = svpos_all(:, valid); 
    svvel = svvel_all(:, valid);
    svclk = svclk_all(valid);    
    
    % Using the bike model to create "measured" pseudoranges (no novatel)
    measured_rho = zeros(numsat,1);
    d = zeros(4,1);
    H = zeros(numsat, 4); 
    predicted_rho = zeros(numsat, 1);
    rhodot_meas = zeros(numsat,1);
    predicted_rho_dot = zeros(numsat,1);

    for j = 1:numsat
        rho_vec_bike = svpos(:, j) - bike_model;
        range_bike = norm(rho_vec_bike);
        measured_rho(j) = range_bike + c*(bike_clk_bias - svclk(j)) + bike_ps_random_noise*randn;

        rho_vec = svpos(:, j) - position_guess(1:3);
        range = norm(rho_vec);
        vector_a = rho_vec ./ range;

        predicted_rho(j) = range + c * (position_guess(4) - svclk(j));
        H(j,1:3) = -vector_a';
        H(j,4) = c;

        vector_a_bike = rho_vec_bike ./ range_bike;
        rhodot_meas(j) = dot(vector_a_bike, svvel(:,j) - v_bike) + c*bike_clk_drift + bike_rr_noise*randn;
        predicted_rho_dot(j) = dot(vector_a, svvel(:,j) - velocity_guess(1:3)) + c*velocity_guess(4);
    end

    delta_rho = measured_rho - predicted_rho;

    d = (H' * H) \ (H' * delta_rho); 
    position_guess = position_guess + d; 

    dv = rhodot_meas - predicted_rho_dot;
    dg = (H' * H) \ (H' * dv);
    velocity_guess = velocity_guess + dg;

    [E_gps, N_gps, ~] = ecef2enu(position_guess(1), position_guess(2), position_guess(3), lat0, lon0, h0, wgs84);

    if isnan(prev_E_gps)
        E_dot_gps = 0; 
        N_dot_gps = 0; 
        psi_gps = psi_now; 
        yaw_rate_gps = 0;
    else
        E_dot_gps = (E_gps - prev_E_gps) / dt_gps;
        N_dot_gps = (N_gps - prev_N_gps) / dt_gps;
        psi_gps = atan2(E_dot_gps, N_dot_gps);
        dpsi = psi_gps - prev_psi_gps;
        dpsi = atan2(sin(dpsi), cos(dpsi));
        yaw_rate_gps = dpsi / dt_gps;
    end

    R_enu_to_body = [cos(psi_now)  sin(psi_now);
                    -sin(psi_now)  cos(psi_now)];
    
    v_en = [E_dot_gps; N_dot_gps];
    v_body = R_enu_to_body * v_en;
    Vx_gps = v_body(1);
    Vy_gps = v_body(2);

    sysd = c2d(sys, dt_gps);  
    Phi = sysd.A;
    Qd = Q * dt_gps;
    
    %Model with random noise
    w = sqrt(Qd) + randn;
    x_hat_minus = Phi * x_hat + w;
    P_minus = Phi * P * Phi' + Qd;

    is_outage = (t_cur > 20 && t_cur < 40) || (t_cur > 60 && t_cur < 80);

    if is_outage
        x_hat = x_hat_minus;
        P = P_minus;
        Vy_meas = NaN;
        r_meas = NaN;
    else
        S = C * P_minus * C' + R;
        K = (P_minus * C') / S;
        z = [Vy_gps; yaw_rate_gps];
        x_hat = x_hat_minus + K * (z - C * x_hat_minus);
        I2 = eye(2);
        P = (I2 - K*C) * P_minus * (I2 - K*C)' + K*R*K';
        Vy_meas = Vy_gps;
        r_meas = yaw_rate_gps;
    end

    Vy_truth_log(end+1,1) = Vy(bike_index);
    r_truth_log(end+1,1) = yaw_rate(bike_index);
    Vy_meas_log(end+1,1) = Vy_meas;
    r_meas_log(end+1,1) = r_meas;
    Vy_est_log(end+1,1) = x_hat(1);
    r_est_log(end+1,1) = x_hat(2);
    t_log(end+1,1) = t_cur;

    prev_E_gps = E_gps; 
    prev_N_gps = N_gps; 
    prev_psi = psi_now; 
    prev_psi_gps = psi_gps;

    bike_index = bike_index + 1;
end

t_rel = t_log;

% Errors and RMSE
vy_err = Vy_est_log - Vy_truth_log;
r_err = r_est_log - r_truth_log;

vy_rmse = rmse(Vy_est_log, Vy_truth_log);
yaw_rate_rmse = rmse(r_est_log, r_truth_log);


fprintf('RMSE Vy = %.3f m/s\n', vy_rmse);
fprintf('RMSE Yaw Rate = %.3f rad/s', yaw_rate_rmse);

% Plots
figure; hold on
plot(t_rel, Vy_truth_log, 'm', 'LineWidth', 1.3)
plot(t_rel, Vy_meas_log, 'r.', 'MarkerSize', 8)
plot(t_rel, Vy_est_log, 'b', 'LineWidth', 1.5)
grid on
xlabel('t [s]')
ylabel('V_y [m/s]')
legend('Model','Measurement','Estimate','Location','best')
title('Lateral Velocity Comparison')

figure; hold on
plot(t_rel, r_truth_log, 'm', 'LineWidth', 1.3)
plot(t_rel, r_meas_log, 'r.', 'MarkerSize', 8)
plot(t_rel, r_est_log, 'b', 'LineWidth', 1.5)
grid on
xlabel('t [s]')
ylabel('r [rad/s]')
legend('Model','Measurement','Estimate','Location','best')
title('Yaw Rate Comparison')

figure; hold on
plot(t_rel, vy_err, 'b', 'LineWidth', 1.2)
grid on
xlabel('t [s]')
ylabel('e_{V_y} [m/s]')
title('Lateral velocity error (estimate - truth)')
yl = ylim;


figure; hold on
plot(t_rel, r_err, 'b', 'LineWidth', 1.2)
grid on
xlabel('t [s]')
ylabel('e_r [rad/s]')
title('Yaw rate error (estimate - truth)')
yl = ylim;

