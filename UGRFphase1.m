clear 
close all
clc

%% BICYCLE MODEL SIMULATION
% Parameters 
m = 720;     
Iz = 1200;       
Cf = 100000;       
Cr = 100000;       
a = 1.72;          
b = 1.25;          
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
dt = 0.001;
initial_lateral_velo = 0;
initial_yaw_rate = 10 * (pi / 180); 
x0 = [initial_lateral_velo; initial_yaw_rate]; 

% Simulate state-space response with zero input (delta = 0)
t = 0:dt:0.5;
u = zeros(size(t)); 
[~, t, x] = lsim(sys, u, t, x0);

% Integrate yaw rate to get heading
yaw_rate = x(:,2);
psi = cumtrapz(t, yaw_rate);

% Get East and North
Vx  = Vcar;                      
Vy  = x(:,1);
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

%Synthesize velocity for doppler calculations
dX = gradient(X,dt);
dY = gradient(Y,dt);
dZ = gradient(Z,dt);


%% Add paths
addpath('coordinate_transforms_functions/'); 

%% Data Location
fileLocation    = 'Novatel_Rover.mat'; 
fileLocationEph = 'Novatel_Base1.mat'; 

ephData = load(fileLocationEph);
nav.ephemerides = ephData.r1.ephemerides; 
ephemerides = nav.ephemerides;
range_data  = load(fileLocation);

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

%Treating bike as receiver
bike_clk_bias = 50e-9; %"True" bike clock bias
bike_ps_random_noise = 2;  %Simulated pseudorange noise
bike_clk_drift = 0;
bike_rr_noise = 0.5; %range-rate noise

for index = 1:numberepochs
    %% Load data for current epoch
    %ONLY POINT RECEIVER IN NOVATEL IS USED
    nav.psrL1 = range_data.r1.psrL1(:, index); 
    gpsTime = nav.psrL1(33);                

    %Pretending like satellite unavailability for reciever matches for bike
    valid  = ~isnan(nav.psrL1(1:32)); 
    numsat = sum(valid);               
    if numsat < 4
        continue
    end

    if bike_index > numel(X)
        break
    end

    % Bicycle position (truth for this epoch) 
    bike_model = [X(bike_index); Y(bike_index); Z(bike_index)];
    bike_index = bike_index + 1;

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
    v_bike = [dX(bike_index); dY(bike_index); dZ(bike_index)];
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

        % residual (BIKE measurement minus prediction from current estimate)
        delta_rho = measured_rho - predicted_rho;

        % LS update
        d = (H' * H)^-1 * (H' * delta_rho); 
        position_guess = position_guess + d; 

        % estimate velocity
        dv = rhodot_meas - predicted_rho_dot;
        dg = (H' * H) \ (H' * dv);
        velocity_guess = velocity_guess + dg;

        
        if norm(d(1:3)) < 0.5
            break
        end

    % Convergence check
    if norm(d(1:3)) < 1

        converged = 1;
        estimated_position = position_guess(1:3);
        estimated_clk_bias = position_guess(4);
        estimated_velocity = velocity_guess(1:3);
        estimated_timedrift = velocity_guess(4);

        fprintf('Time = %d sec\n', gpsTime)
        fprintf('Number of epochs used: %d\n\n', index)

        fprintf('Estimated Position: [%.2f, %.2f, %.2f] m\n', estimated_position)
        fprintf('Bike Position Truth:[%.2f, %.2f, %.2f] m\n', bike_model)
        fprintf('Clock Bias Estimate: %.2f ns\n', estimated_clk_bias*1e9) 
        fprintf('Clock Bias Truth: %.2f ns\n\n', bike_clk_bias*1e9) 

        fprintf('Estimated Velocity: [%.2f, %.2f, %.2f] m/s\n', estimated_velocity)
        fprintf('Bike Velocity Truth:[%.2f, %.2f, %.2f] m/s\n', v_bike)
        fprintf('Estimated Time drift: %.2f s\n', abs(estimated_timedrift))
        fprintf('True Time drift: %.2f s \n', bike_clk_drift)

        break
    end
end
